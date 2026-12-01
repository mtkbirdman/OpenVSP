"""OpenVSP 3.50.5 geometric line-of-sight analyses (not a radiation model)."""
from contextlib import contextmanager, nullcontext
from numbers import Integral
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

from ..core.util import suppress_stdout


@contextmanager
def _visibility_case(vsp, geom_set, geom_ids, result_name, case_type, point=None):
    """Own temporary sets, point, case and results for one synchronous analysis."""
    original_ids = list(vsp.FindGeoms())
    if geom_set is not None and geom_ids is not None:
        raise ValueError('Specify either geom_set or geom_ids, not both.')
    user_sets = list(range(vsp.SET_FIRST_USER, vsp.GetNumSets()))
    membership = {}
    if geom_ids is not None:
        if isinstance(geom_ids, str):
            raise ValueError('geom_ids must be a sequence of Geom IDs.')
        targets = set(geom_ids)
        if not targets or not targets.issubset(original_ids):
            raise ValueError('geom_ids must contain existing Geom IDs and cannot be empty.')
        if not user_sets:
            raise ValueError('A user set is required for geom_ids.')
        geom_set = user_sets[0]
        membership[geom_set] = {gid: vsp.GetSetFlag(gid, geom_set) for gid in original_ids}
    else:
        geom_set = vsp.SET_ALL if geom_set is None else geom_set
        if not isinstance(geom_set, Integral) or not 0 <= geom_set < vsp.GetNumSets():
            raise ValueError('geom_set must be a valid set index.')
        geom_set = int(geom_set)
        if not vsp.GetGeomSetAtIndex(geom_set):
            raise ValueError('The primary geometry set is empty (native analysis requires a mesh).')

    secondary_set = None
    if point is not None:
        secondary_set = next((s for s in user_sets if s != geom_set), None)
        if secondary_set is None:
            raise ValueError('A separate user set is required for the evaluation point.')
        membership[secondary_set] = {gid: vsp.GetSetFlag(gid, secondary_set) for gid in original_ids}

    analysis = 'GeometryAnalysis'
    original_input = list(vsp.GetStringAnalysisInput(analysis, 'CaseID'))
    original_cases = set(vsp.GetAllGeometryAnalysesIDVec())
    original_count = vsp.GetNumResults(result_name)
    try:
        if geom_ids is not None:
            for gid in original_ids:
                vsp.SetSetFlag(gid, geom_set, gid in targets)
        if point is not None:
            # XYZ_TARGET omits fov_vec initialization in 3.50.5. Blank has
            # a transform but no surface, so it cannot occlude itself.
            blank = vsp.AddGeom('BLANK')
            if not blank or blank not in vsp.FindGeoms():
                raise RuntimeError('Failed to create the evaluation point.')
            vsp.SetParmVal(blank, 'Sym_Planar_Flag', 'Sym', 0)
            vsp.SetParmVal(blank, 'Sym_Axial_Flag', 'Sym', 0)
            for axis, value in zip('XYZ', point):
                vsp.SetParmVal(blank, axis + '_Rel_Location', 'XForm', float(value))
            for gid in original_ids:
                vsp.SetSetFlag(gid, secondary_set, False)
            vsp.SetSetFlag(blank, secondary_set, True)
        vsp.Update()
        case = vsp.AddGeometryAnalysis()
        if not case or case in original_cases or case not in vsp.GetAllGeometryAnalysesIDVec():
            raise RuntimeError('Failed to create a Geometry Analysis case.')
        settings = {'IntererenceCheckType': case_type, 'PrimaryType': vsp.SET_TARGET,
                    'PrimarySet': geom_set}
        if point is not None:
            settings.update(SecondaryType=vsp.SET_TARGET, SecondarySet=secondary_set,
                            PolyVisibleFlag=1, DiscreteVisibilityFlag=0)
        for name, value in settings.items():
            vsp.SetParmVal(case, name, 'InterferenceCase', value)
        vsp.SetStringAnalysisInput(analysis, 'CaseID', [case])
        yield case, original_count
    finally:
        vsp.SetStringAnalysisInput(analysis, 'CaseID', original_input)
        for case_id in vsp.GetAllGeometryAnalysesIDVec():
            if case_id not in original_cases:
                vsp.DeleteGeometryAnalysis(case_id)
        for i in range(vsp.GetNumResults(result_name) - 1, original_count - 1, -1):
            vsp.DeleteResult(vsp.FindResultsID(result_name, i))
        if point is not None:
            for gid in vsp.FindGeoms():
                if gid not in original_ids:
                    vsp.DeleteGeom(gid)
        for set_index, flags in membership.items():
            for gid, flag in flags.items():
                vsp.SetSetFlag(gid, set_index, flag)
        vsp.Update()


def vsp_from_point_visibility(vsp, point, geom_set=None, *, geom_ids=None, verbose=1):
    """Return (boundaries, summary) for one point using Continuous visibility.

    Point is global XYZ in model units, off the surface on the free-space
    side. Angles (deg) use observer direction -X at zero, +Y at +90 deg,
    +Z at +90 elevation. Native azimuth is reflected; ring order is reversed
    to preserve winding. Rings remain separate (including holes/seam edges).
    Empty polygons with a valid result are allowed. An empty primary mesh
    is not supported by the native API. No engine settings are modified.
    OpenVSP 3.50.5 can return spurious small visible regions near the poles.
    All rings are retained; do not rely on this alone for complete occlusion.
    """
    point = np.asarray(point, dtype=float)
    if point.shape != (3,) or not np.isfinite(point).all():
        raise ValueError('point must contain three finite XYZ coordinates.')
    name = 'Point_Visibility'
    with _visibility_case(vsp, geom_set, geom_ids, name,
                          vsp.VISIBLE_FROM_POINT_ANALYSIS, point) as (_, count):
        with suppress_stdout() if verbose < 2 else nullcontext():
            rid = vsp.ExecAnalysis('GeometryAnalysis')
        if (not rid or vsp.GetNumResults(name) != count + 1 or
                rid != vsp.FindResultsID(name, count)):
            raise RuntimeError('Point visibility did not create a new result.')
        fields = set(vsp.GetAllDataNames(rid))
        required = {'Center', 'Poly_Visible', 'Octant_Labels', 'Octant_Area_Frac', 'Fwd_Bounds'}
        if not required <= fields:
            raise RuntimeError(f'Missing point visibility fields: {sorted(required - fields)}')
        center = list(vsp.GetVec3dResults(rid, 'Center'))
        visible = list(vsp.GetIntResults(rid, 'Poly_Visible'))
        labels = list(vsp.GetStringResults(rid, 'Octant_Labels'))
        fractions = list(vsp.GetDoubleResults(rid, 'Octant_Area_Frac'))
        if len(center) != 1 or visible != [1] or len(labels) != 8 or len(fractions) != 8 or not np.isfinite(fractions).all():
            raise RuntimeError('Invalid point visibility summary.')
        actual = tuple(getattr(center[0], axis)() for axis in 'xyz')
        if not np.allclose(actual, point, rtol=1e-12, atol=1e-9):
            raise RuntimeError('Native evaluation point differs from the requested point.')
        rows = []
        n = vsp.GetNumData(rid, 'Vis_Boundary') if 'Vis_Boundary' in fields else 0
        for i in range(n):
            ring = list(vsp.GetVec3dResults(rid, 'Vis_Boundary', i))
            for j, p in enumerate(reversed(ring)):
                rows.append((i, j, -p.y(), p.z()))
        boundaries = pd.DataFrame(rows, columns=['Polygon_ID', 'Point_ID', 'Azimuth', 'Elevation'])
        if not np.isfinite(boundaries[['Azimuth', 'Elevation']].to_numpy(dtype=float)).all():
            raise RuntimeError('Non-finite visibility boundary.')
        # Native octant labels already refer to physical right/left.
        summary = {'Center': actual, 'Poly_Visible': True, 'Num_Polygons': n,
                   'Octant_Labels': labels, 'Octant_Area_Frac': fractions,
                   'Visible_Solid_Angle': np.pi / 2 * sum(fractions),
                   'Visible_Solid_Angle_Fraction': sum(fractions) / 8,
                   'Fwd_Bounds': list(vsp.GetDoubleResults(rid, 'Fwd_Bounds'))}
    if verbose:
        print(f"Point visibility: {n} rings, {summary['Visible_Solid_Angle']:.8g} sr", flush=True)
    return boundaries, summary


def vsp_look_at_visibility(vsp, azimuth, elevation, geom_set=None, *, geom_ids=None, verbose=1):
    """Return (surfaces, subsurfaces, tags, summary) for one observer direction.

    EXPERIMENTAL: OpenVSP 3.50.5 can misclassify fully visible surfaces as
    occluded. Results are uncorrected and not validated for reliable
    quantitative evaluation. A warning is written to stderr on every call,
    including verbose=0 and calls that fail input validation.

    Angles in degrees; -X is (0,0), +Y is (+90,0), +Z is elevation +90.
    Include target, all occluders, and negative cutters in the primary set.
    Areas use squared model units. Tables overlap and must not be summed
    together. Missing target IDs are not automatically interpreted as zero.
    Native Solar Area is intentionally omitted. No engine settings modified.

    Both functions are synchronous, not thread-safe. Temporary cases/results
    and set flags are restored; native GUI selection and global tag caches
    are not restored. Native crashes cannot be caught. 3.50.5 case destruction
    may retain internal meshes: benchmark memory before large angle sweeps.
    """
    print(
        "WARNING: Experimental Feature - Look At Visibility\n"
        "Look At Visibility may produce incorrect visible areas "
        "due to known numerical issues in OpenVSP 3.50.5.\n"
        "Fully visible surfaces may be incorrectly classified "
        "as occluded, depending on geometry and viewing direction.\n"
        "Results are not validated for reliable quantitative evaluation.",
        file=sys.stderr,
        flush=True,
    )
    if not np.isfinite([azimuth, elevation]).all() or not -180 <= azimuth <= 180 or not -90 <= elevation <= 90:
        raise ValueError('azimuth must be in [-180,180], elevation in [-90,90].')
    name = 'Look_At_Visibility'
    with _visibility_case(vsp, geom_set, geom_ids, name, vsp.VISIBLE_AT_SURF_ANALYSIS) as (case, count):
        for field, value in [('Azimuth', azimuth), ('Elevation', elevation)]:
            vsp.SetParmVal(case, field, 'InterferenceCase', float(value))
        with suppress_stdout() if verbose < 2 else nullcontext():
            rid = vsp.ExecAnalysis('GeometryAnalysis')
        if (not rid or vsp.GetNumResults(name) != count + 1 or
                rid != vsp.FindResultsID(name, count)):
            raise RuntimeError('Look At visibility did not create a new result.')
        fields = set(vsp.GetAllDataNames(rid))
        summary = {'Azimuth': float(azimuth), 'Elevation': float(elevation)}
        tables = []
        for prefix, count_field in [('Surf', 'Num_Surfs'), ('SubSurf', 'Num_SubSurfs'), ('Tag', 'Num_Tags')]:
            names = [prefix + suffix for suffix in ('_Name', '_ID', '_Wet_Area', '_Proj_Area')]
            required = {count_field, *names}
            if not required <= fields:
                raise RuntimeError(f'Missing visibility fields: {sorted(required - fields)}')
            sizes = vsp.GetIntResults(rid, count_field)
            data = {field: list((vsp.GetStringResults if i < 2 else vsp.GetDoubleResults)(rid, field))
                    for i, field in enumerate(names)}
            if len(sizes) != 1 or sizes[0] < 0 or any(len(v) != sizes[0] for v in data.values()):
                raise RuntimeError(f'Inconsistent {prefix} visibility rows.')
            if not all(np.isfinite(data[field]).all() for field in names[2:]):
                raise RuntimeError(f'Non-finite {prefix} visibility area.')
            summary[count_field] = sizes[0]
            tables.append(pd.DataFrame(data))
        for field in ('Total_Wet_Area', 'Total_Proj_Area'):
            if field not in fields:
                raise RuntimeError(f'Missing visibility field: {field}')
            values = vsp.GetDoubleResults(rid, field)
            if len(values) != 1 or not np.isfinite(values[0]):
                raise RuntimeError(f'Invalid visibility scalar: {field}')
            summary[field] = values[0]
    if verbose:
        print(f"Look At visibility: area={summary['Total_Wet_Area']:.8g}, projected={summary['Total_Proj_Area']:.8g}", flush=True)
    return (*tables, summary)


_BOUNDARY_COLUMNS = ['Polygon_ID', 'Point_ID', 'Azimuth', 'Elevation']


def _write_checkpoint(path, data):
    """Publish only a complete JSON record (single writer)."""
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, allow_nan=False, indent=2), encoding='utf-8')
    temporary.replace(path)


def _visibility_rings(boundaries):
    """Validate and yield ordered rings without changing their orientation."""
    if not set(_BOUNDARY_COLUMNS) <= set(boundaries.columns):
        raise ValueError('Missing visibility boundary columns.')
    ids = boundaries[['Polygon_ID', 'Point_ID']].to_numpy(dtype=float)
    if (not np.isfinite(ids).all() or (ids < 0).any() or
            (ids != np.floor(ids)).any() or boundaries.duplicated(['Polygon_ID', 'Point_ID']).any()):
        raise ValueError('Invalid or duplicate boundary IDs.')
    for _, ring in boundaries.groupby('Polygon_ID', sort=False):
        ring = ring.sort_values('Point_ID')
        xy = ring[['Azimuth', 'Elevation']].to_numpy(dtype=float)
        if (len(xy) < 3 or not np.isfinite(xy).all() or
                (np.abs(xy) > np.array([180., 90.]) + 1e-6).any() or
                not np.array_equal(ring['Point_ID'].to_numpy(), np.arange(len(xy)))):
            raise ValueError('Invalid visibility ring coordinates or vertex sequence.')
        if not np.array_equal(xy[0], xy[-1]):
            xy = np.vstack([xy, xy[0]])
        yield xy


def vsp_from_points_visibility(vsp, points, geom_set=None, *, geom_ids=None,
                               verbose=1, checkpoint_dir=None, resume=False,
                               model_key=None):
    """Return (boundaries, samples) for independent Continuous point analyses.

    points: finite N x 3 global coordinates in free space. Sample_ID is the
    zero-based input row. No surface sampling or native visibility correction
    is performed here. This synchronous function is not thread-safe.

    With checkpoint_dir, model_key must identify the CURRENT model (including
    edits, tessellation, sets and engine representation). Resume is explicit;
    the directory must be used by only one writer. A longer sequence may
    reuse the original prefix, but changing existing coordinates is rejected.
    On failure, save the failed point if possible and raise; no partial result
    is represented as a complete integral. Native crashes cannot be caught.
    Benchmark memory and point times before long runs in OpenVSP 3.50.5.
    """
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or not len(points) or not np.isfinite(points).all():
        raise ValueError('points must be a nonempty N x 3 array of finite coordinates.')
    if geom_set is not None and geom_ids is not None:
        raise ValueError('Specify either geom_set or geom_ids, not both.')
    if geom_ids is not None:
        if isinstance(geom_ids, str):
            raise ValueError('geom_ids must be a sequence of Geom IDs.')
        geom_ids = list(geom_ids)
        if not geom_ids or not set(geom_ids).issubset(vsp.FindGeoms()):
            raise ValueError('geom_ids must contain existing Geom IDs.')
        targets = sorted(set(geom_ids))
    else:
        geom_set = vsp.SET_ALL if geom_set is None else geom_set
        if not isinstance(geom_set, Integral) or not 0 <= geom_set < vsp.GetNumSets():
            raise ValueError('geom_set must be a valid set index.')
        geom_set = int(geom_set)
        targets = sorted(vsp.GetGeomSetAtIndex(geom_set))
        if not targets:
            raise ValueError('The primary geometry set is empty.')

    directory = None
    if resume and checkpoint_dir is None:
        raise ValueError('resume requires checkpoint_dir.')
    if checkpoint_dir is not None:
        if not isinstance(model_key, str) or not model_key.strip():
            raise ValueError('checkpoint_dir requires a nonempty model_key.')
        directory = Path(checkpoint_dir)
        directory.mkdir(parents=True, exist_ok=True)
        manifest_path = directory / 'manifest.json'
        manifest = {'schema': 1, 'model_key': model_key,
                    'vsp_version': str(vsp.GetVSPVersion()),
                    'geom_set': geom_set, 'geom_ids': targets,
                    'analysis': 'From Point Continuous / visible / global XYZ'}
        if resume and manifest_path.exists():
            if json.loads(manifest_path.read_text(encoding='utf-8')) != manifest:
                raise ValueError('Checkpoint manifest differs from the requested analysis.')
        elif any(directory.iterdir()):
            raise ValueError('Use an empty checkpoint directory, or explicitly resume a matching run.')
        else:
            _write_checkpoint(manifest_path, manifest)

    frames, sample_rows = [], []
    for sample_id, point in enumerate(points):
        path = directory / f'sample_{sample_id:04d}.json' if directory is not None else None
        record = None
        if path is not None and path.exists():
            saved = json.loads(path.read_text(encoding='utf-8'))
            if saved.get('Sample_ID') != sample_id or saved.get('Point') != point.tolist():
                raise ValueError(f'Checkpoint coordinates differ at Sample_ID {sample_id}.')
            if saved.get('Status') == 'COMPLETED':
                record = saved
            elif saved.get('Status') != 'FAILED':
                raise ValueError(f'Invalid checkpoint status at Sample_ID {sample_id}.')
        if record is None:
            start = time.perf_counter()
            try:
                boundary, summary = vsp_from_point_visibility(
                    vsp, point, geom_set=geom_set, geom_ids=geom_ids,
                    verbose=2 if verbose >= 2 else 0)
                record = {'Sample_ID': sample_id, 'Point': point.tolist(),
                          'Status': 'COMPLETED', 'Error': '',
                          'Elapsed_s': time.perf_counter() - start,
                          'Summary': summary,
                          'Boundaries': boundary[_BOUNDARY_COLUMNS].to_dict('records')}
                # Validate before committing; retain all native rings.
                list(_visibility_rings(boundary))
                if boundary['Polygon_ID'].nunique() != summary['Num_Polygons']:
                    raise RuntimeError('Native visibility ring count differs from boundary data.')
                if path is not None:
                    _write_checkpoint(path, record)
            except Exception as exc:
                if path is not None:
                    _write_checkpoint(path, {'Sample_ID': sample_id, 'Point': point.tolist(),
                                            'Status': 'FAILED', 'Error': str(exc),
                                            'Elapsed_s': time.perf_counter() - start})
                raise RuntimeError(f'From Point failed at Sample_ID {sample_id}: {exc}') from exc
            cached = False
        else:
            cached = True
        boundary = pd.DataFrame(record['Boundaries'], columns=_BOUNDARY_COLUMNS)
        summary = record['Summary']
        list(_visibility_rings(boundary))
        if (boundary['Polygon_ID'].nunique() != summary['Num_Polygons'] or
                not np.allclose(summary['Center'], point, rtol=1e-12, atol=1e-9) or
                summary['Poly_Visible'] is not True or
                not np.isfinite([record['Elapsed_s'], summary['Visible_Solid_Angle'],
                                 summary['Visible_Solid_Angle_Fraction']]).all() or record['Elapsed_s'] < 0):
            raise ValueError(f'Inconsistent visibility result at Sample_ID {sample_id}.')
        boundary.insert(0, 'Sample_ID', sample_id)
        frames.append(boundary)
        sample_rows.append({'Sample_ID': sample_id, **dict(zip('XYZ', point)),
                            **summary, 'Elapsed_s': record['Elapsed_s'],
                            'Status': 'COMPLETED', 'Error': '', 'Cached': cached})
        if verbose:
            print(f'From Point {sample_id + 1}/{len(points)}: '
                  f'{record["Elapsed_s"]:.3f} s' + (' (cached)' if cached else ''), flush=True)
    boundaries = pd.concat(frames, ignore_index=True)
    samples = pd.DataFrame(sample_rows)
    if directory is not None:
        # Convenience exports; individual JSON records are the resume source.
        boundaries.to_csv(directory / 'boundaries.csv', index=False)
        samples.to_csv(directory / 'samples.csv', index=False)
    return boundaries, samples


def calc_visibility_area_fraction(boundaries, samples, *, weights=None, normal=None,
                                  azimuth_range=(-180., 180.), elevation_range=(-90., 90.),
                                  azimuth_step=0.5, elevation_step=0.5):
    """Return (azimuth, elevation, visible_percent[el, az]) on cell centers.

    Integrate native visible rings using Non-Zero winding. Rings are already
    clipped to the angular rectangle: do not unwrap them across the seam.
    The half-open scanline convention assigns exact edge hits deterministically
    (not a claim of physical accuracy on a visibility boundary). Range widths
    must be integer multiples of the steps. No interpolation or smoothing.
    weights follow samples row order. Incomplete samples are rejected.
    normal optionally selects the front hemisphere of a planar target;
    no normal means all raw native directions, including possible artifacts.
    This is an estimate of actual surface area, not projected area.
    """
    if not {'Sample_ID', 'Status'} <= set(samples.columns) or not {'Sample_ID', *_BOUNDARY_COLUMNS} <= set(boundaries.columns):
        raise ValueError('Missing sample or boundary columns.')
    ids = samples['Sample_ID']
    id_values = ids.to_numpy(dtype=float)
    if (not len(ids) or ids.duplicated().any() or not np.isfinite(id_values).all() or
            (id_values < 0).any() or (id_values != np.floor(id_values)).any()):
        raise ValueError('Sample_ID must be nonempty, unique nonnegative integers.')
    if not samples['Status'].eq('COMPLETED').all():
        raise ValueError('All samples must be completed before area integration.')
    if not boundaries['Sample_ID'].isin(ids).all():
        raise ValueError('Boundary data references an unknown Sample_ID.')
    weights = np.ones(len(ids)) if weights is None else np.asarray(weights, dtype=float)
    if (weights.shape != (len(ids),) or not np.isfinite(weights).all() or
            (weights < 0).any() or not weights.any()):
        raise ValueError('weights must be finite, nonnegative, and have a positive sum.')
    weights = weights / weights.max()
    weights /= weights.sum()

    axes = []
    for limits, step, extent in [(azimuth_range, azimuth_step, 180.),
                                 (elevation_range, elevation_step, 90.)]:
        lo, hi = limits
        if not np.isfinite([lo, hi, step]).all() or not -extent <= lo < hi <= extent or step <= 0:
            raise ValueError('Invalid angular range or step.')
        n = (hi - lo) / step
        if n < 1 or not np.isclose(n, round(n), rtol=0, atol=1e-8):
            raise ValueError('Angular range width must be an integer multiple of step.')
        axes.append(lo + (np.arange(round(n)) + 0.5) * step)
    azimuth, elevation = axes
    front = None
    if normal is not None:
        normal = np.asarray(normal, dtype=float)
        if normal.shape != (3,) or not np.isfinite(normal).all() or not np.any(normal):
            raise ValueError('normal must be a finite nonzero XYZ vector.')
        normal = normal / np.max(np.abs(normal))
        normal /= np.linalg.norm(normal)
        a, b = np.deg2rad(azimuth)[None, :], np.deg2rad(elevation)[:, None]
        dot = (-normal[0] * np.cos(b) * np.cos(a) +
               normal[1] * np.cos(b) * np.sin(a) + normal[2] * np.sin(b))
        front = dot > 1e-15  # roundoff at the tangent plane only

    visible = np.zeros((len(elevation), len(azimuth)), dtype=float)
    groups = dict(tuple(boundaries.groupby('Sample_ID', sort=False)))
    for sample_id, weight in zip(ids, weights):
        rings = list(_visibility_rings(groups.get(sample_id, boundaries.iloc[:0])))
        if 'Num_Polygons' in samples and len(rings) != samples.loc[samples['Sample_ID'] == sample_id, 'Num_Polygons'].iloc[0]:
            raise ValueError(f'Incomplete boundary data for Sample_ID {sample_id}.')
        # Each oriented edge contributes +/-1 to grid centers left of its
        # scanline crossing. Difference array avoids grid x edges storage.
        delta = np.zeros((len(elevation), len(azimuth) + 1), dtype=np.int32)
        for xy in rings:
            for (x0, y0), (x1, y1) in zip(xy[:-1], xy[1:]):
                if y0 == y1:
                    continue
                lo, hi = np.searchsorted(elevation, [min(y0, y1), max(y0, y1)])
                if lo == hi:
                    continue
                rows = np.arange(lo, hi)
                crossing = x0 + (elevation[rows] - y0) * (x1 - x0) / (y1 - y0)
                cols = np.searchsorted(azimuth, crossing, side='left')
                sign = 1 if y1 > y0 else -1
                delta[rows, 0] += sign
                delta[rows, cols] -= sign
        mask = np.cumsum(delta[:, :-1], axis=1, dtype=np.int32) != 0
        visible += weight * mask
    if front is not None:
        visible[~front] = 0.
    # Bound floating-point summation roundoff only; never filter small regions.
    return azimuth, elevation, np.clip(100. * visible, 0., 100.)


def plot_visibility_area_contour(azimuth, elevation, visible_percent, *, ax=None,
                                 levels=None, cmap='viridis', title=None,
                                 center_boundaries=None):
    """Plot a cell-centered area estimate; return (fig, ax), without show/save.

    Optional contour lines interpolate for display only. The base raster
    always spans 0--100 percent and retains the original discrete values.
    """
    import matplotlib.pyplot as plt

    azimuth, elevation, values = (np.asarray(a, dtype=float) for a in
                                  (azimuth, elevation, visible_percent))
    edges = []
    for axis, extent in [(azimuth, 180.), (elevation, 90.)]:
        if (axis.ndim != 1 or len(axis) < 2 or not np.isfinite(axis).all() or
                not np.all(np.diff(axis) > 0) or not np.allclose(np.diff(axis), axis[1] - axis[0])):
            raise ValueError('Plot axes must have at least two uniformly spaced, increasing centers.')
        step = axis[1] - axis[0]
        edge = np.r_[axis - step / 2, axis[-1] + step / 2]
        if (np.abs(edge) > extent + 1e-8).any():
            raise ValueError('Plot axes exceed angular domain.')
        edges.append(edge)
    if (values.shape != (len(elevation), len(azimuth)) or not np.isfinite(values).all() or
            (values < 0).any() or (values > 100).any()):
        raise ValueError('visible_percent must be a finite [elevation, azimuth] array in [0,100].')
    if levels is not None:
        levels = np.asarray(levels, dtype=float)
        if (levels.ndim != 1 or not len(levels) or not np.isfinite(levels).all() or
                (levels <= 0).any() or (levels >= 100).any() or (np.diff(levels) <= 0).any()):
            raise ValueError('Contour levels must be strictly increasing within (0,100).')
    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 5))
    else:
        fig = ax.figure
    mesh = ax.pcolormesh(*edges, values, shading='flat', cmap=cmap, vmin=0, vmax=100)
    fig.colorbar(mesh, ax=ax, label='Visible area [%]')
    if levels is not None:
        active = levels[(levels > values.min()) & (levels < values.max())]
        if len(active):
            contours = ax.contour(azimuth, elevation, values, levels=active, colors='white', linewidths=0.6)
            ax.clabel(contours, fmt='%g%%', fontsize=8)
    if center_boundaries is not None:
        for i, xy in enumerate(_visibility_rings(center_boundaries)):
            ax.plot(*xy.T, '--', color='white', linewidth=1., label='Center From Point' if i == 0 else None)
        if len(center_boundaries):
            ax.legend(loc='upper right')
    ax.set(xlabel='Azimuth [deg]', ylabel='Elevation [deg]',
           title=title or 'Visible area estimate — Multi-point From Point',
           xlim=(edges[0][0], edges[0][-1]), ylim=(edges[1][0], edges[1][-1]), aspect='equal')
    return fig, ax

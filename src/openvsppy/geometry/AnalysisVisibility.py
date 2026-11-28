"""OpenVSP 3.50.5 geometric line-of-sight analyses (not a radiation model)."""
from contextlib import contextmanager, nullcontext
from numbers import Integral
import sys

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

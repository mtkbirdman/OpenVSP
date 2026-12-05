"""Generate and independently inspect OpenVSP 3.50.5 CFD surface meshes."""
from __future__ import annotations

import hashlib
import json
import math
import os
from numbers import Integral, Real
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
from ._surface_mesh import _read_ascii_stl, _analyze_surface_mesh

from ..core.util import find_one_geom, import_openvsp


def vsp_cfd_mesh(
    input_vsp3_path, output_stl_path, *, geom_set=None, geom_names=None,
    base_len=None, min_len=None, max_gap=None, n_circ_seg=None,
    growth_ratio=None, rigor_limit=None, intersect_subsurfaces=True,
    multi_solid=True, timeout=3600, verbose=1,
):
    """Generate an unmodified ASCII STL in an isolated OpenVSP 3.50.5 process.

    The input model is not written or changed. Specify a geometry set index or
    unique geometry names (not both); otherwise use SET_ALL. Numeric settings
    and rigor_limit default to the saved model settings. Explicit lengths are
    absolute in model units. Saved CFD sources are retained. Only normal
    thick surfaces are supported; no wake, far field, half mesh or quads.

    Returns (regions: pandas.DataFrame, summary: dict). The STL, regions.csv,
    summary.json and cfdmesh.log (same stem) are written only on basic validation
    success; existing outputs are never overwritten. Failed runs retain their
    scratch directory, including any generated STL and diagnostics. Timeout in
    seconds applies to the native worker, not the independent Python checks.
    No unit conversion, repair, self-intersection or OML error check is performed.
    Exact exported vertex coordinates are used for topology. Multiple closed
    components are allowed; outward orientation of each shell is not certified.
    """
    print("WARNING: OpenVSP 3.50.5 CFD Mesh has known native implementation defects "
          "and may crash or produce invalid meshes for complex intersecting geometries. "
          "Consider vsp_export_stl() with trim=True for external CFD meshing.", flush=True)
    start = time.monotonic()
    source = Path(input_vsp3_path).expanduser().resolve()
    target = Path(output_stl_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(source)
    if source.suffix.lower() != '.vsp3' or target.suffix.lower() != '.stl':
        raise ValueError('Expected a .vsp3 input and .stl output.')
    outputs = [target, target.with_suffix('.regions.csv'),
               target.with_suffix('.summary.json'), target.with_suffix('.cfdmesh.log')]
    for path in outputs:
        if path.exists() or path.is_symlink():
            raise FileExistsError(path)
    if geom_names is not None:
        if geom_set is not None or isinstance(geom_names, (str, bytes)):
            raise ValueError('Specify either geom_set or a sequence of geom_names.')
        geom_names = list(geom_names)
        if (not geom_names or any(not isinstance(n, str) or not n.strip() for n in geom_names)
                or len(set(geom_names)) != len(geom_names)):
            raise ValueError('geom_names must contain unique nonempty strings.')
    if geom_set is not None and (isinstance(geom_set, bool) or
                                not isinstance(geom_set, Integral) or geom_set < 0):
        raise ValueError('geom_set must be a nonnegative integer.')
    for name, value, lower, upper in (
        ('base_len', base_len, 1e-8, 1e12), ('min_len', min_len, 1e-8, 1e12),
        ('max_gap', max_gap, 1e-8, 1e12), ('growth_ratio', growth_ratio, 1, 10),
        ('timeout', timeout, 0, math.inf),
    ):
        if value is None and name != 'timeout':
            continue
        if (isinstance(value, bool) or not isinstance(value, Real) or
                not math.isfinite(value) or not lower <= value <= upper or value <= 0):
            raise ValueError(f'Invalid {name}: {value!r}')
    if base_len is not None and min_len is not None and min_len > base_len:
        raise ValueError('min_len must not exceed base_len.')
    if n_circ_seg is not None and (isinstance(n_circ_seg, bool) or
                                  not isinstance(n_circ_seg, Integral) or not 3 <= n_circ_seg <= 1e12):
        raise ValueError('n_circ_seg must be an integer >= 3 within the native range.')
    for name, value in [('rigor_limit', rigor_limit), ('intersect_subsurfaces', intersect_subsurfaces),
                        ('multi_solid', multi_solid)]:
        if not isinstance(value, bool) and not (name == 'rigor_limit' and value is None):
            raise ValueError(f'{name} must be a bool.')
    if not isinstance(verbose, Integral) or verbose not in (0, 1, 2):
        raise ValueError('verbose must be 0, 1 or 2.')

    target.parent.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix=f'.{target.stem}-cfdmesh-', dir=target.parent))
    request = dict(input_vsp3=str(source), geom_set=None if geom_set is None else int(geom_set),
                   geom_names=geom_names, rigor_limit=rigor_limit,
                   intersect_subsurfaces=intersect_subsurfaces, multi_solid=multi_solid)
    for name, value in [('base_len', base_len), ('min_len', min_len), ('max_gap', max_gap),
                        ('growth_ratio', growth_ratio), ('n_circ_seg', n_circ_seg)]:
        request[name] = None if value is None else float(value)
    created = []
    try:
        with source.open('rb') as stream:
            digest = hashlib.file_digest(stream, 'sha256').hexdigest() if hasattr(hashlib, 'file_digest') else hashlib.sha256(stream.read()).hexdigest()
        request_path = scratch / 'request.json'
        request_path.write_text(json.dumps(request, indent=2), encoding='utf-8')
        log_path = scratch / 'native.log'
        env = os.environ.copy()
        # A src-layout checkout may be imported by sys.path without installation.
        src = str(Path(__file__).resolve().parents[2])
        env['PYTHONPATH'] = os.pathsep.join(filter(None, [src, env.get('PYTHONPATH')]))
        if verbose:
            print(f'CFD Mesh: {source.name} -> {target}', flush=True)
        with log_path.open('wb') as log:
            completed = subprocess.run(
                [sys.executable, '-u', '-m', 'openvsppy.geometry.AnalysisCFDMesh',
                 '--worker', str(request_path)], cwd=scratch, env=env,
                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                timeout=float(timeout), check=False,
            )
        if verbose == 2:
            print(log_path.read_text(encoding='utf-8', errors='replace'))
        if completed.returncode != 0:
            raise RuntimeError(f'Native CFD Mesh worker exited with code {completed.returncode}.')
        summary = json.loads((scratch / 'result.json').read_text(encoding='utf-8'))
        mesh_path = scratch / 'mesh.stl'
        triangles, names = _read_ascii_stl(mesh_path)
        regions, diagnostics = _analyze_surface_mesh(triangles, names)
        summary.update(diagnostics)
        summary.update(Input_VSP3=str(source), Output_STL=str(target),
                       Input_SHA256=digest, Requested_Settings=request,
                       Total_Elapsed_Seconds=time.monotonic() - start)
        failures = [key for key in ('Num_Boundary_Edges', 'Num_NonManifold_Edges',
                    'Num_Degenerate_Tris', 'Num_Duplicate_Tris', 'Num_Orientation_Errors',
                    'Num_NonManifold_Vertices') if summary[key]]
        summary['Basic_Validation_Passed'] = not failures
        summary['Validation_Failures'] = failures
        regions.to_csv(scratch / 'regions.csv', index=False)
        (scratch / 'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False), encoding='utf-8')
        if failures:
            raise RuntimeError('STL validation failed: ' + ', '.join(failures))
        # Exclusive creation prevents accidental replacement, even if a file
        # appears after preflight. Publish STL last; roll back our own files on error.
        for inp, out in zip([scratch / 'regions.csv', scratch / 'summary.json', log_path, mesh_path],
                            [outputs[1], outputs[2], outputs[3], outputs[0]]):
            with out.open('xb') as dst:
                created.append(out)
                with inp.open('rb') as src_file:
                    shutil.copyfileobj(src_file, dst)
    except BaseException as exc:
        for path in created:
            path.unlink(missing_ok=True)
        if isinstance(exc, (KeyboardInterrupt, SystemExit)):
            print(f'CFD Mesh diagnostics: {scratch}', file=sys.stderr)
            raise
        if isinstance(exc, subprocess.TimeoutExpired):
            raise TimeoutError(f'CFD Mesh worker timed out after {timeout}s; diagnostics: {scratch}') from exc
        raise RuntimeError(f'{exc} Diagnostics: {scratch}') from exc
    shutil.rmtree(scratch, ignore_errors=True)
    if verbose:
        print(f"CFD Mesh: {summary['Num_Tris']:,} triangles, {summary['Num_Regions']} regions; "
              f"basic validation passed in {summary['Total_Elapsed_Seconds']:.1f}s")
    return regions, summary


def _cfd_mesh_worker(request_path):
    """Run the native workflow in a fresh interpreter and scratch directory."""
    request_path = Path(request_path).resolve()
    request = json.loads(request_path.read_text(encoding='utf-8'))
    vsp = import_openvsp()
    version = str(vsp.GetVSPVersion())
    if '3.50.5' not in version:
        raise RuntimeError(f'OpenVSP 3.50.5 required, found {version!r}')
    manager = vsp.ErrorMgrSingleton.getInstance()

    def check_errors(stage):
        errors = []
        while manager.GetNumTotalErrors():
            errors.append(manager.PopLastError().GetErrorString())
        if errors:
            raise RuntimeError(f'{stage}: ' + '\n'.join(errors))

    def parm(container, name, group):
        pid = vsp.FindParm(container, name, group)
        check_errors(f'FindParm {name}')
        if not pid or pid == 'NONE':
            raise RuntimeError(f'Parm not found: {group}/{name}')
        return pid

    def set_parm(container, name, group, value):
        pid = parm(container, name, group)
        if not vsp.GetParmLowerLimit(pid) <= value <= vsp.GetParmUpperLimit(pid):
            raise ValueError(f'{name} outside native bounds: {value}')
        vsp.SetParmVal(pid, value)
        check_errors(f'SetParmVal {name}')
        return pid

    print('Read VSP3', flush=True)
    vsp.ClearVSPModel()
    check_errors('ClearVSPModel')
    vsp.ReadVSPFile(request['input_vsp3'])
    check_errors('ReadVSPFile')
    vsp.Update()
    check_errors('Update')
    all_ids = list(vsp.FindGeoms())
    check_errors('FindGeoms')
    if not all_ids:
        raise ValueError('No geometry in input model.')
    geom_set = request['geom_set']
    if request['geom_names'] is not None:
        geom_set = vsp.SET_FIRST_USER
        if geom_set >= vsp.GetNumSets():
            raise ValueError('No user-defined set available.')
        target_ids = [find_one_geom(vsp, name) for name in request['geom_names']]
        check_errors('Find geometry names')
        for gid in all_ids:
            vsp.SetSetFlag(gid, geom_set, gid in target_ids)
            check_errors('SetSetFlag')
    else:
        geom_set = vsp.SET_ALL if geom_set is None else geom_set
    if not 0 <= geom_set < vsp.GetNumSets():
        raise ValueError(f'Invalid geometry set: {geom_set}')
    target_ids = list(vsp.GetGeomSetAtIndex(geom_set))
    check_errors('GetGeomSetAtIndex')
    if not target_ids:
        raise ValueError('Selected geometry set is empty.')
    # HideAll() changes SHOWN/NOT_SHOWN memberships during native meshing.
    # Freeze these dynamic sets in a user set before generation.
    selected_set = geom_set
    if geom_set in (vsp.SET_SHOWN, vsp.SET_NOT_SHOWN):
        geom_set = vsp.SET_FIRST_USER
        if geom_set >= vsp.GetNumSets():
            raise ValueError('No user-defined set available for visibility snapshot.')
        for gid in all_ids:
            vsp.SetSetFlag(gid, geom_set, gid in target_ids)
            check_errors('Snapshot visibility set')

    geometry = []
    for gid in target_ids:
        name = str(vsp.GetGeomName(gid))
        kind = str(vsp.GetGeomTypeName(gid))
        count = vsp.GetNumMainSurfs(gid)
        check_errors('Geometry metadata')
        if count <= 0:
            raise ValueError(f'{name}: no native main surfaces.')
        types = []
        for i in range(count):
            surf_type = vsp.GetGeomVSPSurfType(gid, i)
            cfd_type = vsp.GetGeomVSPSurfCfdType(gid, i)
            check_errors('Surface type')
            if cfd_type != vsp.CFD_NORMAL:
                raise ValueError(f'{name}: unsupported CFD surface type {cfd_type}.')
            types.append(int(surf_type))
        if vsp.WING_SURF in types:
            vsp.SetCFDWakeFlag(gid, False)
            check_errors('Disable wake')
        geometry.append(dict(Name=name, Type=kind, Num_Main_Surfs=count, Surface_Types=types))

    density = vsp.FindContainer('CFDGridDensity', 0)
    settings = vsp.FindContainer('CFDMeshSettings', 0)
    vehicle = vsp.GetVehicleID()
    check_errors('Find mesh settings')
    if not density or not settings or not vehicle:
        raise RuntimeError('CFD Mesh settings containers not found.')
    # GridDensity::GetModelLen uses these settings. Set them BEFORE Update,
    # since ComputeCFDMesh calls Update before setting its own Set/DegenSet.
    fixed = {}
    for name, group, val in [
        ('UseMode', 'Global', 0), ('Set', 'Global', geom_set),
        ('DegenSet', 'Global', vsp.SET_NONE), ('FarComp', 'FarField', 0),
        ('SymmetrySplitting', 'FarField', 0), ('ConvertToQuadsFlag', 'Global', 0),
        ('HighOrderElementFlag', 'Global', 0), ('DemoteSurfsCubicFlag', 'Global', 0),
    ]:
        fixed[set_parm(settings, name, group, val)] = val
    fixed[set_parm(vehicle, 'MultiSolid', 'STLSettings', int(request['multi_solid']))] = int(request['multi_solid'])
    for constant, name, group, value in [
        (vsp.CFD_HALF_MESH_FLAG, 'HalfMesh', 'FarField', 0),
        (vsp.CFD_FAR_FIELD_FLAG, 'FarMesh', 'FarField', 0),
        (vsp.CFD_INTERSECT_SUBSURFACE_FLAG, 'IntersectSubSurfs', 'Global', int(request['intersect_subsurfaces'])),
    ]:
        vsp.SetCFDMeshVal(constant, value)
        check_errors(name)
        fixed[parm(settings, name, group)] = value
    group = 'CFDGridDensity'
    density_fields = [
        ('base_len', 'BaseLen', vsp.CFD_MAX_EDGE_LEN, 'BaseAbsRel'),
        ('min_len', 'MinLen', vsp.CFD_MIN_EDGE_LEN, 'MinAbsRel'),
        ('max_gap', 'MaxGap', vsp.CFD_MAX_GAP, 'MaxGapAbsRel'),
        ('n_circ_seg', 'NCircSeg', vsp.CFD_NUM_CIRCLE_SEGS, None),
        ('growth_ratio', 'GrowRatio', vsp.CFD_GROWTH_RATIO, None),
        ('rigor_limit', 'RigorLimit', vsp.CFD_LIMIT_GROWTH_FLAG, None),
    ]
    for key, name, constant, mode in density_fields:
        value = request[key]
        if value is None:
            continue
        if mode:
            fixed[set_parm(density, mode, group, vsp.ABS)] = vsp.ABS
        pid = parm(density, name, group)
        if not vsp.GetParmLowerLimit(pid) <= value <= vsp.GetParmUpperLimit(pid):
            raise ValueError(f'{name} outside native bounds: {value}')
        vsp.SetCFDMeshVal(constant, float(value))
        check_errors(name)
        fixed[pid] = value
    vsp.Update()
    check_errors('Update mesh settings')
    # Vehicle::UpdateManagers does not update CfdMeshMgr in 3.50.5.
    # Reproduce GridDensity::Update for the three relative lengths using
    # the Geom::UpdateBBox Parm values (including symmetry copies).
    bounds = []
    for gid in target_ids:
        lo = np.array([vsp.GetParmVal(parm(gid, axis + '_Min', 'BBox')) for axis in 'XYZ'])
        size = np.array([vsp.GetParmVal(parm(gid, axis + '_Len', 'BBox')) for axis in 'XYZ'])
        check_errors('Read geometry bounding box')
        bounds.append((lo, lo + size))
    diagonal = float(np.linalg.norm(np.max([b[1] for b in bounds], axis=0) -
                                   np.min([b[0] for b in bounds], axis=0)))
    if not math.isfinite(diagonal) or diagonal <= 0:
        raise ValueError('Invalid selected geometry bounding box.')
    for name, mode, fraction, scale in [
        ('BaseLen', 'BaseAbsRel', 'BaseLenFrac', diagonal),
        ('MinLen', 'MinAbsRel', 'MinFrac', None),
        ('MaxGap', 'MaxGapAbsRel', 'MaxGapFrac', None),
    ]:
        mode_value = vsp.GetParmVal(parm(density, mode, group))
        if mode_value == vsp.REL:
            if scale is None:
                scale = vsp.GetParmVal(parm(density, 'BaseLen', group))
            value = vsp.GetParmVal(parm(density, fraction, group)) * scale
            fixed[set_parm(density, name, group, value)] = value
        elif mode_value != vsp.ABS:
            raise ValueError(f'Invalid length mode {mode}: {mode_value}')
        check_errors('Resolve relative lengths')
    for pid, expected in fixed.items():
        actual = vsp.GetParmVal(pid)
        check_errors('Read back settings')
        if not math.isclose(actual, expected, rel_tol=1e-10, abs_tol=0):
            raise RuntimeError(f'Native setting mismatch {vsp.GetParmName(pid)}: {actual} != {expected}')
    effective = {}
    for name in ['BaseLen', 'MinLen', 'MaxGap', 'NCircSeg', 'GrowRatio', 'RigorLimit',
                 'BaseAbsRel', 'MinAbsRel', 'MaxGapAbsRel', 'BaseLenFrac', 'MinFrac', 'MaxGapFrac']:
        effective[name] = float(vsp.GetParmVal(parm(density, name, group)))
        check_errors(f'Read {name}')
    if (not all(math.isfinite(v) for v in effective.values()) or
            not 0 < effective['MinLen'] <= effective['BaseLen'] or
            effective['MaxGap'] <= 0 or effective['NCircSeg'] < 3 or
            not 1 <= effective['GrowRatio'] <= 10):
        raise ValueError(f'Invalid effective mesh settings: {effective}')
    summary = dict(VSP_Version=version, Geom_Set=selected_set, Native_Geom_Set=geom_set,
                   Geom_Names=[g['Name'] for g in geometry], Geometry=geometry,
                   Selected_BBox_Diagonal=diagonal, Effective_Density=effective, Base_Len=effective['BaseLen'],
                   Min_Len=effective['MinLen'], Max_Gap=effective['MaxGap'],
                   NCircSeg=effective['NCircSeg'], Growth_Ratio=effective['GrowRatio'],
                   Rigor_Limit=bool(effective['RigorLimit']),
                   Intersect_SubSurfaces=request['intersect_subsurfaces'], Multi_Solid=request['multi_solid'],
                   Length_Unit='model unit (no conversion)')
    print(json.dumps(summary, indent=2), flush=True)
    output = request_path.parent / 'mesh.stl'
    vsp.SetComputationFileName(vsp.CFD_STL_TYPE, str(output))
    check_errors('SetComputationFileName')
    print('ComputeCFDMesh', flush=True)
    start = time.monotonic()
    vsp.ComputeCFDMesh(geom_set, vsp.SET_NONE, vsp.CFD_STL_TYPE)
    check_errors('ComputeCFDMesh')
    summary['Mesh_Elapsed_Seconds'] = time.monotonic() - start
    if not output.is_file() or not output.stat().st_size:
        raise RuntimeError('Native CFD Mesh did not generate a nonempty STL.')
    (request_path.parent / 'result.json').write_text(json.dumps(summary, indent=2, allow_nan=False), encoding='utf-8')
    print('Native STL written', flush=True)


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] != '--worker':
        raise SystemExit('Internal worker: --worker request.json')
    _cfd_mesh_worker(sys.argv[2])

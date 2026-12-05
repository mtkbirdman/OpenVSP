"""Export native OpenVSP 3.50.5 STL, optionally after CompGeom trimming."""
from __future__ import annotations

import hashlib
import json
import math
from numbers import Integral, Real
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

from ..core.util import find_one_geom, import_openvsp
from ._surface_mesh import _read_ascii_stl, _analyze_surface_mesh, _prepare_exported_stl


SECTION_TYPES = ('Wing', 'Fuselage', 'Stack')
SUPPORTED_TYPES = (*SECTION_TYPES, 'Pod', 'Ellipsoid')
COUNT_FIELDS = ('Num_Comps', 'Total_Num_Meshes', 'Total_Num_Tris', 'Num_Meshes',
                'Num_Degen_Tris_Removed', 'Num_Open_Meshes_Removed', 'Num_Open_Meshes_Merged')
TOTAL_FIELDS = ('Total_Theo_Area', 'Total_Wet_Area', 'Total_Theo_Vol', 'Total_Wet_Vol')
FAILURE_FIELDS = ('Num_Boundary_Edges', 'Num_NonManifold_Edges', 'Num_NonManifold_Vertices',
                  'Num_Degenerate_Tris', 'Num_Duplicate_Tris', 'Num_Orientation_Errors')
NATIVE_ERRORS = ('triangle_context_options Error', 'triangle_mesh_create Error')


def _sha(path):
    with Path(path).open('rb') as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
        return h.hexdigest()


def _write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False), encoding='utf-8')


def _positive_int(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral) or value <= 0:
        raise ValueError(f'{name} must be a positive integer.')
    return int(value)


def _scaled_count(old, scale):
    return 1 + max(1, math.floor(scale * (old - 1) + 0.5))


def _normalize_overrides(overrides):
    """Validate and canonicalize JSON-compatible override keys."""
    if overrides is None:
        return {}
    if not isinstance(overrides, dict):
        raise ValueError('tessellation_overrides must be a mapping.')
    result = {}
    for geom, fields in overrides.items():
        if not isinstance(geom, str) or not geom.strip() or not isinstance(fields, dict):
            raise ValueError('Expected Geom name and parameter mapping.')
        out = {}
        for key, value in fields.items():
            if key in ('Tess_U', 'Tess_W', 'CapUMinTess'):
                out[key] = _positive_int(value, key)
            elif key == 'SectTess_U' and isinstance(value, dict):
                out[key] = {str(_positive_int(i, 'XSec index')): _positive_int(n, key)
                            for i, n in value.items()}
            else:
                raise ValueError(f'Unsupported tessellation override: {key!r}')
        result[geom] = out
    return result


def vsp_export_stl(input_vsp3_path, output_stl_path, *, geom_set=None, geom_names=None,
                   trim=True, multi_solid=False, tessellation_scale=1.0,
                   tessellation_overrides=None, max_input_triangles=250_000,
                   max_triangles=500_000, timeout=3600, verbose=1):
    """Export native ASCII STL with bounded numerical seam normalization in a separate OpenVSP process.

    trim=True exports only the new CompGeom MeshGeom. trim=False exports raw
    component surfaces (may overlap; never interpreted as a Boolean union).
    Supports ordinary positive-volume Wing/Fuselage/Stack/Pod/Ellipsoid Geoms.
    Scale acts on tessellation intervals, overrides then specify absolute counts.
    max_input_triangles is a preflight estimate limit, also checked against
    CompGeom's measured starting count afterwards; max_triangles is an exact
    publication limit, NOT a native allocation limit. No automatic coarsening.
    Returns (regions, summary); publishes STL last, never overwrites outputs.
    Native timeout excludes Python validation. Failure preserves diagnostics.
    For trim=True only, numerical seam normalization may identify open-boundary
    vertices within 1e-12 times the bounding-box diagonal. A corrected STL
    is re-read and checked exactly; the raw native STL is retained as .raw.stl.
    No general repair, unit conversion, self-intersection or CFD check.
    """
    start = time.monotonic()
    source = Path(input_vsp3_path).expanduser().resolve()
    target = Path(output_stl_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(source)
    if source.suffix.lower() != '.vsp3' or target.suffix.lower() != '.stl':
        raise ValueError('Expected .vsp3 input and .stl output.')
    outputs = [target.with_suffix(s) for s in ('.regions.csv', '.tessellation.csv', '.summary.json', '.stl.log')] + [target]
    for path in [*outputs, target.with_suffix('.raw.stl')]:
        if path.exists() or path.is_symlink():
            raise FileExistsError(path)
    if geom_set is not None and (isinstance(geom_set, bool) or not isinstance(geom_set, Integral) or geom_set < 0):
        raise ValueError('geom_set must be a nonnegative integer.')
    if geom_names is not None:
        if geom_set is not None or isinstance(geom_names, (str, bytes)):
            raise ValueError('Specify geom_set or geom_names, not both.')
        geom_names = list(geom_names)
        if not geom_names or any(not isinstance(n, str) or not n.strip() for n in geom_names) or len(set(geom_names)) != len(geom_names):
            raise ValueError('geom_names must contain unique nonempty names.')
    for name, value in [('trim', trim), ('multi_solid', multi_solid)]:
        if not isinstance(value, bool):
            raise ValueError(f'{name} must be bool.')
    for name, value in [('tessellation_scale', tessellation_scale), ('timeout', timeout)]:
        if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value) or value <= 0:
            raise ValueError(f'{name} must be positive and finite.')
    if not isinstance(verbose, Integral) or verbose not in (0, 1, 2):
        raise ValueError('verbose must be 0, 1 or 2.')
    request = dict(input_vsp3=str(source), geom_set=None if geom_set is None else int(geom_set),
                   geom_names=geom_names, trim=trim, multi_solid=multi_solid,
                   tessellation_scale=float(tessellation_scale), tessellation_overrides=_normalize_overrides(tessellation_overrides),
                   max_input_triangles=_positive_int(max_input_triangles, 'max_input_triangles'),
                   max_triangles=_positive_int(max_triangles, 'max_triangles'))
    target.parent.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix=f'.{target.stem}-stl-', dir=target.parent))
    created = []
    try:
        digest = _sha(source)
        _write_json(scratch / 'request.json', request)
        # Copy the model so native file defaults cannot modify the original.
        shutil.copyfile(source, scratch / 'input.vsp3')
        if _sha(scratch / 'input.vsp3') != digest:
            raise RuntimeError('Input changed while copying.')
        log_path = scratch / 'native.log'
        env = os.environ.copy()
        env['PYTHONPATH'] = os.pathsep.join(filter(None, [str(Path(__file__).resolve().parents[2]), env.get('PYTHONPATH')]))
        env['PYTHONDONTWRITEBYTECODE'] = '1'
        if verbose:
            print(f'STL: {source.name}; trim={trim}, scale={tessellation_scale:g}', flush=True)
        with log_path.open('wb') as log:
            completed = subprocess.run([sys.executable, '-u', '-m', 'openvsppy.geometry.AnalysisSTL', '--worker', str(scratch/'request.json')],
                                       cwd=scratch, env=env, stdin=subprocess.DEVNULL, stdout=log,
                                       stderr=subprocess.STDOUT, timeout=float(timeout), check=False)
        log_text = log_path.read_text(encoding='utf-8', errors='replace')
        if verbose == 2:
            print(log_text)
        if completed.returncode:
            raise RuntimeError(f'Native STL worker exited with code {completed.returncode} (0x{completed.returncode & 0xffffffff:08X}).')
        summary = json.loads((scratch/'result.json').read_text(encoding='utf-8'))
        regions, summary, mesh_path = _validate_stl_output(
            scratch, request, summary, log_text, source=source, target=target, digest=digest, start=start)
        if _sha(source) != digest:
            raise RuntimeError('Original model changed during execution.')
        artifacts = list(zip([scratch/'regions.csv', scratch/'tessellation.csv', scratch/'summary.json', log_path, mesh_path], outputs))
        if mesh_path != scratch/'mesh.stl':
            artifacts.insert(-1, (scratch/'mesh.stl', target.with_suffix('.raw.stl')))
        for inp, out in artifacts:
            with out.open('xb') as dst:
                created.append(out)
                with inp.open('rb') as src:
                    shutil.copyfileobj(src, dst)
    except BaseException as exc:
        for path in created:
            path.unlink(missing_ok=True)
        if isinstance(exc, (KeyboardInterrupt, SystemExit)):
            print(f'STL diagnostics: {scratch}', file=sys.stderr, flush=True)
            raise
        if isinstance(exc, subprocess.TimeoutExpired):
            raise TimeoutError(f'STL worker timed out after {timeout}s; diagnostics: {scratch}') from exc
        raise RuntimeError(f'{exc} Diagnostics: {scratch}') from exc
    shutil.rmtree(scratch, ignore_errors=True)
    if verbose:
        print(f"STL: {summary['Num_Tris']:,} triangles; basic validation passed in {summary['Total_Elapsed_Seconds']:.1f}s", flush=True)
    return regions, summary



def _validate_stl_output(scratch, request, summary, log_text, *, source, target, digest, start):
    """Shared post-native validation for normal export and offline replay."""
    raw_path = scratch/'mesh.stl'
    regions, diagnostics, mesh_path = _prepare_exported_stl(
        raw_path, scratch/'normalized.stl', request['max_triangles'], trim=request['trim'])
    summary.update(diagnostics)
    summary.update(Input_VSP3=str(source), Output_STL=str(target), Input_SHA256=digest,
                   Requested_Settings=request, OpenFOAM_Compatibility_Checked=False,
                   Raw_STL_SHA256=_sha(raw_path), Output_STL_SHA256=_sha(mesh_path),
                   Total_Elapsed_Seconds=time.monotonic()-start)
    failures = [field for field in FAILURE_FIELDS if summary[field]]
    if summary['Estimated_Input_Triangles'] > request['max_input_triangles']:
        failures.append('Estimated_Input_Triangles exceeds limit')
    warnings = []
    if summary['Vertex_Merge_Status'] == 'APPLIED':
        warnings.append(f"Normalized {summary['Num_Merged_Vertices']} numerical boundary vertices; original STL retained.")
    elif summary['Vertex_Merge_Status'] == 'REJECTED':
        warnings.append("Numerical boundary normalization refused: " + summary['Vertex_Merge_Reason'])
    errors = {key: log_text.count(key) for key in NATIVE_ERRORS}
    summary['Native_Error_Counts'] = errors
    failures.extend(key for key, count in errors.items() if count)
    if not summary['Total_Area'] > 0 or not math.isfinite(summary['Signed_Volume']):
        failures.append('Invalid area or volume')
    if request['trim']:
        cg = summary['CompGeom']
        if cg['Total_Num_Tris'] > request['max_input_triangles']:
            failures.append('CompGeom_Input_Triangles exceeds limit')
        if cg['Num_Open_Meshes_Removed']:
            failures.append('CompGeom removed open meshes')
        if cg['Num_Open_Meshes_Merged']:
            warnings.append(f"CompGeom merged {cg['Num_Open_Meshes_Merged']} open meshes: {cg['Meshes_Merged_Names']}")
        if cg['Num_Degen_Tris_Removed']:
            warnings.append(f"CompGeom removed {cg['Num_Degen_Tris_Removed']} degenerate triangles")
        for field, observed, expected in [('Area', summary['Total_Area'], cg['Total_Wet_Area']),
                                           ('Volume', summary['Signed_Volume'], cg['Total_Wet_Vol'])]:
            if expected <= 0 or observed <= 0:
                failures.append(f'Nonpositive {field}')
                summary[f'CompGeom_{field}_Relative_Difference'] = None
            else:
                diff = (observed-expected)/expected
                summary[f'CompGeom_{field}_Relative_Difference'] = diff
                if abs(diff) > .0001:
                    warnings.append(f'CompGeom/STL {field} difference {diff:.6%} exceeds provisional 0.01% target')
    else:
        warnings.append('Raw STL: intersecting component surfaces are not trimmed; not a validated union.')
    if any(v <= 0 for v in summary['Component_Signed_Volumes']):
        warnings.append('Nonpositive signed volume in at least one connected component; orientation needs review.')
    if request['multi_solid'] and any(not n or any(c.isspace() for c in n) for n in regions.Region_Name):
        warnings.append('Empty or whitespace-containing region name; review OpenFOAM patch naming.')
    summary.update(Basic_Validation_Passed=not failures, Validation_Failures=failures, Warnings=warnings)
    regions.to_csv(scratch/'regions.csv', index=False)
    _write_json(scratch/'summary.json', summary)
    for warning in warnings:
        print('WARNING: '+warning, flush=True)
    if failures:
        raise RuntimeError('STL validation failed: '+', '.join(failures))
    return regions, summary, mesh_path

def _stl_worker(request_path):
    request_path = Path(request_path).resolve()
    scratch = request_path.parent
    r = json.loads(request_path.read_text(encoding='utf-8'))
    vsp = import_openvsp()
    version = str(vsp.GetVSPVersion())
    if '3.50.5' not in version:
        raise RuntimeError(f'OpenVSP 3.50.5 required, found {version!r}')
    mgr = vsp.ErrorMgrSingleton.getInstance()

    def check(stage):
        errors = []
        while mgr.GetNumTotalErrors():
            errors.append(mgr.PopLastError().GetErrorString())
        if errors:
            raise RuntimeError(f'{stage}: ' + '\n'.join(errors))

    def parm(container, name, group):
        pid = vsp.FindParm(container, name, group)
        check(f'FindParm {group}/{name}')
        if not pid or pid == 'NONE':
            raise RuntimeError(f'Missing Parm {group}/{name}')
        return pid

    def set_value(pid, value):
        lower, upper = vsp.GetParmLowerLimit(pid), vsp.GetParmUpperLimit(pid)
        check('Parm bounds')
        if not lower <= value <= upper:
            raise ValueError(f'Parm {vsp.GetParmName(pid)}: {value} outside [{lower}, {upper}]')
        vsp.SetParmVal(pid, value)
        check('SetParmVal')

    vsp.ClearVSPModel()
    vsp.ReadVSPFile(str(scratch/'input.vsp3'))
    check('ReadVSPFile')
    vsp.Update()
    check('Update')
    original = list(vsp.FindGeoms())
    selected_set = vsp.SET_ALL if r['geom_set'] is None else r['geom_set']
    if not 0 <= selected_set < vsp.GetNumSets():
        raise ValueError('Invalid Geometry Set.')
    selected = ([find_one_geom(vsp, n) for n in r['geom_names']] if r['geom_names'] is not None
                else list(vsp.GetGeomSetAtIndex(selected_set)))
    check('Select geometry')
    if not selected:
        raise ValueError('Selected geometry set is empty.')
    # Freeze selection independently of visibility and of the new MeshGeom.
    work_set = vsp.SET_FIRST_USER
    if work_set >= vsp.GetNumSets():
        raise ValueError('No user-defined set available.')
    for gid in original:
        vsp.SetSetFlag(gid, work_set, gid in selected)
    check('Freeze geometry set')
    if set(vsp.GetGeomSetAtIndex(work_set)) != set(selected):
        raise RuntimeError('Geometry selection mismatch.')
    geom_names = [str(vsp.GetGeomName(g)) for g in selected]
    if set(r['tessellation_overrides']) - set(geom_names):
        raise ValueError('Override names must belong to selected geometry.')
    for name in r['tessellation_overrides']:
        if geom_names.count(name) != 1:
            raise ValueError(f'Ambiguous override name: {name}')
    rows, geometry = [], []
    # A small fixed UV check detects accidental continuous shape changes.
    u = np.repeat(np.linspace(0, 1, 5), 9).tolist()
    w = np.tile(np.linspace(0, 1, 9), 5).tolist()

    def snapshot(gid, count):
        result = []
        for i in range(count):
            result.append(np.array([(p.x(), p.y(), p.z()) for p in vsp.CompVecPnt01(gid, i, u, w)]))
        check('Fixed UV snapshot')
        a = np.asarray(result)
        if a.shape != (count, len(u), 3) or not np.isfinite(a).all():
            raise RuntimeError('Invalid fixed UV snapshot.')
        return a

    before = {}
    for gid, name in zip(selected, geom_names):
        kind = str(vsp.GetGeomTypeName(gid)).title()
        count = vsp.GetTotalNumSurfs(gid)
        main_count = vsp.GetNumMainSurfs(gid)
        check('Geometry metadata')
        if kind not in SUPPORTED_TYPES or count <= 0 or main_count <= 0:
            raise ValueError(f'{name}: unsupported Geom type {kind!r} or empty surfaces.')
        if any(vsp.GetGeomVSPSurfCfdType(gid, i) != vsp.CFD_NORMAL for i in range(main_count)):
            raise ValueError(f'{name}: unsupported CFD surface type.')
        check('Surface type')
        before[gid] = snapshot(gid, count)
        geometry.append(dict(ID=gid, Name=name, Type=kind, Num_Total_Surfs=count))
    for g in geometry:
        gid, name, kind = g['ID'], g['Name'], g['Type']
        overrides = r['tessellation_overrides'].get(name, {})
        parms = [('Tess_W', None, parm(gid, 'Tess_W', 'Shape')),
                 ('CapUMinTess', None, parm(gid, 'CapUMinTess', 'EndCap'))]
        if kind in SECTION_TYPES:
            if vsp.GetNumXSecSurfs(gid) != 1:
                raise ValueError(f'{name}: expected one XSec surface.')
            xs = vsp.GetXSecSurf(gid, 0)
            for i in range(1, vsp.GetNumXSec(xs)):
                pid = vsp.GetXSecParm(vsp.GetXSec(xs, i), 'SectTess_U')
                check('SectTess_U')
                if not pid or pid == 'NONE':
                    raise RuntimeError('SectTess_U not found.')
                parms.append(('SectTess_U', i, pid))
        else:
            parms.append(('Tess_U', None, parm(gid, 'Tess_U', 'Shape')))
        allowed = {(key, str(i) if i is not None else None) for key, i, _ in parms}
        for key, value in overrides.items():
            keys = [(key, i) for i in value] if key == 'SectTess_U' else [(key, None)]
            if any(k not in allowed for k in keys):
                raise ValueError(f'{name}: unsupported override {key}: {value}')
        for key, i, pid in parms:
            old = int(vsp.GetParmVal(pid))
            requested = _scaled_count(old, r['tessellation_scale'])
            if i is None:
                requested = overrides.get(key, requested)
            else:
                requested = overrides.get(key, {}).get(str(i), requested)
            # Leave saved values untouched at scale=1 with no override.
            if requested != old:
                set_value(pid, requested)
            rows.append(dict(Geom_ID=gid, Geom_Name=name, Parm_Name=key, XSec_Index=i,
                             Original=old, Requested=requested, Parm_ID=pid))
    vsp.Update()
    check('Tessellation Update')
    for row in rows:
        row['Actual'] = int(vsp.GetParmVal(row.pop('Parm_ID')))
        if row['Actual'] != row['Requested']:
            print(f"WARNING: native rounded {row['Geom_Name']} {row['Parm_Name']}: {row['Requested']} -> {row['Actual']}", flush=True)
            if row['Parm_Name'] != 'Tess_W':
                raise RuntimeError('Unexpected tessellation readback.')
    pd.DataFrame(rows).to_csv(scratch/'tessellation.csv', index=False)
    total = 0
    max_delta = 0.
    for g in geometry:
        gid, count = g['ID'], g['Num_Total_Surfs']
        if vsp.GetTotalNumSurfs(gid) != count:
            raise RuntimeError('Surface count changed after tessellation.')
        delta = float(np.linalg.norm(snapshot(gid, count) - before[gid], axis=-1).max())
        max_delta = max(max_delta, delta)
        if delta > 1e-8:
            raise RuntimeError(f"Fixed UV coordinate changed: {g['Name']} {delta:g}")
        g['Tessellation'] = []
        for i in range(count):
            ut, wt = vsp.GetUWTess01(gid, i)
            check('GetUWTess01')
            if len(ut) < 2 or len(wt) < 2 or not np.isfinite(ut).all() or not np.isfinite(wt).all():
                raise RuntimeError('Invalid native tessellation vectors.')
            n = 2*(len(ut)-1)*(len(wt)-1)
            total += n
            g['Tessellation'].append(dict(Surface=i, Num_U=len(ut), Num_W=len(wt), Estimated_Triangles=n))
    summary = dict(VSP_Version=version, Trim=r['trim'], Multi_Solid=r['multi_solid'],
                   Geom_Set=r['geom_set'], Native_Geom_Set=int(work_set), Geom_Names=geom_names,
                   Geometry=geometry, Estimated_Input_Triangles=total, CompGeom_Input_Triangles=None,
                   Fixed_UV_Max_Difference=max_delta, Fixed_UV_Samples_Per_Surface=len(u),
                   Length_Unit='model unit (no conversion)', Max_Input_Triangles=r['max_input_triangles'],
                   Max_Triangles=r['max_triangles'], CompGeom=None)
    _write_json(scratch/'preflight.json', summary)
    print(f'Estimated input triangles: {total:,}', flush=True)
    if total > r['max_input_triangles']:
        raise ValueError('Estimated input triangle count exceeds limit; CompGeom not started.')
    start = time.monotonic()
    if r['trim']:
        count = vsp.GetNumResults('Comp_Geom')
        print('ComputeCompGeom', flush=True)
        mesh_id = vsp.ComputeCompGeom(work_set, False, 0)
        check('ComputeCompGeom')
        if not mesh_id or mesh_id == 'NONE' or mesh_id in original or mesh_id not in vsp.FindGeoms() or str(vsp.GetGeomTypeName(mesh_id)).lower() != 'mesh':
            raise RuntimeError('CompGeom did not generate a new MeshGeom.')
        if vsp.GetNumResults('Comp_Geom') != count+1:
            raise RuntimeError('Expected exactly one new Comp_Geom result.')
        rid = vsp.FindResultsID('Comp_Geom', count)
        if tuple(vsp.GetStringResults(rid, 'Mesh_GeomID')) != (mesh_id,):
            raise RuntimeError('CompGeom result/mesh ID mismatch.')
        available = set(vsp.GetAllDataNames(rid))
        fields = set(COUNT_FIELDS + TOTAL_FIELDS + ('Meshes_Removed_Names', 'Meshes_Merged_Names'))
        if fields - available:
            raise RuntimeError(f'Missing CompGeom result fields: {sorted(fields-available)}')
        cg = {}
        for keys, getter, cast in [(COUNT_FIELDS, vsp.GetIntResults, int), (TOTAL_FIELDS, vsp.GetDoubleResults, float)]:
            for key in keys:
                values = list(getter(rid, key))
                if len(values) != 1 or not math.isfinite(values[0]) or values[0] < 0:
                    raise RuntimeError(f'Invalid CompGeom result: {key}')
                cg[key] = cast(values[0])
        for key in ('Meshes_Removed_Names', 'Meshes_Merged_Names', 'Tag_Name'):
            if key in available:
                cg[key] = list(vsp.GetStringResults(rid, key))
        for key, getter, cast in [('Num_Tags', vsp.GetIntResults, int), ('Tag_ID', vsp.GetIntResults, int), ('Tag_Wet_Area', vsp.GetDoubleResults, float)]:
            if key in available:
                cg[key] = [cast(x) for x in getter(rid, key)]
        check('CompGeom results')
        summary.update(CompGeom=cg, CompGeom_Input_Triangles=cg['Total_Num_Tris'])
        _write_json(scratch/'compgeom.json', cg)
        if cg['Total_Num_Tris'] > r['max_input_triangles']:
            raise RuntimeError('Measured CompGeom input triangle count exceeds limit.')
        for gid in vsp.FindGeoms():
            vsp.SetSetFlag(gid, work_set, gid == mesh_id)
        check('Select only generated MeshGeom')
        if list(vsp.GetGeomSetAtIndex(work_set)) != [mesh_id]:
            raise RuntimeError('Export set does not contain only generated MeshGeom.')
    summary['CompGeom_Elapsed_Seconds'] = time.monotonic()-start if r['trim'] else None
    vehicle = vsp.GetVehicleID()
    for name, value in [('MultiSolid', int(r['multi_solid'])), ('ExportPropMainSurf', 0)]:
        pid = parm(vehicle, name, 'STLSettings')
        set_value(pid, value)
        if vsp.GetParmVal(pid) != value:
            raise RuntimeError(f'{name} readback mismatch.')
    vsp.Update()
    check('Export Update')
    print('ExportFile EXPORT_STL', flush=True)
    start = time.monotonic()
    exported = vsp.ExportFile(str(scratch/'mesh.stl'), work_set, vsp.EXPORT_STL)
    check('ExportFile')
    if r['trim'] and exported != mesh_id:
        raise RuntimeError('Exported MeshGeom does not match CompGeom.')
    if not r['trim'] and (not exported or exported == 'NONE' or exported in original or exported not in vsp.FindGeoms()):
        raise RuntimeError('Raw export did not create a new MeshGeom.')
    if not (scratch/'mesh.stl').is_file() or not (scratch/'mesh.stl').stat().st_size:
        raise RuntimeError('Native STL missing or empty.')
    summary['Export_Elapsed_Seconds'] = time.monotonic()-start
    _write_json(scratch/'result.json', summary)
    print('Native STL written', flush=True)


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] != '--worker':
        raise SystemExit('Internal worker: --worker request.json')
    _stl_worker(sys.argv[2])

"""Geometry-only post-validation tessellation and reload checks for CRM-HS.

Run in the native OpenVSP environment. Keep the dense candidate immutable.
No VSPAERO computation, CFD mesh, or automatic example promotion.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

KEYS = ('wing', 'horizontal_tail', 'fuselage', 'fairing', 'nacelle', 'pylon')
COUNTS = dict(zip(KEYS, (28, 11, 16, 15, 14, 21)))
CASES = {**{key: (key,) for key in KEYS}, 'body': ('fuselage', 'fairing'),
         'wing_pylon': ('wing', 'pylon'), 'nacelle_pylon': ('nacelle', 'pylon'), 'all': KEYS}
TESS_W = 33
COORD_TOL_M = 1e-8


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def candidate(run):
    folder = run / 'pipeline/integrated'
    report = read(folder / 'candidate.json')
    model = folder / report['model']
    require(report['component'] == 'all' and report['reloaded'] and not report['pylon_blend'], 'Invalid dense candidate')
    require(sha256(model) == report['model_sha256'], 'Dense model hash mismatch')
    return model, report


def load_model(run, model):
    from openvsppy.core.util import import_openvsp, find_one_geom
    vsp = import_openvsp()
    require('3.50.5' in str(vsp.GetVSPVersion()), 'OpenVSP 3.50.5 required')
    vsp.ClearVSPModel()
    vsp.ReadVSPFile(str(model))
    vsp.Update()
    names = read(run / 'data/aircraft.json')['names']
    ids = {key: find_one_geom(vsp, names[key]) for key in KEYS}
    require(set(ids.values()) == set(vsp.FindGeoms()), 'Unexpected Geom membership')
    return vsp, ids, names


def snapshot(vsp, ids, reference):
    """Fixed continuous UV grid, including symmetry copies; independent of Tess_U/W."""
    from openvsppy.core.util import find_geom_parm
    state, coordinates = {}, {}
    for key, gid in ids.items():
        count = int(vsp.GetNumXSec(vsp.GetXSecSurf(gid, 0)))
        require(count == COUNTS[key], f'{key}: unexpected XSec count {count}')
        surfaces = int(vsp.GetTotalNumSurfs(gid))
        tess_id = find_geom_parm(vsp, gid, ('Tess_W',), ('Shape',))
        require(bool(tess_id), f'{key}: missing Tess_W')
        state[key] = {'name': str(vsp.GetGeomName(gid)), 'type': str(vsp.GetGeomTypeName(gid)),
                      'xsec_count': count, 'surface_count': surfaces,
                      'set_flags': [bool(vsp.GetSetFlag(gid, i)) for i in range(vsp.GetNumSets())],
                      'tess_w': int(round(vsp.GetParmVal(tess_id)))}
        u, w = np.meshgrid(reference[key+'_u'], reference[key+'_w'], indexing='ij')
        for i in range(surfaces):
            q = vsp.CompVecPnt01(gid, i, u.ravel().tolist(), w.ravel().tolist())
            coordinates[f'{key}:{i}'] = np.array([(p.x(), p.y(), p.z()) for p in q])
    return state, coordinates


def compare_snapshots(before, after, xyz_before, xyz_after):
    require(set(before) == set(after) == set(KEYS), 'Geom keys changed')
    require(set(xyz_before) == set(xyz_after), 'Surface keys changed')
    require(after['wing']['tess_w'] == TESS_W, 'Reference Tess_W=33 not retained after reload')
    rows = {}
    for key in KEYS:
        require({k:v for k,v in before[key].items() if k!='tess_w'} ==
                {k:v for k,v in after[key].items() if k!='tess_w'}, f'{key}: topology or set membership changed')
        rows[key] = {'before': before[key], 'after': after[key], 'surfaces': {}}
        for name in xyz_before:
            if not name.startswith(key+':'):
                continue
            x, y = xyz_before[name], xyz_after[name]
            require(x.shape == y.shape and x.ndim == 2 and x.shape[1] == 3 and len(x)>0, f'{name}: invalid coordinate shape')
            require(np.isfinite(x).all() and np.isfinite(y).all(), f'{name}: nonfinite coordinates')
            d = np.linalg.norm(x-y, axis=1)
            maximum = float(d.max())
            rows[key]['surfaces'][name] = {'count': len(d), 'max_m': maximum, 'rms_m': float(np.sqrt(np.mean(d*d)))}
            require(maximum <= COORD_TOL_M, f'{name}: coordinates changed by {maximum} m')
    return rows


def equalize(run, out):
    from openvsppy.vspaero.VSPAEROMesh import equalize_vspaero_tessellation
    model, report = candidate(run)
    review = read(run/'geometry_release_review.json')
    require(review['execution_status']=='COMPLETED' and review['model_sha256']==report['model_sha256'], 'Dense geometry review not completed or hash mismatch')
    require(all(v=='PASSED' for v in review['native_health_status'].values()), 'Dense native checks did not complete')
    refpath = run/'reference_grid.npz'
    with np.load(refpath) as ref:
        vsp, ids, names = load_model(run, model)
        before, xyz_before = snapshot(vsp, ids, ref)
        target = out/'CRM-HS-equal-tess33.vsp3'
        require(not target.exists(), 'Refusing to overwrite final candidate')
        table = equalize_vspaero_tessellation(model, target, names['wing'], TESS_W,
                                               geom_names=[names[k] for k in KEYS],
                                               tolerance=0.10, max_iterations=4)
        table.to_csv(out/'equal_tess_report.csv', index=False)
        require(len(table)==len(KEYS) and set(table['geom_name'])==set(names.values()) and (table['status']=='adjusted').all(), 'Equalization did not adjust all six Geoms')
        vsp, ids, _ = load_model(run, target)
        after, xyz_after = snapshot(vsp, ids, ref)
        rows = compare_snapshots(before, after, xyz_before, xyz_after)
    require(sha256(model)==report['model_sha256'], 'Dense candidate was modified')
    write(out/'equal_tess_summary.json', {'status':'PASS', 'scope':'Fixed UV coordinate, XSec, surface and set invariance; no solver or mesh convergence claim',
         'input_model_sha256':report['model_sha256'], 'output_model':target.name, 'output_model_sha256':sha256(target),
         'reference_grid_sha256':sha256(refpath), 'reference_wing':names['wing'], 'requested_tess_w':TESS_W,
         'coordinate_tolerance_m':COORD_TOL_M, 'components':rows, 'formal_acceptance':'NOT_VERIFIED'})
    print('Equal tess 33 saved and reloaded:', target, flush=True)


def compgeom(run, out, case):
    from openvsppy.geometry.AnalysisCompGeom import vsp_comp_geom
    root = run/'equal_tess33'
    equal = read(root/'equal_tess_summary.json')
    model = root/equal['output_model']
    require(equal['status']=='PASS' and sha256(model)==equal['output_model_sha256'], 'Equalized model hash mismatch')
    vsp, ids, _ = load_model(run, model)
    table, summary = vsp_comp_geom(vsp, geom_ids=[ids[k] for k in CASES[case]], verbose=2)
    table.to_csv(out/'components.csv', index=False)
    write(out/'summary.json', {'case':case,'model_sha256':equal['output_model_sha256'],'summary':summary})


def supervise(run):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    from run_native_pytest import execute_command
    root = run/'equal_tess33'
    root.mkdir(exist_ok=False)
    records = {}
    def stage(name, mode, out, extra=(), timeout=1800):
        out.mkdir(parents=True,exist_ok=True)
        log = root/(name+'.log')
        cmd = [sys.executable,'-u',str(Path(__file__).resolve()),mode,'--run',str(run),'--out',str(out),*extra]
        print('[START]',name,flush=True)
        records[name]={'status':'RUNNING','log':str(log)};write(root/'stage_status.json',records)
        status,elapsed,rc=execute_command(cmd,log,timeout,30,cwd=out)
        records[name]={'status':status,'seconds':elapsed,'returncode':rc,'log':str(log)};write(root/'stage_status.json',records)
        print('[END]',name,status,elapsed,flush=True)
        return status=='PASSED'
    require(stage('equalize','equalize',root), 'Equal tess or reload invariance failed')
    for case in CASES:
        stage('compgeom_'+case,'compgeom',root/'compgeom'/case,('--case',case),timeout=900)
    require(all(x['status']=='PASSED' for x in records.values()), 'Post-equalization CompGeom execution failed')
    equal=read(root/'equal_tess_summary.json')
    before=read(run/'native_health/compgeom_summary.json')['cases']
    cases={}; changes={}
    for case in CASES:
        result=read(root/'compgeom'/case/'summary.json')
        require(result['model_sha256']==equal['output_model_sha256'],'CompGeom model hash mismatch')
        cases[case]=result['summary']
        changes[case]={key:cases[case][key]-before[case][key] for key in ('Total_Theo_Area','Total_Wet_Area','Total_Theo_Vol','Total_Wet_Vol')}
    overlaps={}
    for case in ('body','wing_pylon','nacelle_pylon'):
        overlaps[case]=sum(cases[k]['Total_Wet_Vol'] for k in CASES[case])-cases[case]['Total_Wet_Vol']
    write(root/'compgeom_summary.json',{'model_sha256':equal['output_model_sha256'],'cases':cases,'differences_from_dense':changes,
          'overlap_proxies_m3':overlaps,'formal_acceptance':'NOT_VERIFIED'})
    # Execution success is distinct from geometry and CompGeom acceptance.
    review_path=run/'geometry_release_review.json';review=read(review_path)
    review['equal_tess33']={'execution_status':'COMPLETED','output_model':str(Path('equal_tess33')/equal['output_model']),
                            'model_sha256':equal['output_model_sha256'],'coordinate_status':equal['status'],
                            'compgeom_case_count':len(cases),'overlap_proxies_m3':overlaps,
                            'manual_review_required':'Review differences and open-mesh diagnostics on the coarser tessellation before promotion.'}
    write(review_path,review)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('supervise','equalize','compgeom'))
    p.add_argument('--run',type=Path,required=True)
    p.add_argument('--out',type=Path)
    p.add_argument('--case',choices=CASES)
    a=p.parse_args();run=a.run.resolve()
    if a.mode=='supervise':supervise(run)
    elif a.mode=='equalize':equalize(run,a.out.resolve())
    else:compgeom(run,a.out.resolve(),a.case)


if __name__=='__main__':
    main()

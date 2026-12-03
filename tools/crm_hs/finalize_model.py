"""Apply equal tess 33 and compare the regenerated geometry to the released sample."""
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


from build_model import DEFAULT_DATA, native_api, load_saved


def load_model(data, model):
    vsp=native_api(); aircraft=read(data/'aircraft.json')
    ids=load_saved(vsp,model,aircraft,data)
    return vsp,ids,aircraft['names']


def snapshot(vsp, ids, reference):
    """Fixed continuous UV grid, including symmetry copies; independent of Tess_U/W."""
    from openvsppy.core.util import find_geom_parm
    state, coordinates = {}, {}
    for key, gid in ids.items():
        surf = vsp.GetXSecSurf(gid, 0)
        count = int(vsp.GetNumXSec(surf))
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


def equalize(data, model, out):
    from openvsppy.vspaero.VSPAEROMesh import equalize_vspaero_tessellation
    from build_model import ROOT
    out.mkdir(parents=True,exist_ok=False)
    refpath=ROOT/'examples/models/CRM-HS/validation/geometry/reference_grid.npz'
    digest=sha256(model); target=out/'CRM-HS.vsp3'
    with np.load(refpath) as ref:
        vsp,ids,names=load_model(data,model)
        before,xyz_before=snapshot(vsp,ids,ref)
        table=equalize_vspaero_tessellation(model,target,names['wing'],TESS_W,
                                           geom_names=[names[k] for k in KEYS],tolerance=0.10,max_iterations=4)
        table.to_csv(out/'equal_tess_report.csv',index=False)
        require(len(table)==len(KEYS) and set(table['geom_name'])==set(names.values()) and (table['status']=='adjusted').all(), 'Equalization did not adjust all six Geoms')
        vsp,ids,_=load_model(data,target)
        after,xyz_after=snapshot(vsp,ids,ref)
        rows=compare_snapshots(before,after,xyz_before,xyz_after)
    require(sha256(model)==digest,'Input VSP3 was modified')
    write(out/'equal_tess_summary.json',{'status':'PASS','input_model_sha256':digest,'output_model':target.name,
          'output_model_sha256':sha256(target),'requested_tess_w':TESS_W,'coordinate_tolerance_m':COORD_TOL_M,
          'reference_grid_sha256':sha256(refpath),'components':rows,'formal_acceptance':'NOT_VERIFIED'})
    print('Equal tess 33 saved and reloaded:',target,flush=True)


def tessellation(vsp, ids):
    """Read the actual geometry and section tessellation parameters after reload."""
    from openvsppy.core.util import find_geom_parm, find_container_parm
    from openvsppy.vspaero.VSPAEROMesh import _u_tessellation_parms
    values={}
    for key,gid in ids.items():
        mode, parms = _u_tessellation_parms(vsp,gid)
        require(bool(parms),f'{key}: missing U tessellation parameters')
        w=find_geom_parm(vsp,gid,('Tess_W',),('Shape',))
        require(bool(w),f'{key}: missing Tess_W')
        cap=find_container_parm(vsp,gid,'CapUMinTess') if str(vsp.GetGeomTypeName(gid)).lower()=='wing' else ''
        values[key]={'u_mode':mode,'u_values':[int(round(vsp.GetParmVal(pid))) for pid in parms],
                     'tess_w':int(round(vsp.GetParmVal(w))),
                     'cap_tess':int(round(vsp.GetParmVal(cap))) if cap else None}
    return values


def verify(data, model, out):
    """Compare regeneration with the byte-verified sample, without CAD projections."""
    from build_model import ROOT
    sample=ROOT/'examples/models/CRM-HS'; expected=sample/'CRM-HS.vsp3'
    evidence=sample/'validation'; manifest=read(evidence/'manifest.json')
    require(sha256(expected)==manifest['model']['sha256'],'Released VSP3 hash mismatch')
    refpath=evidence/'geometry/reference_grid.npz'
    require(sha256(refpath)==manifest['files']['geometry/reference_grid.npz'],'Reference grid hash mismatch')
    out.mkdir(parents=True,exist_ok=False)
    with np.load(refpath) as ref:
        vsp,ids,_=load_model(data,expected)
        before,xyz_before=snapshot(vsp,ids,ref); tess_before=tessellation(vsp,ids)
        set_names_before=[str(vsp.GetSetName(i)) for i in range(vsp.GetNumSets())]
        vsp,ids,_=load_model(data,model)
        after,xyz_after=snapshot(vsp,ids,ref); tess_after=tessellation(vsp,ids)
        require(set_names_before==[str(vsp.GetSetName(i)) for i in range(vsp.GetNumSets())],'Set names changed')
        rows=compare_snapshots(before,after,xyz_before,xyz_after)
        require(tess_before==tess_after,'Released tessellation parameters differ')
        independent={}
        for key in KEYS:
            actual=xyz_after[key+':0'].reshape(ref[key+'_xyz'].shape)
            delta=np.linalg.norm(actual-ref[key+'_xyz'],axis=-1)
            require(np.isfinite(delta).all() and delta.max()<=1e-4,f'{key}: independent reference mismatch')
            independent[key]={'count':int(delta.size),'max_m':float(delta.max())}
    write(out/'verification.json',{'status':'PASS','scope':'Regeneration equivalence at fixed UV points, reference quantities, Geom/XSec/Sets and tessellation parameters; no CAD or aerodynamic rerun',
          'released_model_sha256':sha256(expected),'regenerated_model_sha256':sha256(model),'components':rows,'independent_reference':independent,'tessellation':tess_after,'formal_acceptance':'NOT_VERIFIED'})
    print('Regeneration equivalence PASS',flush=True)


def compgeom(data, model, out, case):
    from openvsppy.geometry.AnalysisCompGeom import vsp_comp_geom
    out.mkdir(parents=True,exist_ok=False);vsp,ids,_=load_model(data,model)
    table,summary=vsp_comp_geom(vsp,geom_ids=[ids[k] for k in CASES[case]],verbose=2)
    table.to_csv(out/'components.csv',index=False)
    write(out/'summary.json',{'case':case,'model_sha256':sha256(model),'summary':summary,'formal_acceptance':'NOT_VERIFIED'})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('equalize','verify','compgeom'))
    p.add_argument('--data',type=Path,default=DEFAULT_DATA)
    p.add_argument('--model',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--case',choices=CASES,default='all')
    a=p.parse_args();data=a.data.resolve();model=a.model.resolve();out=a.out.resolve()
    if a.mode=='equalize':equalize(data,model,out)
    elif a.mode=='verify':verify(data,model,out)
    else:compgeom(data,model,out,a.case)


if __name__=='__main__':main()

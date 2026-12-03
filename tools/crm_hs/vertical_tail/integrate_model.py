"""Integrate the frozen B4 tail without regenerating the released six Geoms."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np

from contract import ROOT, CRM, DATA, BASE_HASH, TOL, digest, load_inputs, metrics, read, write
from verify_native import measure, wing_data, geom_settings, blend_settings, validate_parameters

sys.path.insert(0, str(ROOT/'tools/crm_hs'))
sys.path.insert(0, str(ROOT/'src'))
from build_model import native_api, load_saved, build_wing, set_checked
from finalize_model import snapshot, compare_snapshots, tessellation, KEYS
from openvsppy.core.util import find_one_geom, find_container_parm, find_vspaero_settings_container
from openvsppy.vspaero.VSPAEROMesh import (
    _surface_tessellation_metrics, _u_tessellation_parms, _u_intervals,
    _u_interval_surface_lengths, _representative_w_surface_length, _u_interval_edge_medians,
)
from openvsppy.geometry.AnalysisCompGeom import vsp_comp_geom

BASE = CRM/'CRM-HS.vsp3'
EVIDENCE = CRM/'validation/vertical_tail'
MODEL_NAME = 'CRM-HS-VT.vsp3'
VT = 'vertical_tail'
SETS = {14: ('WBTV', ('wing','fuselage','fairing','horizontal_tail',VT)),
        15: ('WBNPHV', (*KEYS,VT)), 16: ('VERTICAL_TAIL', (VT,))}
CASES = { 'vertical_tail': (VT,), 'fuselage': ('fuselage',),
          'horizontal_tail': ('horizontal_tail',), 'fuselage_vt': ('fuselage',VT),
          'horizontal_tail_vt': ('horizontal_tail',VT), 'wbnph': KEYS,
          'wbtv': SETS[14][1], 'wbnphv': SETS[15][1] }
# Numerical screening thresholds, not certified solid Boolean tolerances.
ROOT_BOUNDARY_TOL_M = 1e-6
PAIR_VOLUME_ABS_M3 = 1e-3
PAIR_VOLUME_REL = 1e-4


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def evidence():
    m = read(EVIDENCE/'manifest.json')
    for name, sha in m['files'].items():
        require(digest(EVIDENCE/name) == sha, f'Evidence hash mismatch: {name}')
    a = read(EVIDENCE/'acceptance.json')
    n = read(EVIDENCE/'native_equivalence.json')
    require(a['formal_geometry_acceptance']=='FAILED' and a['local_tip_cap_rms']=='FAILED'
            and a['global_surface_distance']=='PASSED' and n['status']=='PASSED', 'Unexpected prior acceptance')
    for name in ('design_candidate.json','profile.json','native_reference.npz','manifest.json'):
        require(digest(DATA/name)==a['provenance_sha256'][name], f'Acceptance input mismatch: {name}')
    return a, n


def names(vsp):
    return [str(vsp.GetSetName(i)) for i in range(vsp.GetNumSets())]


def add_sets(vsp, ids, original_names, original_state):
    for index, (name, members) in SETS.items():
        require(index < len(original_names) and original_names[index] == f'Set_{index-3}',
                f'Set {index} is not the expected unused slot')
        require(not any(row['set_flags'][index] for row in original_state.values()),
                f'Set {index} already has members')
        vsp.SetSetName(index, name)
        for key, gid in ids.items():
            vsp.SetSetFlag(gid, index, key in members)
    # No membership in any other user-defined set.
    for index in range(vsp.SET_FIRST_USER, len(original_names)):
        if index not in SETS:
            vsp.SetSetFlag(ids[VT], index, False)
    vsp.Update()


def check_sets(vsp, ids, old_names, old_state):
    expected_names = old_names.copy()
    for i, (name, _) in SETS.items():
        expected_names[i] = name
    require(names(vsp)==expected_names, 'Set names changed unexpectedly')
    for i in range(vsp.SET_FIRST_USER, len(old_names)):
        expected = set(SETS[i][1]) if i in SETS else {k for k in KEYS if old_state[k]['set_flags'][i]}
        actual = {k for k,gid in ids.items() if vsp.GetSetFlag(gid,i)}
        require(actual==expected, f'Set membership mismatch: {i}')
    return {expected_names[i]: [k for k,gid in ids.items() if vsp.GetSetFlag(gid,i)]
            for i in range(vsp.SET_FIRST_USER,len(old_names))}


def parm_values(vsp, ids):
    # Compare semantic names and sorted values, not regenerated opaque IDs.
    result = {}
    for key,gid in ids.items():
        blocks = [list(vsp.GetGeomParmIDs(gid))]
        surf = vsp.GetXSecSurf(gid,0)
        blocks.extend(list(vsp.GetXSecParmIDs(vsp.GetXSec(surf,i))) for i in range(vsp.GetNumXSec(surf)))
        rows = {}
        for i,block in enumerate(blocks):
            for pid in block:
                label = f'{i}:{vsp.GetParmDisplayGroupName(pid)}:{vsp.GetParmName(pid)}'
                rows.setdefault(label,[]).append(float(vsp.GetParmVal(pid)))
        require(rows and all(np.isfinite(v).all() for v in rows.values()), f'Invalid parameters: {key}')
        result[key] = {k:sorted(v) for k,v in rows.items()}
    return result


def compare_parms(before, after):
    require(before.keys()==after.keys(), 'Parameter component keys changed')
    for key, rows in before.items():
        require(rows.keys()==after[key].keys(), f'Parameter names changed: {key}')
        for name, values in rows.items():
            other=after[key][name]
            require(len(values)==len(other) and np.allclose(values,other,atol=1e-10,rtol=1e-10),
                    f'Existing parameter changed: {key}/{name}')
    return {k:sum(map(len,rows.values())) for k,rows in before.items()}


def references(vsp):
    settings = find_vspaero_settings_container(vsp)
    keys = ('RefFlag','Sref','bref','cref','Xcg','Ycg','Zcg','GeomSet','ThinGeomSet')
    result={}
    for key in keys:
        pid=find_container_parm(vsp,settings,key)
        require(pid and vsp.ValidParm(pid),f'Missing reference setting: {key}')
        result[key]=float(vsp.GetParmVal(pid))
    return result


def valid_w_count(requested):
    # OpenVSP 3.50.5 Geom::m_TessW is LimIntParm(4, 1), upper bound 1001.
    w = max(33, requested)
    w += (1 - w) % 4
    require(w <= 1001, f'VT Tess_W exceeds native limit: {w}')
    return w


def adjust_tess(vsp, wing, tail):
    # Measure the existing wing, never set a parameter on it.
    target = _surface_tessellation_metrics(vsp,wing)['w_edge_median']
    require(np.isfinite(target) and target>0,'Invalid reference mesh size')
    mode, parms = _u_tessellation_parms(vsp,tail)
    require(mode=='SectTess_U' and len(parms)==3,'Unexpected VT U tessellation')
    intervals = _u_intervals(vsp,tail,3)
    lengths = _u_interval_surface_lengths(vsp,tail,intervals)
    sections=[v for (kind,_,_,_),v in zip(intervals,lengths) if kind=='section']
    wpid=vsp.GetParm(tail,'Tess_W','Shape')
    before={'u': [int(vsp.GetParmVal(p)) for p in parms], 'w':int(vsp.GetParmVal(wpid)),
            'metrics':_surface_tessellation_metrics(vsp,tail)}
    # Keep at least six points in short sections and 33 around the profile;
    # retain the existing cap resolution and clustering.
    requested_w=round(_representative_w_surface_length(vsp,tail)/target)+1
    w=valid_w_count(requested_w)
    assignments=[(wpid,w)]+[(p,max(6,round(l/target)+1)) for p,l in zip(parms,sections)]
    set_checked(vsp,assignments,tail)
    vsp.Update()
    after={'u':[int(vsp.GetParmVal(p)) for p in parms], 'w':int(vsp.GetParmVal(wpid)),
           'metrics':_surface_tessellation_metrics(vsp,tail),
           'interval_edge_medians_m':_u_interval_edge_medians(vsp,tail,intervals)}
    require(all(np.isfinite(after['interval_edge_medians_m'])) and min(after['interval_edge_medians_m'])>0, 'Invalid VT tessellation metrics')
    return {'target_m':target,'before':before,'after':after,'intervals':intervals,
            'requested_w_raw':requested_w,'requested_w_legal':w,
            'policy':'length-based initialization; short sections min 6, W min 33 and 4k+1; caps and clustering retained; not mesh convergence'}


def root_contact(vsp, body, tail, out):
    # Sample the full artificial cap including its boundary, not only the airfoil outline.
    u,w=np.linspace(0,.2,41),np.linspace(0,1,201)
    xyz=measure(vsp,tail,u,w)
    pts=[vsp.vec3d(*map(float,p)) for p in xyz.reshape(-1,3)]
    inside=[]; dist=[]
    for i in range(0,len(pts),256):
        part=pts[i:i+256]
        inside.extend(vsp.VecInsideSurf(body,0,part))
        _,_,d=vsp.ProjVecPnt01(body,0,part)
        dist.extend(d)
    inside=np.asarray(inside,dtype=bool).reshape(xyz.shape[:2])
    dist=np.asarray(dist,dtype=float).reshape(inside.shape)
    require(np.isfinite(dist).all() and (dist>=0).all(),'Invalid fuselage projection distance')
    outside=(~inside)&(dist>ROOT_BOUNDARY_TOL_M)
    np.savez_compressed(out/'root_contact.npz',u=u,w=w,xyz=xyz,inside=inside,distance_m=dist)
    return {'points':int(inside.size),'inside':int(inside.sum()),
            'boundary_or_near':int((~inside & ~outside).sum()),'outside':int(outside.sum()),
            'max_outside_distance_m':float(dist[outside].max()) if outside.any() else 0.,
            'boundary_tolerance_m':ROOT_BOUNDARY_TOL_M,'passed':not bool(outside.any()),
            'scope':'native sampled cap-to-fuselage inside/projection test, not certified containment'}


def compgeom_valid(s, expected_merged):
    # A known legacy merge is allowed only for the same component name and count.
    return (s['Num_Meshes']>0 and s['Total_Wet_Area']>0 and s['Total_Wet_Vol']>0
            and s['Num_Open_Meshes_Removed']==0 and not s['Meshes_Removed_Names']
            and s['Num_Open_Meshes_Merged']==len(expected_merged)
            and sorted(s['Meshes_Merged_Names'])==sorted(expected_merged))


def expected_compgeom_merges():
    # Use the archived measurements of the exact released, retessellated base.
    path=CRM/'validation/compgeom/after/summary.json'
    manifest=read(CRM/'validation/manifest.json')
    require(digest(path)==manifest['files']['compgeom/after/summary.json'], 'Base CompGeom evidence hash mismatch')
    saved=read(path)
    require(saved['model_sha256']==BASE_HASH, 'Base CompGeom model hash mismatch')
    by_component={}
    aircraft=read(CRM/'data/aircraft.json')
    for key in KEYS:
        row=saved['cases'][key]
        merged=row['Meshes_Merged_Names']
        require(compgeom_valid(row,merged) and all(n==aircraft['names'][key] for n in merged),
                f'Invalid base CompGeom evidence: {key}')
        by_component[key]=merged
    by_component[VT]=[]
    cases={'base':KEYS, **CASES}
    expected={case:sorted(n for key in members for n in by_component[key]) for case,members in cases.items()}
    require(compgeom_valid(saved['cases']['all'],expected['base']), 'Inconsistent base CompGeom evidence')
    return expected


def pair_overlap(a,b,union):
    overlap=a+b-union
    tol=max(PAIR_VOLUME_ABS_M3,PAIR_VOLUME_REL*min(a,b))
    return {'overlap_estimate_m3':overlap,'numerical_screen_m3':tol}


def run(out):
    out=Path(out).resolve()
    require(not out.is_relative_to(ROOT.resolve()),'Output must be outside repository')
    out.mkdir(parents=True,exist_ok=False)
    report={'status':'RUNNING','release_status':'NOT_RELEASED','formal_geometry_acceptance':'FAILED',
            'aerodynamic_validation':'NOT_RUN','topology':'NOT_VERIFIED','stages':{}}
    path=out/'integration.json'
    def stage(name,fn):
        report['stages'][name]={'status':'RUNNING'}; write(path,report)
        print(f'[START] {name}',flush=True); t=time.monotonic()
        try:
            value=fn()
        except Exception as exc:
            report['stages'][name]={'status':'ERROR','elapsed_s':time.monotonic()-t,'error':str(exc)}
            write(path,report)
            print(f'[ERROR] {name}: {exc}',flush=True)
            raise
        elapsed=time.monotonic()-t
        report['stages'][name]={'status':'COMPLETED','elapsed_s':elapsed}; write(path,report)
        print(f'[END] {name}: {elapsed:.3f}s',flush=True)
        return value
    cwd=Path.cwd()
    try:
        a,n=stage('prior_evidence',evidence)
        d,p,u,w,ref=stage('fixed_inputs',load_inputs)
        expected_merges=stage('compgeom_baseline_evidence',expected_compgeom_merges)
        report['expected_compgeom_merges']=expected_merges
        report['input_sha256']={'base':BASE_HASH,'design':digest(DATA/'design_candidate.json'),
                                'reference':digest(DATA/'native_reference.npz'),'acceptance':digest(EVIDENCE/'acceptance.json')}
        os.chdir(out)
        vsp=stage('native_api',native_api)
        report['native_version']=str(vsp.GetVSPVersion())
        aircraft=read(CRM/'data/aircraft.json')
        grid_path=CRM/'validation/geometry/reference_grid.npz'
        require(digest(grid_path)==read(CRM/'validation/manifest.json')['files']['geometry/reference_grid.npz'],'Base grid hash mismatch')
        with np.load(grid_path,allow_pickle=False) as grid:
            ids=stage('load_base',lambda:load_saved(vsp,BASE,aircraft,CRM/'data'))
            old_names=names(vsp); old_ref=references(vsp)
            old_state,old_xyz=stage('base_snapshot',lambda:snapshot(vsp,ids,grid))
            old_tess=tessellation(vsp,ids); old_parms=parm_values(vsp,ids)
            def add():
                gid=build_wing(vsp,wing_data(d,p),'Vertical Tail',pylon=True)
                set_checked(vsp,geom_settings(vsp,gid,d),gid)
                set_checked(vsp,blend_settings(vsp,gid,d),gid); vsp.Update()
                return gid
            ids[VT]=stage('add_tail',add)
            stage('sets',lambda:add_sets(vsp,ids,old_names,old_state))
            report['tessellation_adjustment']=stage('tail_tessellation',lambda:adjust_tess(vsp,ids['wing'],ids[VT]))
            def check(label,ids):
                require(set(vsp.FindGeoms())==set(ids.values()) and len(ids)==7,'Unexpected Geom membership')
                orig={k:ids[k] for k in KEYS}
                state,xyz=snapshot(vsp,orig,grid)
                report[label]={'sets':check_sets(vsp,ids,old_names,old_state)}
                for key in KEYS:
                    for i in SETS: state[key]['set_flags'][i]=old_state[key]['set_flags'][i]
                report[label]['base_coordinates']=compare_snapshots(old_state,state,old_xyz,xyz)
                require(tessellation(vsp,orig)==old_tess,'Existing tessellation changed')
                report[label]['base_parameter_counts']=compare_parms(old_parms,parm_values(vsp,orig))
                require(references(vsp)==old_ref,'Reference or solver set setting changed')
                report[label]['references']=old_ref
                rows=validate_parameters(vsp,ids[VT],d,p)
                require(all(r['passed'] for r in rows),'Tail active parameter mismatch')
                q=measure(vsp,ids[VT],u,w)
                report[label].update(tail_parameters=rows,tail_coordinates=metrics(q,ref,u,w),tessellation=tessellation(vsp,ids))
                require(report[label]['tail_coordinates']['passed'],'Tail fixed-UV mismatch')
                return q
            before=stage('check_before',lambda:check('before_save',ids))
            model=out/MODEL_NAME
            stage('save',lambda:vsp.WriteVSPFile(str(model),vsp.SET_ALL))
            require(model.is_file() and model.stat().st_size>0,'Candidate not saved')
            report['candidate_sha256']=digest(model)
            def reload():
                vsp.ClearVSPModel(); vsp.ReadVSPFile(str(model)); vsp.Update()
                return {**{k:find_one_geom(vsp,aircraft['names'][k]) for k in KEYS},VT:find_one_geom(vsp,'Vertical Tail')}
            ids=stage('reload',reload)
            after=stage('check_after',lambda:check('after_reload',ids))
            report['serialization']=metrics(after,before,u,w)
            require(report['serialization']['passed'],'Tail serialization mismatch')
            require(report['before_save']['tessellation']==report['after_reload']['tessellation'],'Tessellation serialization mismatch')
            np.savez_compressed(out/'tail_samples.npz',u=u,w=w,before=before,after=after)
        report['root_contact']=stage('root_contact',lambda:root_contact(vsp,ids['fuselage'],ids[VT],out))
        report['compgeom']={}
        def cg(case,ids,members):
            table,s=vsp_comp_geom(vsp,geom_ids=[ids[k] for k in members],verbose=2)
            table.to_csv(out/f'compgeom_{case}.csv',index=False)
            return {**s,'expected_merged_names':expected_merges[case],
                    'passed':compgeom_valid(s,expected_merges[case])}
        # Reload original model separately to compare the six-component union.
        base_ids=stage('reload_base_compgeom',lambda:load_saved(vsp,BASE,aircraft,CRM/'data'))
        report['compgeom']['base']=stage('compgeom_base',lambda:cg('base',base_ids,KEYS))
        ids=stage('reload_integrated_compgeom',reload)
        for case,members in CASES.items():
            report['compgeom'][case]=stage('compgeom_'+case,lambda:cg(case,ids,members))
            write(path,report)
        cgrows=report['compgeom']; vol=lambda k:cgrows[k]['Total_Wet_Vol']
        f=pair_overlap(vol('fuselage'),vol(VT),vol('fuselage_vt'))
        h=pair_overlap(vol('horizontal_tail'),vol(VT),vol('horizontal_tail_vt'))
        f['passed']=f['overlap_estimate_m3']>f['numerical_screen_m3']
        h['passed']=abs(h['overlap_estimate_m3'])<=h['numerical_screen_m3']
        baseline={k: {'base':cgrows['base'][k],'integrated':cgrows['wbnph'][k],
                      'passed':bool(np.isclose(cgrows['base'][k],cgrows['wbnph'][k],rtol=1e-8,atol=1e-8))}
                  for k in ('Total_Theo_Area','Total_Wet_Area','Total_Theo_Vol','Total_Wet_Vol')}
        report.update(fuselage_overlap=f,horizontal_tail_overlap=h,base_compgeom_comparison=baseline,
                      base_unchanged=digest(BASE)==BASE_HASH,candidate_unchanged=digest(model)==report['candidate_sha256'])
        gates={'root_cap_sampled_containment':report['root_contact']['passed'],
               'fuselage_overlap':f['passed'],'horizontal_tail_no_overlap':h['passed'],
               'compgeom_diagnostics':all(s['passed'] for s in cgrows.values()),
               'base_compgeom':all(s['passed'] for s in baseline.values()),
               'base_unchanged':report['base_unchanged'],'candidate_unchanged':report['candidate_unchanged']}
        report['gates']=gates
        report['status']='PASSED' if all(gates.values()) else 'FAILED'
    except Exception as exc:
        report.update(status='ERROR',error=str(exc),traceback=traceback.format_exc()); traceback.print_exc()
    finally:
        os.chdir(cwd); write(path,report)
    print('Integration:',report['status'],flush=True)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--output',type=Path,required=True)
    a=p.parse_args(); r=run(a.output)
    return {'PASSED':0,'FAILED':1,'ERROR':2}[r['status']]


if __name__=='__main__':
    sys.exit(main())

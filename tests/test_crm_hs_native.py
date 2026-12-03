"""Explicit native trials. Not included in the default offline pytest run.

Use tools/run_native_pytest.py to isolate these cases and retain failures/logs.
A successful native build is not formal CRM geometric acceptance.
"""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'examples/models/CRM-HS/data'
BUILD=ROOT/'tools/crm_hs/build_model.py'


@pytest.mark.native_openvsp
@pytest.mark.slow
@pytest.mark.parametrize('component',['wing','horizontal_tail','fuselage','nacelle','pylon','fairing','all'])
def test_crm_saved_candidate(native_openvsp,native_workspace,component):
    output=native_workspace/'candidate'
    cmd=[sys.executable,str(BUILD),'--data',str(DATA),'--grid','33']
    extra=[]
    if component=='all':
        parts=native_workspace/'parts'
        for key in ('wing','horizontal_tail','fuselage','nacelle','pylon','fairing'):
            subprocess.run([*cmd,'--component',key,'--output',str(parts/key)],check=True,timeout=900)
        extra=['--parts',str(parts)]
    subprocess.run([*cmd,'--component',component,'--output',str(output),*extra],check=True,timeout=900)
    report=json.loads((output/'candidate.json').read_text())
    assert report['reloaded'] and report['status']=='NOT_VERIFIED'
    assert len(report['components'])==(6 if component=='all' else 1)
    vsp=native_openvsp;vsp.ClearVSPModel();vsp.ReadVSPFile(str(output/report['model']));vsp.Update()
    assert len(vsp.FindGeoms())==len(report['components'])
    assert set(vsp.GetGeomName(g) for g in vsp.FindGeoms())==({'Main Wing','Horizontal Tail','Fuselage','Nacelle','Pylon','Wing-Body Fairing'} if component=='all' else {json.loads((DATA/'aircraft.json').read_text())['names'][component]})
    with np.load(output/'candidate_samples.npz') as data:
        for key in report['components']:
            assert np.isfinite(data[key+'_forward_m']).all()
    if component=='all':
        body_set=vsp.GetSetIndex('BODY') if hasattr(vsp,'GetSetIndex') else None
        if body_set is not None:
            assert {vsp.GetGeomName(g) for g in vsp.GetGeomSetAtIndex(body_set)}=={'Fuselage','Wing-Body Fairing'}
        from openvsppy.geometry.AnalysisCompGeom import vsp_comp_geom
        rows,summary=vsp_comp_geom(vsp,verbose=0)
        rows.to_csv(native_workspace/'comp_geom.csv',index=False)
        (native_workspace/'comp_geom.json').write_text(json.dumps(summary,default=str,indent=2))
        assert len(rows)>0 and float(summary['Total_Wet_Area'])>0


@pytest.mark.native_openvsp
@pytest.mark.parametrize('continuity',[1,2])
def test_sparse_skinning_native_controls(native_openvsp,continuity):
    # Small native calibration: no CAD, no aircraft-scale fit. Verify the API
    # actually accepts explicit equal side constraints and the tangent direction.
    vsp=native_openvsp;vsp.ClearVSPModel();gid=vsp.AddGeom('FUSELAGE','');surf=vsp.GetXSecSurf(gid,0)
    xid=vsp.GetXSec(surf,2);vsp.ResetXSecSkinParms(xid);vsp.SetXSecContinuity(xid,continuity)
    vsp.SetXSecTanAngles(xid,vsp.XSEC_BOTH_SIDES,5.,10.,-3.,10.)
    vsp.SetXSecTanSlews(xid,vsp.XSEC_BOTH_SIDES,0.,0.,0.,0.)
    vsp.SetXSecTanStrengths(xid,vsp.XSEC_BOTH_SIDES,1.,1.,1.,1.)
    if continuity==2:vsp.SetXSecCurvatures(xid,vsp.XSEC_BOTH_SIDES,0.,0.,0.,0.)
    for name,val in [('AllSym',0),('TBSym',0),('RLSym',1)]:vsp.SetParmVal(vsp.GetXSecParm(xid,name),val)
    vsp.UpdateGeom(gid)
    for name,val in [('TopLAngle',5),('BottomRAngle',-3),('RightLAngle',10),('LeftRAngle',10),('TopLStrength',1)]:
        assert vsp.GetParmVal(vsp.GetXSecParm(xid,name))==pytest.approx(val)
    p=vsp.CompTanU01(gid,0,.5,0.)
    assert np.isfinite([p.x(),p.y(),p.z()]).all()
    # Right-side meridian: positive Angle should produce outward Y derivative.
    assert p.y()>0


@pytest.mark.native_openvsp
@pytest.mark.slow
@pytest.mark.parametrize('component,count',[('wing',28),('fuselage',16),('fairing',15),('nacelle',14),('pylon',21)])
def test_crm_manual_intent_candidate(native_openvsp,native_workspace,component,count):
    # Native validation intentionally runs on Windows, not an offline mock.
    data=native_workspace/'effective';output=native_workspace/'candidate'
    subprocess.run([sys.executable,str(BUILD.with_name('apply_design_intent.py')),'--data',str(DATA),'--intent',str(DATA.parent/'design_intent'),'--output',str(data)],check=True,timeout=60)
    subprocess.run([sys.executable,str(BUILD),'--data',str(data),'--component',component,'--output',str(output),'--grid','65'],check=True,timeout=1800)
    report=json.loads((output/'candidate.json').read_text())
    assert report['design_stage']=='manual_design_intent' and report['reloaded']
    assert report['components'][component]['xsec_count']==count
    if component=='nacelle':
        seam=json.loads((output/'nacelle_seam.json').read_text())
        assert len(seam['samples'])==4
        for row in seam['samples']:
            assert np.isfinite(row['tangent_max_deg']) and np.isfinite(row['plane_max_deg'])

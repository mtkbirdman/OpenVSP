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
def test_crm_rebuild_matches_published_sample(native_openvsp,native_workspace):
    out=native_workspace/'rebuild'
    subprocess.run([sys.executable,str(BUILD.with_name('run_pipeline.py')),'build','--data',str(DATA),'--output',str(out)],check=True,timeout=1800)
    report=json.loads((out/'verification/verification.json').read_text())
    assert report['status']=='PASS'
    assert sum(r['count'] for r in report['independent_reference'].values())==69561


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



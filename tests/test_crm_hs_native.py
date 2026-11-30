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
@pytest.mark.parametrize('component',['wing','all'])
def test_crm_saved_candidate(native_openvsp,native_workspace,component):
    output=native_workspace/'candidate'
    subprocess.run([sys.executable,str(BUILD),'--data',str(DATA),'--component',component,'--output',str(output),'--grid','33'],check=True,timeout=1800)
    report=json.loads((output/'candidate.json').read_text())
    assert report['reloaded'] and report['status']=='NOT_VERIFIED'
    assert len(report['components'])==(5 if component=='all' else 1)
    vsp=native_openvsp;vsp.ClearVSPModel();vsp.ReadVSPFile(str(output/report['model']));vsp.Update()
    assert len(vsp.FindGeoms())==len(report['components'])
    assert set(vsp.GetGeomName(g) for g in vsp.FindGeoms())==({'Main Wing','Horizontal Tail','Fuselage','Nacelle','Pylon'} if component=='all' else {'Main Wing'})
    with np.load(output/'candidate_samples.npz') as data:
        for key in report['components']:
            assert np.isfinite(data[key+'_forward_m']).all()
    if component=='all':
        from openvsppy.geometry.AnalysisCompGeom import vsp_comp_geom
        rows,summary=vsp_comp_geom(vsp,verbose=0)
        rows.to_csv(native_workspace/'comp_geom.csv',index=False)
        (native_workspace/'comp_geom.json').write_text(json.dumps(summary,default=str,indent=2))
        assert len(rows)>0 and float(summary['Total_Wet_Area'])>0

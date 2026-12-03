"""Offline tests for equalization acceptance guard (no native OpenVSP)."""
from copy import deepcopy
from pathlib import Path
import sys
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools/crm_hs'))
from finalize_model import COUNTS, KEYS, compare_snapshots, COORD_TOL_M


def fixtures():
    before={k:{'name':k,'type':'wing','xsec_count':COUNTS[k],'surface_count':1,'set_flags':[True,False],'tess_w':161} for k in KEYS}
    after=deepcopy(before);after['wing']['tess_w']=33
    xyz={k+':0':np.zeros((3,3)) for k in KEYS}
    return before,after,xyz


def test_equal_tess_fixed_uv_accepts_tessellation_only():
    before,after,xyz=fixtures()
    result=compare_snapshots(before,after,xyz,deepcopy(xyz))
    assert result['wing']['after']['tess_w']==33
    assert all(v['surfaces'][k+':0']['max_m']==0 for k,v in result.items())


@pytest.mark.parametrize('mutation,match', [('tess','Tess_W=33'),('sets','topology or set'),('xyz','coordinates changed'),('nan','nonfinite'),('surface','Surface keys')])
def test_equal_tess_rejects_changed_model(mutation,match):
    before,after,xyz=fixtures();new=deepcopy(xyz)
    if mutation=='tess':after['wing']['tess_w']=35
    elif mutation=='sets':after['wing']['set_flags']=[False,True]
    elif mutation=='xyz':new['pylon:0'][0,0]=COORD_TOL_M*2
    elif mutation=='nan':new['pylon:0'][0,0]=np.nan
    else:new.pop('pylon:0')
    with pytest.raises(RuntimeError,match=match):compare_snapshots(before,after,xyz,new)

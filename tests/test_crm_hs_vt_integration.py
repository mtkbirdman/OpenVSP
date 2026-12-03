"""Offline checks of the integration policy; these do not execute native OpenVSP."""
from pathlib import Path
import sys
from types import SimpleNamespace
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools/crm_hs/vertical_tail'))
import integrate_model as i
import publish_model as pub


def test_evidence_and_fixed_inputs():
    a,n=i.evidence()
    assert a['formal_geometry_acceptance']=='FAILED' and n['status']=='PASSED'
    assert i.digest(i.BASE)==i.BASE_HASH
    assert len(a['criteria'])==37


def test_set_addition_preserves_existing_membership():
    ids={k:k for k in (*i.KEYS,i.VT)}
    ns=['All','Shown','Not_Shown']+[f'Set_{x}' for x in range(17)]
    ns[3]='WB'; ns[6]='WBNPH'
    original=ns.copy()
    flags={(k,j): (j==6 and k!=i.VT) or (j==3 and k=='wing') for k in ids for j in range(len(ns))}
    old={k:{'set_flags':[flags[k,j] for j in range(len(ns))]} for k in i.KEYS}
    v=SimpleNamespace(SET_FIRST_USER=3,GetNumSets=lambda:len(ns),GetSetName=lambda j:ns[j],
                      SetSetName=lambda j,n:ns.__setitem__(j,n),SetSetFlag=lambda k,j,b:flags.__setitem__((k,j),b),
                      GetSetFlag=lambda k,j:flags[k,j],Update=lambda:None)
    i.add_sets(v,ids,original,old)
    result=i.check_sets(v,ids,original,old)
    assert result['WBNPH']==list(i.KEYS)
    assert result['WBNPHV']==list(ids)
    assert result['VERTICAL_TAIL']==[i.VT]
    flags['wing',6]=False
    with pytest.raises(RuntimeError,match='membership'):i.check_sets(v,ids,original,old)


def test_parameter_comparison_detects_changes():
    a={'wing':{'0:Shape:Tess_W':[33.]}}
    assert i.compare_parms(a,a)=={'wing':1}
    with pytest.raises(RuntimeError,match='parameter changed'):i.compare_parms(a,{'wing':{'0:Shape:Tess_W':[35.]}})


def test_compgeom_and_overlap_screens():
    s={'Num_Meshes':1,'Total_Wet_Area':2.,'Total_Wet_Vol':1.,'Num_Open_Meshes_Removed':0,'Num_Open_Meshes_Merged':0}
    assert i.compgeom_valid(s)
    assert not i.compgeom_valid({**s,'Num_Open_Meshes_Merged':1})
    assert i.pair_overlap(100.,10.,109.)=={'overlap_estimate_m3':1.,'numerical_screen_m3':.001}


def test_root_contact_detects_exposure(tmp_path,monkeypatch):
    monkeypatch.setattr(i,'measure',lambda v,g,u,w:np.zeros((len(u),len(w),3)))
    v=SimpleNamespace(vec3d=lambda *p:p,VecInsideSurf=lambda b,s,p:[False]*len(p),
                      ProjVecPnt01=lambda b,s,p:([],[],[.002]*len(p)))
    r=i.root_contact(v,'body','tail',tmp_path)
    assert r['points']==8241 and r['outside']==8241 and not r['passed']
    v.ProjVecPnt01=lambda b,s,p:([],[],[1e-8]*len(p))
    assert i.root_contact(v,'body','tail',tmp_path)['passed']


def test_publication_rejects_failed_or_incomplete_report(tmp_path):
    for record in ({'status':'FAILED'},{'status':'PASSED','release_status':'NOT_RELEASED','gates':{}}):
        i.write(tmp_path/'integration.json',record)
        with pytest.raises(RuntimeError):pub.publication_record(tmp_path)

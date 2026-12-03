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
    s={'Num_Meshes':1,'Total_Wet_Area':2.,'Total_Wet_Vol':1.,'Num_Open_Meshes_Removed':0,
       'Num_Open_Meshes_Merged':0,'Meshes_Removed_Names':[],'Meshes_Merged_Names':[]}
    assert i.compgeom_valid(s,[])
    merged={**s,'Num_Open_Meshes_Merged':1,'Meshes_Merged_Names':['Horizontal Tail']}
    assert i.compgeom_valid(merged,['Horizontal Tail'])
    assert not i.compgeom_valid(merged,[])
    assert not i.compgeom_valid(s,['Horizontal Tail'])
    assert not i.compgeom_valid({**merged,'Meshes_Merged_Names':['Vertical Tail']},['Horizontal Tail'])
    assert not i.compgeom_valid({**merged,'Num_Open_Meshes_Merged':2},['Horizontal Tail'])
    assert not i.compgeom_valid({**merged,'Num_Open_Meshes_Removed':1},['Horizontal Tail'])
    assert not i.compgeom_valid({**merged,'Meshes_Removed_Names':['Vertical Tail']},['Horizontal Tail'])
    both={**s,'Num_Open_Meshes_Merged':2,'Meshes_Merged_Names':['Main Wing','Horizontal Tail']}
    assert i.compgeom_valid(both,['Horizontal Tail','Main Wing'])
    assert not i.compgeom_valid({**both,'Meshes_Merged_Names':['Main Wing','Main Wing']},['Horizontal Tail','Main Wing'])
    assert i.pair_overlap(100.,10.,109.)=={'overlap_estimate_m3':1.,'numerical_screen_m3':.001}


def test_expected_merges_from_released_compgeom():
    expected=i.expected_compgeom_merges()
    assert expected=={'base':['Horizontal Tail','Main Wing'], 'vertical_tail':[], 'fuselage':[],
                      'horizontal_tail':['Horizontal Tail'], 'fuselage_vt':[],
                      'horizontal_tail_vt':['Horizontal Tail'], 'wbnph':['Horizontal Tail','Main Wing'],
                      'wbtv':['Horizontal Tail','Main Wing'], 'wbnphv':['Horizontal Tail','Main Wing']}


def test_native_w_count_constraint():
    assert [i.valid_w_count(n) for n in (1,33,34,35,36,37,49,50,51,52,53,1000,1001)]==[33,33,37,37,37,37,49,53,53,53,53,1001,1001]
    for n in range(1,1002):
        w=i.valid_w_count(n)
        assert 33<=w<=1001 and w%4==1 and w>=n and w-max(n,33)<4
    with pytest.raises(RuntimeError,match='native limit'):i.valid_w_count(1002)


def test_adjust_tess_requests_53_not_51(monkeypatch):
    values={'w':81,'u1':6,'u2':6,'u3':6}
    v=SimpleNamespace(GetParm=lambda *a:'w',GetParmVal=values.__getitem__,Update=lambda:None)
    monkeypatch.setattr(i,'_surface_tessellation_metrics',lambda *a:{'w_edge_median':.331})
    monkeypatch.setattr(i,'_representative_w_surface_length',lambda *a:50*.331)
    monkeypatch.setattr(i,'_u_tessellation_parms',lambda *a:('SectTess_U',['u1','u2','u3']))
    intervals=[('section',0,.2,0),('section',.2,.4,1),('section',.4,.6,2)]
    monkeypatch.setattr(i,'_u_intervals',lambda *a:intervals)
    monkeypatch.setattr(i,'_u_interval_surface_lengths',lambda *a:[1.,.4,9.])
    monkeypatch.setattr(i,'_u_interval_edge_medians',lambda *a:[.2,.08,.33])
    def set_checked(vsp,assignments,gid):
        assert gid=='tail'
        for p,n in assignments:
            if p=='w':assert n%4==1
            values[p]=n
    monkeypatch.setattr(i,'set_checked',set_checked)
    r=i.adjust_tess(v,'wing','tail')
    assert r['requested_w_raw']==51 and r['requested_w_legal']==r['after']['w']==53


def test_stage_exception_is_recorded(tmp_path,monkeypatch):
    def fail():raise RuntimeError('test stage error')
    monkeypatch.setattr(i,'evidence',fail)
    r=i.run(tmp_path/'output')
    assert r['status']=='ERROR'
    stage=r['stages']['prior_evidence']
    assert stage['status']=='ERROR' and stage['elapsed_s']>=0 and stage['error']=='test stage error'
    assert i.read(tmp_path/'output/integration.json')['stages']['prior_evidence']==stage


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

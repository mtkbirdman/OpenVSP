"""Offline tests for the new CRM allocation, exposure and restart logic."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools/crm_hs'))
from build_model import largest_interval, allocate_sections
from run_pipeline import reusable, sha256, input_fingerprint, COMPONENTS
from validate_geometry import mesh_shell, classify_exposure


class AllocationAPI:
    """Model the documented InsertXSec placement, not the native skinning."""
    XS_ELLIPSE=1
    REL=1
    def __init__(self, kind):
        self.kind=kind
        self.positions=[0,.25,.5,.75,1.] if kind=='fuselage' else [0,1,3,4,4.5]
    def GetXSecSurf(self,gid,index): return 'surf'
    def GetNumXSec(self,surf): return len(self.positions)
    def GetXSec(self,surf,i): return i
    def GetXSecParm(self,xid,name): return xid,name
    def GetParmVal(self,parm):
        i,name=parm
        if name=='XSAbsRelFlag': return self.REL
        if name=='XDelta': return self.positions[i]-self.positions[i-1]
        return self.positions[i]
    def InsertXSec(self,gid,i,shape):
        if self.kind=='fuselage':
            self.positions.insert(i+1,(self.positions[i]+self.positions[i+1])/2)
        else:
            d=self.positions[i]-self.positions[i-1]
            self.positions[i+1:]=[self.positions[i]+d]+[x+d for x in self.positions[i+1:]]


@pytest.mark.parametrize('kind,count',[('fuselage',95),('stack',106)])
def test_allocate_actual_algorithm(kind,count):
    api=AllocationAPI(kind)
    allocate_sections(api,'g',[1]*count,kind)
    assert len(api.positions)==count
    assert min(np.diff(api.positions))>1e-3
    if kind=='fuselage': assert api.positions[0]==0 and api.positions[-1]==1


def test_reject_duplicate_stations():
    with pytest.raises(RuntimeError,match='duplicate'): largest_interval([0,1,1])


def test_closed_shell_and_open_shell():
    theta=np.linspace(0,np.pi,25); phi=np.linspace(0,2*np.pi,49)
    t,p=np.meshgrid(theta,phi,indexing='ij')
    grid=np.stack([np.cos(t),np.sin(t)*np.cos(p),np.sin(t)*np.sin(p)],axis=-1)
    sphere=mesh_shell(grid); assert sphere['closed']
    pts=np.array([[.11,.02,.04],[2,0,0],[1,0,0]])
    labels,_=classify_exposure(pts,[('sphere',sphere)])
    assert labels.tolist()==['internal','exposed','junction']
    opened=mesh_shell(grid[1:-1]);assert not opened['closed']
    labels,_=classify_exposure(pts,[('open',opened)])
    assert labels[0]=='unknown'


def test_closed_tube_does_not_hide_air_passage():
    t,p=np.meshgrid(np.linspace(0,2*np.pi,33),np.linspace(0,2*np.pi,65),indexing='ij')
    # Torus with hole along x, tube major radius 2, minor radius .5.
    grid=np.stack([.5*np.sin(t),(2+.5*np.cos(t))*np.cos(p),(2+.5*np.cos(t))*np.sin(p)],axis=-1)
    shell=mesh_shell(grid); assert shell['closed']
    labels,_=classify_exposure(np.array([[0,0,0],[.05,2.07,.03],[0,3,0]]),[('duct',shell)])
    assert labels.tolist()==['exposed','internal','exposed']


def test_reuse_requires_model_samples_and_fingerprint(tmp_path):
    model=tmp_path/'CRM-HS-candidate.vsp3';model.write_bytes(b'model')
    samples=tmp_path/'candidate_samples.npz';samples.write_bytes(b'samples')
    report=dict(component='wing',grid=65,reloaded=True,native_version='3.50.5',components={'wing':{}},input_fingerprint='abc',model=model.name,model_sha256=sha256(model),samples_sha256=sha256(samples))
    (tmp_path/'candidate.json').write_text(json.dumps(report))
    assert reusable(tmp_path,'wing','abc',65)
    assert not reusable(tmp_path,'wing','xyz',65)
    assert not reusable(tmp_path,'wing','abc',33)
    samples.write_bytes(b'changed');assert not reusable(tmp_path,'wing','abc',65)


def test_fingerprint_covers_component_data(tmp_path):
    for name in ['manifest.json','aircraft.json','reference_samples.npz',*[k+'.json' for k in COMPONENTS]]:
        (tmp_path/name).write_bytes(b'a')
    before=input_fingerprint(tmp_path)
    (tmp_path/'wing.json').write_bytes(b'b')
    assert before!=input_fingerprint(tmp_path)


def test_pipeline_continues_after_failure_and_reuses_valid_parts(tmp_path,monkeypatch):
    import run_pipeline
    sys.path.insert(0,str(ROOT/'tools'))
    import run_native_pytest
    data=tmp_path/'data';data.mkdir()
    for name in ['manifest.json','aircraft.json','reference_samples.npz',*[k+'.json' for k in COMPONENTS]]:
        (data/name).write_bytes(b'a')
    step=tmp_path/'source.stp';step.write_bytes(b'cad')
    out=tmp_path/'run'
    fingerprint=input_fingerprint(data)
    calls=[]
    fail_fuselage=True
    def execute(command,log_path,timeout,heartbeat,env,cwd):
        log_path.write_text('mock child process')
        target=Path(command[command.index('--output')+1])
        calls.append(target.name)
        if '--component' in command:
            key=command[command.index('--component')+1]
            target.mkdir(parents=True)
            if key=='fuselage' and fail_fuselage:
                return 'TIMEOUT',.2,-1
            model=target/'CRM-HS-candidate.vsp3';model.write_bytes(key.encode())
            samples=target/'candidate_samples.npz';samples.write_bytes(b'samples')
            report=dict(component=key,grid=65,reloaded=True,native_version='3.50.5',components={k:{} for k in (COMPONENTS if key=='all' else [key])},input_fingerprint=fingerprint,model=model.name,model_sha256=sha256(model),samples_sha256=sha256(samples))
            (target/'candidate.json').write_text(json.dumps(report))
        else:
            target.mkdir(parents=True)
            keys=COMPONENTS if target.name=='all' else [target.name]
            (target/'summary.json').write_text(json.dumps({'components':{k:{'diagnostic_threshold_status':'FAIL','external_diagnostic_threshold_status':'NOT_VERIFIED'} for k in keys}}))
        return 'PASSED',.1,0
    monkeypatch.setattr(run_native_pytest,'execute_command',execute)
    args=['--data',str(data),'--step',str(step),'--output',str(out),'--cad-python',sys.executable]
    assert run_pipeline.main(args)==1
    status=json.loads((out/'run_status.json').read_text())
    assert status['pipeline_status']=='FAILED'
    assert status['stages']['build_fuselage']['status']=='TIMEOUT'
    assert status['stages']['build_pylon']['status']=='PASSED'
    assert status['stages']['build_all']['status']=='NOT_RUN'
    fail_fuselage=False
    assert run_pipeline.main([*args,'--resume'])==0
    status=json.loads((out/'run_status.json').read_text())
    assert status['pipeline_status']=='COMPLETED'
    assert status['formal_acceptance']=='NOT_VERIFIED'
    assert status['stages']['build_wing']['status']=='REUSED'
    assert status['stages']['build_fuselage']['status']=='PASSED'
    assert status['stages']['validate_all']['geometry_diagnostics']['wing']=='FAIL'
    assert (out/'components/fuselage.previous1').is_dir()
    assert (out/'run_status.json.previous1').is_file()


def test_existing_runner_timeout(tmp_path):
    sys.path.insert(0,str(ROOT/'tools'))
    from run_native_pytest import execute_command
    status,_,code=execute_command([sys.executable,'-u','-c','import time; print("started",flush=True); time.sleep(30)'],tmp_path/'child.log',timeout=3.,heartbeat=.5)
    assert status=='TIMEOUT' and code is not None
    assert 'started' in (tmp_path/'child.log').read_text()


def test_weld_across_rounding_boundary():
    from validate_geometry import weld_vertices
    p=np.array([[.5e-7-1e-15,0,0],[.5e-7+1e-15,0,0],[2e-7,0,0]])
    _,inv=weld_vertices(p)
    assert inv.tolist()==[0,0,1]
    # A diagonal in the same quantization bin can exceed the tolerance.
    _,inv=weld_vertices(np.array([[-.49e-7]*3,[.49e-7]*3]))
    assert inv.tolist()==[0,1]


def test_triangle_distance_not_bounding_box():
    from validate_geometry import triangle_distance_squared
    tri=np.array([[[0.,0,0],[1,0,0],[0,1,0]]])
    assert triangle_distance_squared(np.array([.9,.9,0]),tri)[0]==pytest.approx(.32)
    assert triangle_distance_squared(np.array([.2,.2,.1]),tri)[0]==pytest.approx(.01)
    assert triangle_distance_squared(np.array([2.,0,0]),tri)[0]==pytest.approx(1)
    # A closed sampled sphere, with a seam across a rounding boundary.
    t,p=np.meshgrid(np.linspace(0,np.pi,25),np.linspace(0,2*np.pi,49),indexing='ij')
    grid=np.stack([np.cos(t),np.sin(t)*np.cos(p),np.sin(t)*np.sin(p)],axis=-1)
    grid[...,2]+=0.5e-7
    grid[:,-1,2]-=1e-14
    assert mesh_shell(grid)['closed']


def test_strict_exposed_candidate_never_uses_junction_or_internal():
    from junction_diagnostics import exposed_candidates
    result,best=exposed_candidates([[.01,.02,.03],[.04,.05,.06]], [['internal','junction','unknown'],['exposed','internal','exposed']],[1,2,3])
    np.testing.assert_allclose(best[[0,2]],[.04,.06]);assert np.isinf(best[1])
    assert result['unresolved_count']==1 and result['unresolved_area_fraction']==pytest.approx(1/3)
    assert result['status']=='NOT_VERIFIED'


def test_unknown_shell_not_masked_by_junction():
    t,p=np.meshgrid(np.linspace(0,np.pi,25),np.linspace(0,2*np.pi,49),indexing='ij')
    grid=np.stack([np.cos(t),np.sin(t)*np.cos(p),np.sin(t)*np.sin(p)],axis=-1)
    sphere=mesh_shell(grid);opened=mesh_shell((grid+np.array([.1,0,0]))[1:-1]);point=np.array([[1.,0,0]])
    for shells in [[('closed',sphere),('open',opened)],[('open',opened),('closed',sphere)]]:
        assert classify_exposure(point,shells)[0][0]=='unknown'


def test_sampled_fallback_skips_hidden_and_junction_nodes(monkeypatch):
    from junction_diagnostics import sampled_fallback
    import validate_geometry
    def classify(points,others):
        labels=np.where(points[:,0]<.1,'internal',np.where(points[:,0]<.2,'junction','exposed'))
        return labels,np.full(len(points),'test')
    monkeypatch.setattr(validate_geometry,'classify_exposure',classify)
    arrays={'wing_grid':np.array([[[.01,0,0],[.11,0,0],[.3,0,0]]]),'wing_points':np.array([[.21,0,0]])}
    d,owner=sampled_fallback(np.array([[0.,0,0]]),('wing',),{'wing':[]},arrays)
    assert d[0]==pytest.approx(.21) and owner[0]=='wing'
    d,owner=sampled_fallback(np.array([[0.,0,0]]),('wing',),{'wing':[]},arrays,neighbors=2)
    assert np.isinf(d[0]) and owner[0]==''


def test_sparse_alternatives_keep_primary_and_missing_distinct(monkeypatch):
    import validate_geometry
    from junction_diagnostics import forward_review
    monkeypatch.setattr(validate_geometry,'classify_exposure',lambda p,o:(np.full(len(p),'exposed'),np.full(len(p),'test')))
    arrays={'wing_forward_m':np.array([.01,.02])}
    for target,d in [('fuselage',.03),('fairing',.04),('pylon',.05)]:
        stem='wing_to_'+target
        arrays[stem+'_m']=np.array([np.inf,d])
        arrays[stem+'_foot']=np.array([[np.nan]*3,[1.,0.,0.]])
        arrays[stem+'_evaluated']=np.array([False,True])
    reference={'wing_points':np.zeros((2,3)),'wing_weights':np.ones(2)}
    shells={k:[] for k in COMPONENTS}
    labels=np.array(['exposed','internal'])
    result,best,owner=forward_review('wing',arrays,reference,shells,labels)
    np.testing.assert_allclose(best,[.01,.03]);assert owner.tolist()==['wing','fuselage']
    assert result['alternate_scope']=='unresolved_primary_feet_only'
    assert 'unrestricted_neighborhood_min' not in result
    assert result['alternate_evaluated_counts']=={'fuselage':1,'fairing':1,'pylon':1}
    arrays['wing_to_pylon_evaluated'][0]=True
    with pytest.raises(ValueError,match='mask'):
        forward_review('wing',arrays,reference,shells,labels)


def test_sparse_missing_never_becomes_valid_distance():
    from junction_diagnostics import exposed_candidates
    result,best=exposed_candidates([[.01,.02],[np.inf,np.inf]], [['exposed','internal'],['not_evaluated','not_evaluated']],[1,1])
    assert best[0]==.01 and np.isinf(best[1]) and result['unresolved_count']==1
    with pytest.raises(ValueError): exposed_candidates([[.01],[np.inf]],[['exposed'],['exposed']],[1])

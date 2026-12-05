"""Offline contracts and deliberately selected OpenVSP 3.50.5 integration tests."""
import json
import math
from pathlib import Path
import subprocess

import numpy as np
import pytest

from openvsppy.geometry import AnalysisSTL as stl, AnalysisCFDMesh as cfd
from openvsppy.geometry._surface_mesh import _read_ascii_stl, _analyze_surface_mesh
from test_cfd_mesh import TETRA, write_stl, make_spheres

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('old,scale,expected', [(33,2,65),(6,.5,4),(102,2,203),(2,.5,2),(11,1,11)])
def test_scale(old, scale, expected):
    assert stl._scaled_count(old, scale) == expected


@pytest.mark.parametrize('kwargs', [dict(geom_set=-1),dict(geom_set=3,geom_names=['A']),dict(geom_names='A'),dict(geom_names=[]),dict(geom_names=['A','A']),dict(trim=1),dict(multi_solid=1),dict(tessellation_scale=0),dict(tessellation_scale=float('nan')),dict(max_triangles=0),dict(max_input_triangles=1.5),dict(timeout=0),dict(tessellation_overrides={'A':{'SectTess_U':{0:4}}}),dict(tessellation_overrides={'A':{'Unknown':1}}),dict(tessellation_overrides={'A':{'Tess_W':True}})])
def test_bad_arguments(tmp_path, kwargs):
    source = tmp_path/'source.vsp3'; source.touch()
    with pytest.raises(ValueError):
        stl.vsp_export_stl(source,tmp_path/'out.stl',**kwargs)
    assert list(tmp_path.iterdir()) == [source]


def test_overrides():
    assert stl._normalize_overrides({'A':{'SectTess_U':{1:5},'Tess_W':33}})=={'A':{'SectTess_U':{'1':5},'Tess_W':33}}


def test_parser_limit(tmp_path):
    p=tmp_path/'a.stl';write_stl(p,TETRA)
    assert len(_read_ascii_stl(p,4)[0])==4
    with pytest.raises(ValueError,match='exceeds limit'):
        _read_ascii_stl(p,3)
    assert cfd._read_ascii_stl is _read_ascii_stl
    assert cfd._analyze_surface_mesh is _analyze_surface_mesh


def test_cfd_warning_stdout(tmp_path,capsys):
    with pytest.raises(FileNotFoundError):
        cfd.vsp_cfd_mesh(tmp_path/'missing.vsp3',tmp_path/'a.stl',verbose=0)
    captured=capsys.readouterr()
    assert captured.out.count('WARNING:')==1 and '3.50.5' in captured.out and not captured.err


@pytest.mark.parametrize('mode', ['success','raw','crash','timeout','missing','open','limit','input_limit','native_error','removed','mismatch'])
def test_worker_contract(tmp_path,monkeypatch,mode):
    source=tmp_path/'source.vsp3';source.write_bytes(b'original');target=tmp_path/'out.stl'
    def fake_run(command,*,cwd,env,stdin,stdout,stderr,timeout,check):
        assert command[2:4]==['-m','openvsppy.geometry.AnalysisSTL']
        assert (cwd/'input.vsp3').read_bytes()==b'original'
        stdout.write(b'triangle_mesh_create Error' if mode=='native_error' else b'log')
        if mode=='timeout':raise subprocess.TimeoutExpired(command,timeout)
        if mode=='crash':return subprocess.CompletedProcess(command,3221225477)
        cg={'Total_Num_Tris':5 if mode=='input_limit' else 4,'Num_Open_Meshes_Removed':int(mode=='removed'),'Num_Open_Meshes_Merged':0,'Num_Degen_Tris_Removed':0,'Total_Wet_Area':(3+math.sqrt(3))/2,'Total_Wet_Vol':1/6 if mode!='mismatch' else 1.0}
        (cwd/'result.json').write_text(json.dumps({'CompGeom':cg,'Estimated_Input_Triangles':4}))
        (cwd/'tessellation.csv').write_text('Geom_Name,Parm_Name\n')
        if mode!='missing':write_stl(cwd/'mesh.stl',TETRA[:-1] if mode=='open' else TETRA)
        return subprocess.CompletedProcess(command,0)
    monkeypatch.setattr(stl.subprocess,'run',fake_run)
    if mode in ('success','raw','mismatch'):
        _,s=stl.vsp_export_stl(source,target,trim=mode!='raw',verbose=0)
        assert s['Basic_Validation_Passed'] and target.is_file()
        assert json.loads(target.with_suffix('.summary.json').read_text())==s
        assert not list(tmp_path.glob('.out-stl-*'))
        if mode=='mismatch':assert any('Volume difference' in w for w in s['Warnings'])
    else:
        with pytest.raises(TimeoutError if mode=='timeout' else RuntimeError,match='[Dd]iagnostics'):
            stl.vsp_export_stl(source,target,verbose=0,max_triangles=3 if mode=='limit' else 500000,max_input_triangles=4 if mode=='input_limit' else 250000)
        assert not target.exists()
        assert len(list(tmp_path.glob('.out-stl-*')))==1
    assert source.read_bytes()==b'original'


def test_existing_output(tmp_path):
    source=tmp_path/'a.vsp3';source.touch();other=tmp_path/'out.tessellation.csv';other.write_text('old')
    with pytest.raises(FileExistsError):stl.vsp_export_stl(source,tmp_path/'out.stl')
    assert other.read_text()=='old'


@pytest.mark.native_openvsp
@pytest.mark.parametrize('overlap',[False,True])
def test_native_stl_spheres(native_openvsp,tmp_path,overlap):
    source=tmp_path/'spheres.vsp3';make_spheres(native_openvsp,source,overlap)
    original=source.read_bytes()
    _,s=stl.vsp_export_stl(source,tmp_path/'a.stl',tessellation_scale=2.,timeout=300)
    assert s['Basic_Validation_Passed'] and s['Signed_Volume']>0
    assert s['Signed_Volume']==pytest.approx(8*math.pi/3-5*math.pi/12 if overlap else 4*math.pi/3,rel=.1)
    assert s['Total_Area']==pytest.approx(6*math.pi if overlap else 4*math.pi,rel=.1)
    assert s['CompGeom_Input_Triangles']>0 and source.read_bytes()==original


@pytest.mark.native_openvsp
def test_native_stl_limits(native_openvsp,tmp_path):
    source=tmp_path/'sphere.vsp3';make_spheres(native_openvsp,source)
    with pytest.raises(RuntimeError):stl.vsp_export_stl(source,tmp_path/'pre.stl',max_input_triangles=1,timeout=300)
    diag,=tmp_path.glob('.pre-stl-*')
    assert (diag/'preflight.json').is_file() and 'ComputeCompGeom\n' not in (diag/'native.log').read_text()
    with pytest.raises(RuntimeError):stl.vsp_export_stl(source,tmp_path/'final.stl',max_triangles=1,timeout=300)
    assert not (tmp_path/'final.stl').exists()


@pytest.mark.native_openvsp
def test_native_stl_wing(native_openvsp,tmp_path):
    vsp=native_openvsp;vsp.ClearVSPModel();gid=vsp.AddGeom('WING','');vsp.SetGeomName(gid,'Wing');vsp.Update()
    source=tmp_path/'wing.vsp3';vsp.WriteVSPFile(str(source),vsp.SET_ALL)
    _,s=stl.vsp_export_stl(source,tmp_path/'a.stl',geom_names=['Wing'],timeout=300)
    assert s['Basic_Validation_Passed'] and s['Signed_Volume']>0


@pytest.mark.native_openvsp
@pytest.mark.slow
def test_native_stl_crm_hs(tmp_path):
    model=ROOT/'examples/models/CRM-HS/CRM-HS.vsp3'
    record=json.loads((model.parent/'validation/tessellation/equal_tess_summary.json').read_text())
    assert stl._sha(model)==record['output_model_sha256']
    _,s=stl.vsp_export_stl(model,tmp_path/'crm.stl',geom_set=6,timeout=1800)
    assert s['Basic_Validation_Passed'] and s['Signed_Volume']>0


@pytest.mark.parametrize('mode', ['trim','raw','prelimit','sect_override','bad_override'])
def test_native_worker_api_sequence(tmp_path,monkeypatch,mode):
    """Mock the native boundary, including set visibility, results and UV counts."""
    from types import SimpleNamespace
    class FakeVSP:
        SET_ALL=0;SET_FIRST_USER=3;CFD_NORMAL=0;EXPORT_STL=10
        ErrorMgrSingleton=SimpleNamespace(getInstance=lambda:SimpleNamespace(GetNumTotalErrors=lambda:0))
        def __init__(self):
            self.ids=['A'];self.flags={};self.parms={'Tess_W':9,'Tess_U':5,'CapUMinTess':3,'SectTess_U1':5,'SectTess_U2':4,'MultiSolid':0,'ExportPropMainSurf':0};self.calls=[]
        def GetVSPVersion(self):return 'OpenVSP 3.50.5'
        def ClearVSPModel(self):pass
        def ReadVSPFile(self,p):assert Path(p).name=='input.vsp3'
        def Update(self):pass
        def FindGeoms(self):return self.ids.copy()
        def GetNumSets(self):return 10
        def GetGeomSetAtIndex(self,s):return self.ids.copy() if s==0 else [x for x in self.ids if self.flags.get((x,s))]
        def SetSetFlag(self,g,s,v):self.flags[g,s]=v
        def GetGeomName(self,g):return 'Aircraft' if g=='A' else 'Mesh'
        def GetGeomTypeName(self,g):return ('WING' if mode in ('sect_override','bad_override') else 'ELLIPSOID') if g=='A' else 'MESH'
        def GetTotalNumSurfs(self,g):return 2
        def GetNumMainSurfs(self,g):return 1
        def GetGeomVSPSurfCfdType(self,g,i):return 0
        def CompVecPnt01(self,g,i,u,w):return [SimpleNamespace(x=lambda a=a:a,y=lambda b=b:b,z=lambda:float(i)) for a,b in zip(u,w)]
        def FindParm(self,g,n,group):return n
        def GetParmVal(self,p):return self.parms[p]
        def GetParmLowerLimit(self,p):return 0 if p in ('MultiSolid','ExportPropMainSurf') else 2
        def GetParmUpperLimit(self,p):return 1001
        def SetParmVal(self,p,v):self.parms[p]=v
        def GetNumXSecSurfs(self,g):return 1
        def GetXSecSurf(self,g,i):return 'XS'
        def GetNumXSec(self,x):return 3
        def GetXSec(self,x,i):return str(i)
        def GetXSecParm(self,x,p):return p+x
        def GetUWTess01(self,g,i):return np.linspace(0,1,self.parms['Tess_U']),np.linspace(0,1,self.parms['Tess_W'])
        def GetNumResults(self,n):return int('CompGeom' in self.calls)
        def ComputeCompGeom(self,s,h,e):assert self.GetGeomSetAtIndex(s)==['A'];self.calls.append('CompGeom');self.ids.append('M');self.flags['M',s]=True;return 'M'
        def FindResultsID(self,n,i):return 'R'
        def GetAllDataNames(self,r):return stl.COUNT_FIELDS+stl.TOTAL_FIELDS+('Meshes_Merged_Names','Meshes_Removed_Names')
        def GetStringResults(self,r,k):return ['M'] if k=='Mesh_GeomID' else []
        def GetIntResults(self,r,k):return [32 if k=='Total_Num_Tris' else 1 if k in ('Num_Comps','Num_Meshes','Total_Num_Meshes') else 0]
        def GetDoubleResults(self,r,k):return [1.]
        def GetVehicleID(self):return 'V'
        def ExportFile(self,p,s,t):
            self.calls.append('Export')
            if mode=='raw':assert self.GetGeomSetAtIndex(s)==['A'];self.ids.append('M')
            else:assert self.GetGeomSetAtIndex(s)==['M']
            write_stl(Path(p),TETRA);return 'M'
    fake=FakeVSP();monkeypatch.setattr(stl,'import_openvsp',lambda:fake)
    req=dict(geom_set=0,geom_names=None,trim=mode!='raw',multi_solid=False,tessellation_scale=2.,tessellation_overrides={'Aircraft':{'SectTess_U':{'2':12}}} if mode=='sect_override' else {'Aircraft':{'Tess_U':9}} if mode=='bad_override' else {},max_input_triangles=1 if mode=='prelimit' else 250000,max_triangles=500000)
    p=tmp_path/'request.json';p.write_text(json.dumps(req));(tmp_path/'input.vsp3').touch()
    if mode in ('prelimit','bad_override'):
        with pytest.raises(ValueError):stl._stl_worker(p)
        assert not fake.calls
    else:
        stl._stl_worker(p);result=json.loads((tmp_path/'result.json').read_text());assert result['Fixed_UV_Max_Difference']==0
        assert fake.calls==(['Export'] if mode=='raw' else ['CompGeom','Export'])
        if mode=='sect_override':assert fake.parms['SectTess_U2']==12
        else:assert fake.parms['Tess_W']==17 and result['Estimated_Input_Triangles']==2*2*8*16


@pytest.mark.native_openvsp
def test_native_stl_multisolid(native_openvsp,tmp_path):
    source=tmp_path/'spheres.vsp3';make_spheres(native_openvsp,source,True)
    _,a=stl.vsp_export_stl(source,tmp_path/'single.stl',tessellation_scale=2.,timeout=300)
    regions,b=stl.vsp_export_stl(source,tmp_path/'multi.stl',multi_solid=True,tessellation_scale=2.,timeout=300)
    assert len(regions)>=2 and b['Basic_Validation_Passed']
    assert b['Total_Area']==pytest.approx(a['Total_Area'],rel=.001)
    assert b['Signed_Volume']==pytest.approx(a['Signed_Volume'],rel=.001)


@pytest.mark.native_openvsp
def test_native_stl_raw(native_openvsp,tmp_path):
    source=tmp_path/'spheres.vsp3';make_spheres(native_openvsp,source,True)
    _,s=stl.vsp_export_stl(source,tmp_path/'raw.stl',trim=False,tessellation_scale=2.,timeout=300)
    assert s['CompGeom'] is None and s['Total_Area']==pytest.approx(8*math.pi,rel=.1)
    assert s['Num_Connected_Components']==2


@pytest.mark.native_openvsp
@pytest.mark.slow
def test_native_stl_nacelle(tmp_path):
    model=ROOT/'examples/models/CRM-HS/CRM-HS.vsp3'
    _,s=stl.vsp_export_stl(model,tmp_path/'nacelle.stl',geom_set=10,timeout=900)
    assert s['Basic_Validation_Passed'] and s['Num_Connected_Components']==2
    assert s['Num_Vertices']-s['Num_Edges']+s['Num_Tris']==0


@pytest.mark.parametrize('trim', [True, False])
def test_numerical_seam_roundtrip(tmp_path, trim):
    from openvsppy.geometry._surface_mesh import _prepare_exported_stl
    tri = TETRA.copy()
    tri[0,0,0] = 1e-18
    names = ['Wing', 'Body', 'Wing', 'Body']
    # Use the production writer to preserve the non-contiguous region order.
    from openvsppy.geometry._surface_mesh import _write_normalized_ascii_stl
    raw = tmp_path/'raw.stl'; final = tmp_path/'final.stl'
    _write_normalized_ascii_stl(raw, tri, names)
    original = raw.read_bytes()
    _, s, chosen = _prepare_exported_stl(raw, final, 4, trim=trim)
    assert raw.read_bytes() == original
    assert s['Raw_Num_Boundary_Edges'] == 4
    if trim:
        assert chosen == final and s['Vertex_Merge_Status']=='APPLIED'
        assert s['Num_Merged_Vertices']==1 and s['Max_Vertex_Displacement']==1e-18
        assert s['Watertight'] and s['Vertex_Manifold_Checked'] and s['Genus']==0
        assert s['Euler_Characteristic']==2 and s['Num_Tris']==4
        out, regions = _read_ascii_stl(final)
        assert np.array_equal(out,TETRA) and regions.tolist()==names
    else:
        assert chosen==raw and not final.exists() and not s['Watertight']
        assert s['Vertex_Merge_Status']=='DISABLED'


def test_closed_mesh_not_rewritten(tmp_path):
    from openvsppy.geometry._surface_mesh import _prepare_exported_stl
    raw=tmp_path/'raw.stl'; final=tmp_path/'final.stl';write_stl(raw,TETRA)
    _,s,path=_prepare_exported_stl(raw,final,4,trim=True)
    assert path==raw and not final.exists() and s['Vertex_Merge_Status']=='NOT_NEEDED'
    assert s['Genus']==0


@pytest.mark.parametrize('offset',[1e-6,1e-9])
def test_real_gap_refused(tmp_path,offset):
    from openvsppy.geometry._surface_mesh import _prepare_exported_stl
    tri=TETRA.copy();tri[0,0,0]=offset
    raw=tmp_path/'raw.stl';final=tmp_path/'final.stl';write_stl(raw,tri)
    _,s,path=_prepare_exported_stl(raw,final,4,trim=True)
    assert path==raw and not final.exists() and not s['Watertight']
    assert s['Vertex_Merge_Status']=='REJECTED'


def test_transitive_boundary_merge_refused(tmp_path):
    from openvsppy.geometry._surface_mesh import _prepare_exported_stl
    tri=TETRA.copy();tri[0,0,0]=1.1e-12;tri[1,0,0]=2.2e-12
    raw=tmp_path/'raw.stl';final=tmp_path/'final.stl';write_stl(raw,tri)
    _,s,path=_prepare_exported_stl(raw,final,4,trim=True)
    assert path==raw and not s['Watertight'] and not final.exists()
    assert 'transitive' in s['Vertex_Merge_Reason']


def test_incomplete_seam_refused(tmp_path):
    from openvsppy.geometry._surface_mesh import _prepare_exported_stl
    tri=TETRA.copy();tri[0,0,0]=1e-18;tri[1,1,1]=1e-6
    raw=tmp_path/'raw.stl';final=tmp_path/'final.stl';write_stl(raw,tri)
    _,s,path=_prepare_exported_stl(raw,final,4,trim=True)
    assert path==raw and s['Vertex_Merge_Status']=='REJECTED'
    assert not s['Watertight'] and not final.exists() and s['Num_Merged_Vertices']==0


def test_merge_would_collapse_face_refused(tmp_path):
    from openvsppy.geometry._surface_mesh import _prepare_exported_stl
    tri=np.array([[[0.,0.,0.],[1e-14,0.,0.],[0.,1.,0.]]])
    raw=tmp_path/'raw.stl';final=tmp_path/'final.stl';write_stl(raw,tri)
    _,s,path=_prepare_exported_stl(raw,final,4,trim=True)
    assert path==raw and 'collapse' in s['Vertex_Merge_Reason'] and not final.exists()


def test_export_publishes_normalized_and_raw(tmp_path,monkeypatch):
    source=tmp_path/'source.vsp3';source.write_bytes(b'original');target=tmp_path/'out.stl'
    tri=TETRA.copy();tri[0,0,0]=1e-18
    def fake_run(command,*,cwd,env,stdin,stdout,stderr,timeout,check):
        stdout.write(b'log')
        cg={'Total_Num_Tris':4,'Num_Open_Meshes_Removed':0,'Num_Open_Meshes_Merged':0,'Num_Degen_Tris_Removed':0,'Total_Wet_Area':(3+math.sqrt(3))/2,'Total_Wet_Vol':1/6}
        (cwd/'result.json').write_text(json.dumps({'CompGeom':cg,'Estimated_Input_Triangles':4}))
        (cwd/'tessellation.csv').write_text('Geom_Name,Parm_Name\n')
        write_stl(cwd/'mesh.stl',tri)
        return subprocess.CompletedProcess(command,0)
    monkeypatch.setattr(stl.subprocess,'run',fake_run)
    _,s=stl.vsp_export_stl(source,target,verbose=0)
    raw=target.with_suffix('.raw.stl')
    assert s['Basic_Validation_Passed'] and s['Vertex_Merge_Status']=='APPLIED'
    assert np.array_equal(_read_ascii_stl(raw)[0],tri)
    assert np.array_equal(_read_ascii_stl(target)[0],TETRA)
    assert s['Raw_STL_SHA256']==stl._sha(raw) and s['Output_STL_SHA256']==stl._sha(target)
    assert not list(tmp_path.glob('.out-stl-*'))
    assert source.read_bytes()==b'original'


def test_raw_sidecar_collision(tmp_path):
    source=tmp_path/'a.vsp3';source.touch();raw=tmp_path/'a.raw.stl';raw.write_text('old')
    with pytest.raises(FileExistsError):stl.vsp_export_stl(source,tmp_path/'a.stl')
    assert raw.read_text()=='old'

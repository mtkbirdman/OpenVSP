"""CFD Mesh file contract, independent topology checks and native benchmarks."""
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
import pytest

from openvsppy.geometry import AnalysisCFDMesh as cfd

ROOT = Path(__file__).resolve().parents[1]
VERTICES = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
TETRA = VERTICES[[[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]]


def write_stl(path, triangles, names=None):
    names = ['shell'] * len(triangles) if names is None else names
    with path.open('w') as f:
        for name in dict.fromkeys(names):
            f.write(f'solid {name}\n')
            for tri, region in zip(triangles, names):
                if region != name:
                    continue
                f.write('facet normal 0 0 1\nouter loop\n')
                for p in tri:
                    f.write('vertex ' + ' '.join(map(str, p)) + '\n')
                f.write('endloop\nendfacet\n')
            f.write(f'endsolid {name}\n')


def analyze(tri):
    return cfd._analyze_surface_mesh(tri, ['shell'] * len(tri))[1]


def test_closed_tetrahedron(tmp_path):
    path = tmp_path / 'multi.stl'
    write_stl(path, TETRA, ['Main Wing_S_Surf0'] * 2 + ['Body'] * 2)
    triangles, names = cfd._read_ascii_stl(path)
    regions, s = cfd._analyze_surface_mesh(triangles, names)
    assert s['Watertight'] and s['Orientation_Consistent']
    assert s['Num_Vertices'] == 4 and s['Num_Edges'] == 6
    assert s['Signed_Volume'] == pytest.approx(1/6)
    assert s['Total_Area'] == pytest.approx((3+math.sqrt(3))/2)
    assert s['Num_Connected_Components'] == 1
    assert list(regions.Region_Name) == ['Main Wing_S_Surf0', 'Body']
    assert regions.Area.sum() == pytest.approx(s['Total_Area'])
    assert not s['Self_Intersection_Checked']


@pytest.mark.parametrize('text', ['', 'solid A\n', 'solid A\nendsolid B\n', 'solid A\nfacet normal nan 0 0\n',
                                  'solid A\nfacet normal 0 0 1\nouter loop\nvertex inf 0 1\n'])
def test_malformed_stl(tmp_path, text):
    path = tmp_path / 'bad.stl'
    path.write_text(text)
    with pytest.raises(ValueError):
        cfd._read_ascii_stl(path)


def test_open_surface():
    assert analyze(TETRA[:-1])['Num_Boundary_Edges'] == 3


def test_duplicate_and_nonmanifold():
    s = analyze(np.concatenate((TETRA, TETRA[:1])))
    assert s['Num_Duplicate_Tris'] == 1
    assert s['Num_NonManifold_Edges'] == 3


def test_degenerate_triangle():
    tri = TETRA.copy()
    tri[0, 1] = tri[0, 0]
    assert analyze(tri)['Num_Degenerate_Tris'] == 1


def test_inconsistent_orientation():
    tri = TETRA.copy()
    tri[0] = tri[0, ::-1]
    assert analyze(tri)['Num_Orientation_Errors'] == 3


def test_disconnected_surfaces():
    s = analyze(np.concatenate((TETRA, TETRA + 3)))
    assert s['Num_Connected_Components'] == 2 and s['Watertight']
    assert s['Component_Signed_Volumes'] == pytest.approx([1/6, 1/6])


def test_pinched_vertex():
    s = analyze(np.concatenate((TETRA, -TETRA[:, ::-1])))
    assert s['Num_Boundary_Edges'] == s['Num_NonManifold_Edges'] == 0
    assert s['Num_NonManifold_Vertices'] == 1 and not s['Watertight']


def test_inward_shell_is_reported_not_repaired():
    s = analyze(TETRA[:, ::-1])
    assert s['Orientation_Consistent'] and s['Signed_Volume'] == pytest.approx(-1/6)


def test_mesh_quality():
    s = analyze(np.array([[[0.,0,0], [1,0,0], [.5,math.sqrt(3)/2,0]]]))
    assert s['Triangle_Quality_Statistics']['Min'] == pytest.approx(1)
    assert s['Minimum_Angle_Statistics']['Min'] == pytest.approx(60)


@pytest.mark.parametrize('kwargs', [{'base_len': 0}, {'base_len': 1, 'min_len': 2}, {'max_gap': float('nan')},
                                   {'growth_ratio': .9}, {'n_circ_seg': 2.5}, {'geom_set': -1},
                                   {'geom_set': 3, 'geom_names': ['A']}, {'geom_names': 'A'},
                                   {'geom_names': []}, {'geom_names': ['A','A']}, {'timeout': 0}])
def test_invalid_settings(tmp_path, kwargs):
    source = tmp_path / 'input.vsp3'
    source.touch()
    with pytest.raises(ValueError):
        cfd.vsp_cfd_mesh(source, tmp_path/'out.stl', **kwargs)
    assert list(tmp_path.iterdir()) == [source]


def test_missing_input(tmp_path):
    with pytest.raises(FileNotFoundError):
        cfd.vsp_cfd_mesh(tmp_path/'missing.vsp3', tmp_path/'out.stl')


def test_existing_output(tmp_path):
    source = tmp_path/'input.vsp3'
    source.touch()
    existing = tmp_path/'out.summary.json'
    existing.write_text('old')
    with pytest.raises(FileExistsError):
        cfd.vsp_cfd_mesh(source, tmp_path/'out.stl')
    assert existing.read_text() == 'old'


@pytest.mark.parametrize('mode', ['success', 'open', 'crash', 'timeout', 'missing'])
def test_worker_file_contract(tmp_path, monkeypatch, mode):
    source = tmp_path/'input.vsp3'
    source.write_bytes(b'original')
    target = tmp_path/'mesh.stl'

    def fake_run(command, *, cwd, env, stdin, stdout, stderr, timeout, check):
        request = json.loads((cwd/'request.json').read_text())
        assert request['input_vsp3'] == str(source)
        assert request['base_len'] == .1
        assert command[2:4] == ['-m', 'openvsppy.geometry.AnalysisCFDMesh']
        stdout.write(b'worker log')
        if mode == 'timeout':
            raise subprocess.TimeoutExpired(command, timeout)
        if mode == 'crash':
            return subprocess.CompletedProcess(command, 99)
        (cwd/'result.json').write_text(json.dumps({'VSP_Version': '3.50.5', 'Mesh_Elapsed_Seconds': .2}))
        if mode != 'missing':
            write_stl(cwd/'mesh.stl', TETRA[:-1] if mode == 'open' else TETRA)
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(cfd.subprocess, 'run', fake_run)
    if mode == 'success':
        regions, summary = cfd.vsp_cfd_mesh(source, target, base_len=.1, verbose=0)
        assert summary['Basic_Validation_Passed'] and len(regions) == 1
        assert summary['Input_SHA256'] == hashlib.sha256(b'original').hexdigest()
        assert target.exists() and target.with_suffix('.cfdmesh.log').read_bytes() == b'worker log'
        assert target.with_suffix('.regions.csv').exists()
        assert json.loads(target.with_suffix('.summary.json').read_text()) == summary
        assert not list(tmp_path.glob('.mesh-cfdmesh-*'))
    else:
        with pytest.raises(TimeoutError if mode == 'timeout' else RuntimeError, match='diagnostics|Diagnostics'):
            cfd.vsp_cfd_mesh(source, target, base_len=.1, verbose=0)
        assert not target.exists()
        scratch, = tmp_path.glob('.mesh-cfdmesh-*')
        assert (scratch/'native.log').exists()
        if mode == 'open':
            assert not json.loads((scratch/'summary.json').read_text())['Basic_Validation_Passed']
    assert source.read_bytes() == b'original'


def make_spheres(vsp, path, overlap=False):
    vsp.ClearVSPModel()
    for i in range(2 if overlap else 1):
        gid = vsp.AddGeom('ELLIPSOID', '')
        vsp.SetGeomName(gid, f'Sphere {i}')
        for axis in 'ABC':
            vsp.SetParmVal(gid, axis+'_Radius', 'Design', 1.)
        vsp.SetParmVal(gid, 'X_Rel_Location', 'XForm', float(i))
    vsp.Update()
    vsp.WriteVSPFile(str(path), vsp.SET_ALL)


@pytest.mark.native_openvsp
@pytest.mark.parametrize('overlap', [False, True])
def test_native_cfd_mesh_sphere(native_openvsp, tmp_path, overlap):
    source = tmp_path/'sphere.vsp3'
    make_spheres(native_openvsp, source, overlap)
    original = source.read_bytes()
    _, s = cfd.vsp_cfd_mesh(source, tmp_path/'sphere.stl', base_len=.12, min_len=.015,
                            max_gap=.002, n_circ_seg=32, growth_ratio=1.2, timeout=300)
    expected_v = 8*math.pi/3 - 5*math.pi/12 if overlap else 4*math.pi/3
    expected_a = 6*math.pi if overlap else 4*math.pi
    assert s['Basic_Validation_Passed']
    assert s['Signed_Volume'] == pytest.approx(expected_v, rel=.03)
    assert s['Total_Area'] == pytest.approx(expected_a, rel=.03)
    assert source.read_bytes() == original
    assert s['Growth_Ratio'] == pytest.approx(1.2)


@pytest.mark.native_openvsp
def test_native_cfd_mesh_wing(native_openvsp, tmp_path):
    vsp = native_openvsp
    vsp.ClearVSPModel()
    gid = vsp.AddGeom('WING', '')
    vsp.SetGeomName(gid, 'Wing')
    vsp.Update()
    source = tmp_path/'wing.vsp3'
    vsp.WriteVSPFile(str(source), vsp.SET_ALL)
    _, s = cfd.vsp_cfd_mesh(source, tmp_path/'wing.stl', geom_names=['Wing'],
                            base_len=.2, min_len=.01, max_gap=.002, timeout=300)
    assert s['Basic_Validation_Passed'] and s['Signed_Volume'] > 0


@pytest.mark.native_openvsp
@pytest.mark.slow
def test_native_cfd_mesh_g103a(tmp_path):
    _, s = cfd.vsp_cfd_mesh(ROOT/'examples/models/G103A/G103A.vsp3', tmp_path/'g103a.stl', timeout=1200)
    assert s['Basic_Validation_Passed']


@pytest.mark.native_openvsp
@pytest.mark.slow
def test_native_cfd_mesh_crm_hs(tmp_path):
    _, s = cfd.vsp_cfd_mesh(ROOT/'examples/models/CRM-HS/CRM-HS.vsp3', tmp_path/'crm.stl', geom_set=6, timeout=3600)
    assert s['Basic_Validation_Passed']


@pytest.mark.native_openvsp
def test_native_cfd_mesh_relative_lengths(native_openvsp, tmp_path):
    vsp = native_openvsp
    source = tmp_path/'relative.vsp3'
    make_spheres(vsp, source)
    density = vsp.FindContainer('CFDGridDensity', 0)
    for name, value in [('BaseAbsRel', vsp.REL), ('BaseLenFrac', .04),
                        ('MinAbsRel', vsp.REL), ('MinFrac', .1),
                        ('MaxGapAbsRel', vsp.REL), ('MaxGapFrac', .02)]:
        vsp.SetParmVal(density, name, 'CFDGridDensity', value)
    vsp.WriteVSPFile(str(source), vsp.SET_ALL)
    _, s = cfd.vsp_cfd_mesh(source, tmp_path/'relative.stl', geom_names=['Sphere 0'], timeout=300)
    assert s['Base_Len'] == pytest.approx(.04*s['Selected_BBox_Diagonal'])
    assert s['Min_Len'] == pytest.approx(.1*s['Base_Len'])
    assert s['Max_Gap'] == pytest.approx(.02*s['Base_Len'])
    _, explicit = cfd.vsp_cfd_mesh(source, tmp_path/'absolute.stl', base_len=.16, timeout=300)
    assert explicit['Base_Len'] == pytest.approx(.16)
    assert explicit['Min_Len'] == pytest.approx(.016)
    assert explicit['Max_Gap'] == pytest.approx(.0032)


@pytest.mark.native_openvsp
@pytest.mark.slow
def test_native_cfd_mesh_nacelle(tmp_path):
    # CRM-HS set 10 contains the nacelle only; no negative-volume duct models.
    _, s = cfd.vsp_cfd_mesh(ROOT/'examples/models/CRM-HS/CRM-HS.vsp3', tmp_path/'nacelle.stl', geom_set=10, timeout=1200)
    assert s['Basic_Validation_Passed']
    # This checks topology, not whether the intended flow passage is preserved.
    assert s['Signed_Volume'] > 0


def test_worker_relative_settings_and_native_selection(tmp_path, monkeypatch):
    class Manager:
        def GetNumTotalErrors(self): return 0

    class FakeVSP:
        SET_ALL, SET_SHOWN, SET_NOT_SHOWN, SET_FIRST_USER, SET_NONE = 0, 1, 2, 3, -1
        ABS, REL = 0, 1
        CFD_NORMAL, WING_SURF = 0, 1
        CFD_MAX_EDGE_LEN, CFD_MIN_EDGE_LEN, CFD_MAX_GAP, CFD_NUM_CIRCLE_SEGS = range(4)
        CFD_GROWTH_RATIO, CFD_LIMIT_GROWTH_FLAG, CFD_HALF_MESH_FLAG, CFD_FAR_FIELD_FLAG, CFD_INTERSECT_SUBSURFACE_FLAG, CFD_STL_TYPE = range(4, 10)
        class ErrorMgrSingleton:
            @staticmethod
            def getInstance(): return Manager()

        def __init__(self):
            self.p = {}
            for n, v in dict(BaseLen=.5, MinLen=.025, MaxGap=.005, NCircSeg=16, GrowRatio=1.3,
                             RigorLimit=0, BaseAbsRel=1, MinAbsRel=1, MaxGapAbsRel=1,
                             BaseLenFrac=.1, MinFrac=.1, MaxGapFrac=.05).items():
                self.p['CFDGridDensity', n, 'CFDGridDensity'] = v
            for gid, x in [('wing', 0), ('body', 100)]:
                for axis, length, lower in zip('XYZ', [3,4,0], [x,0,0]):
                    self.p[gid, axis+'_Len', 'BBox'] = length
                    self.p[gid, axis+'_Min', 'BBox'] = lower
            self.selected = {'wing'}
            self.wakes = []

        def GetVSPVersion(self): return 'OpenVSP 3.50.5'
        def ClearVSPModel(self): pass
        def ReadVSPFile(self, path): pass
        def Update(self): pass
        def FindGeoms(self): return ['wing', 'body']
        def GetNumSets(self): return 5
        def GetGeomSetAtIndex(self, index): return list(self.selected)
        def SetSetFlag(self, gid, index, flag):
            if flag: self.selected.add(gid)
            else: self.selected.discard(gid)
        def GetGeomName(self, gid): return gid
        def GetGeomTypeName(self, gid): return 'Wing'
        def GetNumMainSurfs(self, gid): return 1
        def GetGeomVSPSurfType(self, gid, i): return self.WING_SURF
        def GetGeomVSPSurfCfdType(self, gid, i): return self.CFD_NORMAL
        def SetCFDWakeFlag(self, gid, flag): self.wakes.append((gid, flag))
        def FindContainer(self, name, index): return name
        def GetVehicleID(self): return 'vehicle'
        def FindParm(self, container, name, group): return (container, name, group)
        def GetParmLowerLimit(self, pid): return -1e12
        def GetParmUpperLimit(self, pid): return 1e12
        def GetParmVal(self, pid): return self.p[pid]
        def SetParmVal(self, pid, value): self.p[pid] = value
        def SetCFDMeshVal(self, constant, value):
            if constant <= 5:
                name = ['BaseLen','MinLen','MaxGap','NCircSeg','GrowRatio','RigorLimit'][constant]
                pid = ('CFDGridDensity', name, 'CFDGridDensity')
            else:
                name = ['HalfMesh','FarMesh','IntersectSubSurfs'][constant-6]
                pid = ('CFDMeshSettings', name, 'Global' if constant == 8 else 'FarField')
            self.p[pid] = value
        def SetComputationFileName(self, kind, path): self.path = Path(path)
        def ComputeCFDMesh(self, index, degen, kind):
            assert index == self.SET_FIRST_USER and degen == self.SET_NONE
            assert self.p['CFDMeshSettings','Set','Global'] == index
            assert self.p['CFDMeshSettings','UseMode','Global'] == 0
            write_stl(self.path, TETRA)

    fake = FakeVSP()
    monkeypatch.setattr(cfd, 'import_openvsp', lambda: fake)
    request = dict(input_vsp3='dummy.vsp3', geom_set=1, geom_names=None, base_len=None,
                   min_len=None, max_gap=None, n_circ_seg=None, growth_ratio=1.2,
                   rigor_limit=None, intersect_subsurfaces=True, multi_solid=True)
    path = tmp_path/'request.json'
    path.write_text(json.dumps(request))
    cfd._cfd_mesh_worker(path)
    s = json.loads((tmp_path/'result.json').read_text())
    assert s['Selected_BBox_Diagonal'] == 5
    assert s['Base_Len'] == pytest.approx(.5)
    assert s['Min_Len'] == pytest.approx(.05)
    assert s['Max_Gap'] == pytest.approx(.025)
    assert s['Growth_Ratio'] == 1.2
    assert s['Geom_Set'] == 1 and s['Native_Geom_Set'] == 3
    assert fake.wakes == [('wing', False)]

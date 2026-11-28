"""CompGeom API contract and independent geometric benchmarks."""
from pathlib import Path
import math

import numpy as np
import pytest

from openvsppy.geometry.AnalysisCompGeom import vsp_comp_geom
from openvsppy.core.util import find_one_geom


class FakeCompGeomVSP:
    """Simulate the state changes and flat Results layout of ComputeCompGeom."""
    SET_ALL, SET_SHOWN, SET_NOT_SHOWN, SET_FIRST_USER = range(4)

    def __init__(self):
        self.flags = {'a': [True, True, False, False, True],
                      'b': [True, False, True, True, False]}
        self.export = {'CompGeom_TXT_Export': 1., 'CompGeom_CSV_Export': 0.}
        self.results = {'old': {'Mesh_GeomID': ['old_mesh']}}
        self.targets = []
        self.failure = None
        self.overrides = {}

    def FindGeoms(self):
        return tuple(self.flags)

    def GetNumSets(self):
        return 5

    def GetGeomSetAtIndex(self, index):
        return tuple(gid for gid, flags in self.flags.items() if flags[index])

    def GetSetFlag(self, gid, index):
        return self.flags[gid][index]

    def SetSetFlag(self, gid, index, flag):
        self.flags[gid][index] = flag
        if index == self.SET_SHOWN:
            self.flags[gid][self.SET_NOT_SHOWN] = not flag

    def GetVehicleID(self):
        return 'vehicle'

    def FindParm(self, gid, name, group):
        assert gid == 'vehicle' and group == 'ExportFlag'
        return name if name in self.export else ''

    def GetParmVal(self, pid):
        return self.export[pid]

    def SetParmVal(self, pid, value):
        self.export[pid] = value

    def ComputeCompGeom(self, index, half, exports):
        assert half is False and exports == 0
        self.targets.append(self.GetGeomSetAtIndex(index))
        self.export = dict.fromkeys(self.export, 0.)
        for gid in self.flags:
            self.SetSetFlag(gid, self.SET_SHOWN, False)
        if self.failure == 'none':
            return 'NONE'
        self.flags['mesh'] = [True, True, False, index == 3, index == 4]
        if self.failure == 'exception':
            raise RuntimeError('native exception')
        if self.failure == 'stale':
            return 'mesh'
        count = len(self.targets[-1])
        self.results['new'] = {
            'Mesh_GeomID': ['wrong' if self.failure == 'mismatch' else 'mesh'],
            'Comp_Name': ['SameName'] * count,
            'Theo_Area': [4.] * count, 'Wet_Area': [3.] * count,
            'Theo_Vol': [2.] * count, 'Wet_Vol': [1.5] * count,
            'Total_Theo_Area': [4. * count], 'Total_Wet_Area': [3. * count],
            'Total_Theo_Vol': [2. * count], 'Total_Wet_Vol': [1.5 * count],
            'Num_Meshes': [count], 'Num_Degen_Tris_Removed': [0],
            'Num_Open_Meshes_Removed': [0], 'Num_Open_Meshes_Merged': [0],
            'Meshes_Removed_Names': [], 'Meshes_Merged_Names': [],
        }
        self.results['new'].update(self.overrides)
        if self.failure == 'missing':
            del self.results['new']['Total_Wet_Vol']
        if self.failure == 'exception_after_result':
            raise RuntimeError('native exception')
        return 'mesh'

    def GetNumResults(self, name):
        assert name == 'Comp_Geom'
        return len(self.results)

    def FindResultsID(self, name, index):
        assert name == 'Comp_Geom'
        return list(self.results)[index]

    def GetAllDataNames(self, rid):
        return tuple(self.results[rid])

    def GetStringResults(self, rid, field):
        return tuple(self.results[rid][field])

    GetDoubleResults = GetStringResults
    GetIntResults = GetStringResults

    def DeleteGeom(self, gid):
        del self.flags[gid]

    def DeleteResult(self, rid):
        del self.results[rid]

    def Update(self):
        pass


@pytest.fixture
def fake():
    from copy import deepcopy
    vsp = FakeCompGeomVSP()
    original = deepcopy((vsp.flags, vsp.export, vsp.results))
    yield vsp
    assert (vsp.flags, vsp.export, vsp.results) == original


def test_default_and_repeated_analysis(fake, capsys):
    components, summary = vsp_comp_geom(fake, verbose=0)
    assert list(components.columns) == ['Comp_Name', 'Theo_Area', 'Wet_Area', 'Theo_Vol', 'Wet_Vol']
    assert components.Comp_Name.tolist() == ['SameName', 'SameName']
    assert summary['Total_Wet_Vol'] == 3.
    assert summary['Total_Theo_Area'] == 8.
    assert summary['Num_Meshes'] == 2
    assert summary['Meshes_Removed_Names'] == []
    assert capsys.readouterr().out == ''
    for _ in range(3):
        _, result = vsp_comp_geom(fake, verbose=0)
        assert result == summary
    assert fake.targets == [('a', 'b')] * 4


@pytest.mark.parametrize('kwargs,expected', [
    ({'geom_set': 3}, ('b',)), ({'geom_set': 1}, ('a',)),
    ({'geom_set': 2}, ('b',)), ({'geom_ids': ['a']}, ('a',)),
    ({'geom_ids': ['a', 'b', 'a']}, ('a', 'b')),
])
def test_target_selection(fake, kwargs, expected):
    components, summary = vsp_comp_geom(fake, **kwargs)
    assert fake.targets == [expected]
    assert len(components) == len(expected)
    assert summary['Total_Wet_Vol'] == 1.5 * len(expected)


@pytest.mark.parametrize('kwargs', [
    {'geom_set': 0, 'geom_ids': ['a']}, {'geom_set': -1}, {'geom_set': 5},
    {'geom_set': 1.5}, {'geom_ids': []}, {'geom_ids': ['missing']}, {'geom_ids': 'a'},
])
def test_invalid_selection(fake, kwargs):
    with pytest.raises(ValueError):
        vsp_comp_geom(fake, **kwargs)
    assert not fake.targets


def test_empty_set(fake):
    with pytest.raises(ValueError, match='empty'):
        # Set 4 is made empty before the call; restore the fixture afterwards.
        fake.SetSetFlag('a', 4, False)
        try:
            vsp_comp_geom(fake, geom_set=4)
        finally:
            fake.SetSetFlag('a', 4, True)


@pytest.mark.parametrize('failure,match', [
    ('none', 'MeshGeom'), ('stale', 'new result'), ('mismatch', 'does not match'),
    ('missing', 'missing fields'), ('exception', 'native exception'),
    ('exception_after_result', 'native exception'),
])
def test_failure_restores_model(fake, failure, match):
    fake.failure = failure
    with pytest.raises(RuntimeError, match=match):
        vsp_comp_geom(fake, geom_ids=['a'])


@pytest.mark.parametrize('overrides,match', [
    ({'Wet_Vol': []}, 'inconsistent'),
    ({'Wet_Vol': [np.nan]}, 'non-finite component'),
    ({'Total_Wet_Vol': [np.inf]}, 'scalar'),
    ({'Total_Wet_Vol': [1., 2.]}, 'scalar'),
])
def test_invalid_result(fake, overrides, match):
    fake.overrides = overrides
    with pytest.raises(RuntimeError, match=match):
        vsp_comp_geom(fake, geom_ids=['a'])


def test_open_mesh_diagnostics(fake):
    fake.overrides = {'Num_Open_Meshes_Merged': [1], 'Meshes_Merged_Names': ['Wing']}
    with pytest.warns(RuntimeWarning, match='modified open meshes'):
        _, summary = vsp_comp_geom(fake, geom_ids=['a'], verbose=0)
    assert summary['Meshes_Merged_Names'] == ['Wing']


@pytest.mark.native_openvsp
@pytest.mark.parametrize('radius_b,distance', [(1., 3.), (1., 1.), (.5, .2), (1., 2.)])
def test_native_sphere_boolean(native_openvsp, native_workspace, radius_b, distance):
    """Closed outward STL spheres; compare all Boolean volumes with analytic spheres.

    The tolerance is a proposed acceptance target, not a measured accuracy claim.
    The polyhedral approximation itself must be within 1% of the analytic sphere.
    """
    from scipy.spatial import ConvexHull

    vsp = native_openvsp
    vsp.ClearVSPModel()
    # Fibonacci points avoid the degenerate pole triangles of a lat/lon grid.
    n = 1600
    z = 1. - 2. * (np.arange(n) + .5) / n
    phi = np.arange(n) * math.pi * (3. - math.sqrt(5.))
    points = np.column_stack((np.sqrt(1-z*z)*np.cos(phi), np.sqrt(1-z*z)*np.sin(phi), z))
    hull = ConvexHull(points)
    assert hull.volume == pytest.approx(4*math.pi/3, rel=.01)
    ids = []
    try:
        for name, radius, center in [('A', 1., 0.), ('B', radius_b, distance)]:
            vertices = points * radius + [center, 0., 0.]
            path = native_workspace / f'{name}.stl'
            with path.open('w') as f:
                f.write(f'solid {name}\n')
                for face, equation in zip(hull.simplices, hull.equations):
                    tri = vertices[face].copy()
                    normal = equation[:3]
                    if np.dot(np.cross(tri[1]-tri[0], tri[2]-tri[0]), normal) < 0:
                        tri[[1, 2]] = tri[[2, 1]]
                    f.write('facet normal ' + ' '.join(map(str, normal)) + '\nouter loop\n')
                    for p in tri:
                        f.write('vertex ' + ' '.join(map(str, p)) + '\n')
                    f.write('endloop\nendfacet\n')
                f.write(f'endsolid {name}\n')
            gid = vsp.ImportFile(str(path), vsp.IMPORT_STL, '')
            assert gid in vsp.FindGeoms()
            ids.append(gid)
        vsp.Update()
        vsp.SetSetFlag(ids[0], vsp.SET_FIRST_USER, True)
        vsp.SetSetFlag(ids[1], vsp.SET_SHOWN, False)
        before = [(gid, vsp.GetSetFlag(gid, vsp.SET_FIRST_USER), vsp.GetSetFlag(gid, vsp.SET_SHOWN)) for gid in ids]
        export_ids = [vsp.FindParm(vsp.GetVehicleID(), name, 'ExportFlag') for name in ('CompGeom_TXT_Export', 'CompGeom_CSV_Export')]
        for pid, value in zip(export_ids, [1., 0.]):
            vsp.SetParmVal(pid, value)
        result_count = vsp.GetNumResults('Comp_Geom')
        _, a = vsp_comp_geom(vsp, geom_ids=ids[:1])
        _, b = vsp_comp_geom(vsp, geom_ids=ids[1:])
        _, ab = vsp_comp_geom(vsp, geom_ids=ids)
        va, vb, vu = [r['Total_Wet_Vol'] for r in (a, b, ab)]
        exact_a, exact_b = 4*math.pi/3, 4*math.pi*radius_b**3/3
        if distance >= 1 + radius_b:
            overlap = 0.
        elif distance <= abs(1 - radius_b):
            overlap = min(exact_a, exact_b)
        else:
            overlap = math.pi*(4+distance)*(2-distance)**2/12  # equal spheres
        assert va == pytest.approx(exact_a, rel=.02)
        assert vb == pytest.approx(exact_b, rel=.02)
        assert a['Total_Wet_Area'] == pytest.approx(4*math.pi, rel=.02)
        assert vu == pytest.approx(exact_a+exact_b-overlap, rel=.02)
        assert va+vb-vu == pytest.approx(overlap, abs=.02*(exact_a+exact_b))
        assert vu-vb == pytest.approx(exact_a-overlap, abs=.02*(exact_a+exact_b))
        assert 2*vu-va-vb == pytest.approx(exact_a+exact_b-2*overlap, abs=.04*(exact_a+exact_b))
        assert list(vsp.FindGeoms()) == ids
        assert [(gid, vsp.GetSetFlag(gid, vsp.SET_FIRST_USER), vsp.GetSetFlag(gid, vsp.SET_SHOWN)) for gid in ids] == before
        assert [vsp.GetParmVal(pid) for pid in export_ids] == [1., 0.]
        assert vsp.GetNumResults('Comp_Geom') == result_count
        assert set(p.suffix for p in native_workspace.iterdir()) == {'.stl'}
    finally:
        vsp.ClearVSPModel()


@pytest.mark.native_openvsp
def test_native_g103a(native_openvsp, isolated_model):
    vsp = native_openvsp
    path = isolated_model(Path(__file__).resolve().parents[1] / 'examples/models/G103A/G103A.vsp3')
    vsp.ClearVSPModel()
    try:
        vsp.ReadVSPFile(str(path))
        vsp.Update()
        ids = list(vsp.FindGeoms())
        wing = find_one_geom(vsp, 'WingGeom')
        _, all_geom = vsp_comp_geom(vsp)
        components, one = vsp_comp_geom(vsp, geom_ids=[wing])
        assert 0 < one['Total_Wet_Vol'] <= all_geom['Total_Wet_Vol']
        assert len(components) >= 2  # symmetric wing produces multiple TMesh rows
        assert list(vsp.FindGeoms()) == ids
        _, repeated = vsp_comp_geom(vsp)
        assert repeated['Total_Wet_Vol'] == pytest.approx(all_geom['Total_Wet_Vol'], rel=1e-9)
    finally:
        vsp.ClearVSPModel()

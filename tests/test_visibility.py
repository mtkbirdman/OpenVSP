"""Visibility integration and checkpoint contracts; opt-in native diagnostics."""
from pathlib import Path
import hashlib
import json
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from scipy.stats import qmc

from openvsppy.geometry import AnalysisVisibility as visibility

COLUMNS = ['Sample_ID', 'Polygon_ID', 'Point_ID', 'Azimuth', 'Elevation']
DOMAIN = [(-180, -90), (180, -90), (180, 90), (-180, 90)]


def boundaries(*rings):
    """Each argument is (sample ID, ordered ring)."""
    rows = []
    for polygon, (sample, ring) in enumerate(rings):
        rows.extend((sample, polygon, i, *xy) for i, xy in enumerate(ring))
    return pd.DataFrame(rows, columns=COLUMNS)


def samples(n):
    return pd.DataFrame({'Sample_ID': range(n), 'Status': 'COMPLETED'})


def integrate(b, s, **kwargs):
    return visibility.calc_visibility_area_fraction(b, s, azimuth_step=10, elevation_step=10, **kwargs)


def test_full_empty_and_weighted():
    b = boundaries((0, DOMAIN))
    a, e, f = integrate(b, samples(2))
    assert a.shape == (36,) and e.shape == (18,) and f.shape == (18, 36)
    assert (f == 50).all()
    assert (integrate(b, samples(2), weights=[1, 3])[2] == 25).all()
    assert (integrate(b, samples(1))[2] == 100).all()
    assert (integrate(boundaries(), samples(1))[2] == 0).all()
    assert (integrate(b, samples(2), weights=[1e308, 1e308])[2] == 50).all()


def test_winding_hole_island_overlap_and_order():
    hole = [(-40, -40), (-40, 40), (40, 40), (40, -40)]
    island = [(-10, -10), (10, -10), (10, 10), (-10, 10)]
    b = boundaries((0, DOMAIN), (0, hole), (0, island), (0, island))
    a, e, f = integrate(b.sample(frac=1, random_state=1), samples(1))
    x, y = np.meshgrid(a, e)
    expected = (np.abs(x) > 40) | (np.abs(y) > 40) | ((np.abs(x) < 10) & (np.abs(y) < 10))
    np.testing.assert_array_equal(f, expected * 100)
    # Reversing every ring leaves the non-zero rule unchanged.
    reverse = boundaries((0, DOMAIN[::-1]), (0, hole[::-1]), (0, island[::-1]))
    np.testing.assert_array_equal(integrate(reverse, samples(1))[2], f)


def test_seam_poles_and_independent_polygon_ids():
    west = [(-180, 60), (-150, 60), (-150, 90), (-180, 90)]
    east = [(150, 60), (180, 60), (180, 90), (150, 90)]
    b = boundaries((0, west), (0, east), (1, east))
    b.loc[b.Sample_ID == 1, 'Polygon_ID'] = 0
    a, e, f = integrate(b, samples(2))
    x, y = np.meshgrid(a, e)
    expected = ((x < -150) & (y > 60)) * 50 + ((x > 150) & (y > 60)) * 100
    np.testing.assert_array_equal(f, expected)


@pytest.mark.parametrize('normal,expected', [((-1, 0, 0), lambda x,y: abs(x)<90),
    ((0, 1, 0), lambda x,y: x>0), ((0, 0, 2), lambda x,y: y>0)])
def test_front_hemisphere(normal, expected):
    a, e, f = integrate(boundaries((0, DOMAIN)), samples(1), normal=normal)
    x, y = np.meshgrid(a, e)
    np.testing.assert_array_equal(f, 100 * expected(x, y))


@pytest.mark.parametrize('kwargs', [{'weights': [-1]}, {'weights': [0]}, {'weights': [1, 2]},
    {'weights': [np.nan]}, {'normal': [0,0,0]}, {'azimuth_range': (0,11)},
    {'elevation_range': (-100,90)}])
def test_invalid_integration_inputs(kwargs):
    with pytest.raises(ValueError):
        integrate(boundaries((0, DOMAIN)), samples(1), **kwargs)


def test_failed_and_incomplete_results():
    b = boundaries((0, DOMAIN))
    s = samples(2)
    s.loc[1, 'Status'] = 'FAILED'
    with pytest.raises(ValueError, match='completed'):
        integrate(b, s)
    s['Status'] = 'COMPLETED'
    s['Num_Polygons'] = [1, 1]
    with pytest.raises(ValueError, match='Incomplete'):
        integrate(b, s)
    with pytest.raises(ValueError, match='unknown'):
        integrate(boundaries((9, DOMAIN)), samples(1))
    with pytest.raises(ValueError, match='duplicate'):
        integrate(pd.concat([b,b]), samples(1))
    broken = b.drop(index=1)
    with pytest.raises(ValueError, match='sequence'):
        integrate(broken, samples(1))


class FakeVSP:
    SET_ALL = 0
    def GetNumSets(self): return 4
    def GetGeomSetAtIndex(self, index): return ['duct']
    def FindGeoms(self): return ['duct']
    def GetVSPVersion(self): return 'OpenVSP 3.50.5'


def test_checkpoint_resume_and_failure(tmp_path, monkeypatch):
    calls = []
    fail = [True]
    def fake(vsp, point, **kwargs):
        calls.append(point.tolist())
        if point[1] == 1 and fail[0]:
            raise RuntimeError('simulated failure')
        b = boundaries((0, DOMAIN)).drop(columns='Sample_ID') if point[1] == 0 else boundaries().drop(columns='Sample_ID')
        return b, {'Center': tuple(point), 'Poly_Visible': True,
                   'Num_Polygons': int(bool(len(b))), 'Visible_Solid_Angle': 0.,
                   'Visible_Solid_Angle_Fraction': 0.}
    monkeypatch.setattr(visibility, 'vsp_from_point_visibility', fake)
    args = dict(geom_set=3, checkpoint_dir=tmp_path, model_key='model-a', verbose=0)
    pts = [[0,0,0], [0,1,0], [0,2,0]]
    with pytest.raises(RuntimeError, match='Sample_ID 1'):
        visibility.vsp_from_points_visibility(FakeVSP(), pts, **args)
    assert json.loads((tmp_path/'sample_0001.json').read_text())['Status'] == 'FAILED'
    fail[0] = False
    b,s = visibility.vsp_from_points_visibility(FakeVSP(), pts, resume=True, **args)
    assert calls == [pts[0],pts[1],pts[1],pts[2]]
    assert s.Cached.tolist() == [True,False,False]
    assert (integrate(b,s)[2] == 100/3).all() or np.allclose(integrate(b,s)[2],100/3)
    b2,s2 = visibility.vsp_from_points_visibility(FakeVSP(), pts+[[0,3,0]], resume=True, **args)
    assert calls[-1] == [0,3,0] and len(calls) == 5
    assert s2.Cached.tolist() == [True,True,True,False]
    assert (tmp_path/'boundaries.csv').exists() and (tmp_path/'samples.csv').exists()
    with pytest.raises(ValueError, match='manifest'):
        visibility.vsp_from_points_visibility(FakeVSP(), pts, resume=True, **{**args,'model_key':'other'})
    with pytest.raises(ValueError, match='coordinates'):
        visibility.vsp_from_points_visibility(FakeVSP(), [[1,0,0]], resume=True, **args)
    with pytest.raises(ValueError, match='empty checkpoint'):
        visibility.vsp_from_points_visibility(FakeVSP(), pts, **args)
    # A missing ring must not be reused as a zero-area result.
    path = tmp_path/'sample_0000.json'
    bad = json.loads(path.read_text()); bad['Boundaries'] = []
    path.write_text(json.dumps(bad))
    with pytest.raises(ValueError, match='Inconsistent'):
        visibility.vsp_from_points_visibility(FakeVSP(), pts, resume=True, **args)


def test_invalid_points():
    for point in ([], [1,2,3], [[1,2,np.nan]], [[1,2]]):
        with pytest.raises(ValueError, match='points'):
            visibility.vsp_from_points_visibility(FakeVSP(), point)


def disk_points(n, length=2.999):
    uv = qmc.Sobol(d=2, scramble=True, seed=42).random_base2(int(np.log2(n)))
    r, theta = np.sqrt(uv[:,0]), 2*np.pi*uv[:,1]
    return np.column_stack([np.full(n,length), r*np.cos(theta), r*np.sin(theta)])


def exact_duct(az, el, length):
    a, b = np.deg2rad(np.meshgrid(az, el))
    front = np.cos(b)*np.cos(a)>1e-15
    s = np.full(a.shape,2.)
    s[front] = np.minimum(2., length*np.hypot(np.tan(a[front]),np.tan(b[front])/np.cos(a[front])))
    return 100*(2*np.arccos(s/2)-s*np.sqrt(4-s*s)/2)/np.pi


def metrics(actual, exact):
    error = actual-exact
    partial = (exact>0)&(exact<100)
    return np.sqrt(np.mean(error[partial]**2)), np.max(np.abs(error))


@pytest.mark.parametrize('n,rms_limit,max_limit', [(32,4,15),(64,2,8),(128,1.2,5),(256,.8,3.5)])
def test_ideal_duct_integration(n,rms_limit,max_limit):
    # Independent analytic point visibility polygons: map the aperture rim
    # to angular coordinates. No native computation, no raycasting engine.
    pts = disk_points(n)
    t = np.linspace(0,2*np.pi,721)[:-1]
    rings = []
    for i,(length,y,z) in enumerate(pts):
        dy,dz = np.cos(t)-y,np.sin(t)-z
        a = np.rad2deg(np.arctan2(dy,length))
        e = np.rad2deg(np.arctan2(dz,np.hypot(length,dy)))
        rings.append((i,np.column_stack([a,e])))
    a,e,f = visibility.calc_visibility_area_fraction(boundaries(*rings), samples(n),
        azimuth_range=(-40.5,40.5),elevation_range=(-40.5,40.5),azimuth_step=1,elevation_step=1)
    truth = exact_duct(a,e,2.999)
    rms,maximum = metrics(f,truth)
    # Confirm the polygon raster against direct geometric membership at all directions.
    aa,ee = np.deg2rad(np.meshgrid(a,e))
    dy = 2.999*np.tan(aa); dz = 2.999*np.tan(ee)/np.cos(aa)
    direct = np.mean([(y+dy)**2+(z+dz)**2<=1 for _,y,z in pts],axis=0)*100
    assert np.max(np.abs(f-direct)) <= 100/n+1e-10  # finite aperture rim discretization
    print(f'Ideal duct N={n}: RMS={rms:.4f} pt, max={maximum:.4f} pt')
    assert rms <= rms_limit and maximum <= max_limit
    if n==64:
        fig,ax = visibility.plot_visibility_area_contour(a,e,f,levels=[5,25,50,75,95])
        assert ax.collections[0].get_clim()==(0,100)
        plt.close(fig)


def test_plot_center_overlay_and_constant_grid(tmp_path):
    a,e,f = integrate(boundaries((0,DOMAIN)), samples(1))
    fig,ax=visibility.plot_visibility_area_contour(a,e,f,levels=[5,50],center_boundaries=boundaries((0,DOMAIN)))
    assert len(ax.lines)==1 and ax.get_xlim()==(-180,180) and ax.get_ylim()==(-90,90)
    fig.savefig(tmp_path/'visibility.png')
    assert (tmp_path/'visibility.png').stat().st_size>0
    plt.close(fig)


@pytest.mark.native_openvsp
@pytest.mark.slow
@pytest.mark.parametrize('model_name,n', [('StraightDuct',64), ('Nacelle',64), ('Engine',4)])
def test_native_multi_point(native_openvsp, isolated_model, native_workspace, model_name, n):
    """Native diagnostic, deliberately opt-in; convergence and time are reported."""
    vsp = native_openvsp
    source = Path(__file__).resolve().parents[1]/'examples/models/Visibility'/f'Visibility_{model_name}.vsp3'
    model = isolated_model(source)
    vsp.ClearVSPModel()
    vsp.ReadVSPFile(str(model)); vsp.Update()
    geom_set=vsp.GetSetIndex('Visibility')
    def state():
        ids=tuple(vsp.FindGeoms())
        return (ids, tuple(vsp.GetAllGeometryAnalysesIDVec()),
            tuple(vsp.GetStringAnalysisInput('GeometryAnalysis','CaseID')),
            vsp.GetNumResults('Point_Visibility'),
            tuple((gid,s,vsp.GetSetFlag(gid,s)) for gid in ids for s in range(vsp.GetNumSets())))
    original=state()
    points=disk_points(n,1.299 if model_name=='Nacelle' else 2.999)
    start=time.perf_counter()
    b,s=visibility.vsp_from_points_visibility(vsp,points,geom_set=geom_set,
        checkpoint_dir=native_workspace/'checkpoint',model_key=hashlib.sha256(model.read_bytes()).hexdigest())
    assert state()==original and len(s)==n and s.Status.eq('COMPLETED').all()
    print(f'{model_name}: total={time.perf_counter()-start:.3f}s, point times={s.Elapsed_s.describe().to_dict()}')
    previous=None
    for count in ([16,32,64] if n==64 else [n]):
        a,e,f=visibility.calc_visibility_area_fraction(b[b.Sample_ID<count],s.iloc[:count],normal=(-1,0,0),azimuth_step=1,elevation_step=1)
        if model_name=='StraightDuct':
            truth=exact_duct(a,e,2.999)
            rms,mx=metrics(f,truth)
            print(f'N={count}: analytic RMS={rms:.4f} pt max={mx:.4f} pt')
            if count==64:
                # Provisional gate includes native error; no empirical correction.
                assert rms<=2 and mx<=8
        if previous is not None:
            mask=((previous>0)&(previous<100))|((f>0)&(f<100))|(previous!=f)
            d=np.abs(f-previous)[mask]
            print(f'N={count}: convergence RMS/P95/max=', (np.sqrt(np.mean(d*d)),np.percentile(d,95),d.max()) if len(d) else (0,0,0))
        previous=f
    fig,_=visibility.plot_visibility_area_contour(a,e,f,levels=[5,10,25,50,75,90,95])
    fig.savefig(native_workspace/f'{model_name}_visibility.png'); plt.close(fig)

"""CRM extraction/math checks, without OCP, OpenVSP, GUI or original CAD."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
TOOLS=ROOT/'tools/crm_hs'; DATA=ROOT/'examples/models/CRM-HS/data'
sys.path.insert(0,str(TOOLS))
from extract_geometry import COMPONENTS, STEP_HASH, IGES_HASH, match_faces, normalize_airfoil, reconstructed_root, ROOT as ROOT_SECTIONS, sha256
from validate_geometry import statistics


def test_face_mapping_detects_reordering_and_mismatch():
    expected=np.array(json.loads((TOOLS/'face_signatures.json').read_text())['bbox_m'])
    order=np.random.default_rng(31).permutation(len(expected))
    np.testing.assert_array_equal(expected[order][match_faces(expected[order],expected)],expected)
    broken=expected.copy();broken[0,0]+=.01
    with pytest.raises(ValueError,match='mismatch'):match_faces(broken,expected)


def test_airfoil_coordinate_roundtrip_and_finite_te():
    theta=np.radians(6.5); c=7.; le=np.array([22.,3.,4.]);ec=np.array([np.cos(theta),0.,-np.sin(theta)]);en=np.array([-ec[2],0.,ec[0]])
    x=np.linspace(0,1,51); z=.07*np.sin(np.pi*x)+.002*x
    upper=le+c*(x[:,None]*ec+z[:,None]*en);lower=le+c*(x[:,None]*ec-z[:,None]*en)
    s=normalize_airfoil(upper[::-1],lower)
    assert s['twist_deg']==pytest.approx(6.5);assert s['chord_m']==pytest.approx(c);assert s['te_thickness_m']==pytest.approx(.028)
    for key,pts in [('upper',upper),('lower',lower)]:
        uv=np.array(s[key]);actual=np.array(s['le_m'])+s['chord_m']*(uv[:,0,None]*s['chord_axis']+uv[:,1,None]*s['normal_axis'])
        np.testing.assert_allclose(actual,pts,atol=1e-12)
    root=reconstructed_root(dict(s,source_faces=[8,15]),ROOT_SECTIONS[0])
    assert root['provenance']=='reconstructed';assert root['exposure']=='internal'
    assert root['twist_deg']==pytest.approx(ROOT_SECTIONS[0][4],abs=1e-5)


def test_half_section_and_general_fuse():
    from fit_fuselage import half_section, general_fuse
    a=np.linspace(-np.pi/2,np.pi/2,401);p=np.c_[3*np.cos(a),4+3*np.sin(a)]
    z,half,gap=half_section(p)
    assert z==pytest.approx(4);assert np.ptp(half[:,1])==pytest.approx(6)
    assert gap<1
    curve=general_fuse(6,6,[0,.828427,.828427,.828427,.828427])
    np.testing.assert_allclose(curve[[0,100,200]],[[0,3],[3,0],[0,-3]],atol=1e-10)
    assert np.max(abs(np.linalg.norm(curve,axis=1)-3))<.001


def test_area_weighted_statistics():
    s=statistics([0,2],[3,1]);assert s['rms']==pytest.approx(1);assert s['mean']==pytest.approx(.5);assert s['max']==2
    with pytest.raises(ValueError):statistics([np.nan])
    with pytest.raises(ValueError):statistics([-1.])


def test_real_extracted_dataset_contract():
    manifest=json.loads((DATA/'manifest.json').read_text()); a=json.loads((DATA/'aircraft.json').read_text())
    assert manifest['extraction_completed'] and manifest['status']=='PARTIAL' and manifest['schema_version']==3
    assert [x['sha256'] for x in manifest['inputs']]==[STEP_HASH,IGES_HASH]
    assert manifest['face_count']==manifest['iges_face_count']==61
    assert a['units']=='m' and a['configuration']=='WBNPH';assert a['reference']['Sref']==pytest.approx(383.6895552)
    assert a['reference']['bref']==pytest.approx(58.7629);assert 2*a['bbox_m'][4]>a['reference']['bref']
    for name in COMPONENTS:
        part=json.loads((DATA/(name+'.json')).read_text());assert part['component']==name
        sections=part['sections']
        assert len(sections)>=4
        if name!='nacelle':assert np.all(np.diff([s['station_m'] for s in sections])>0)
        for section in sections:
            assert section['source_faces'] and section['provenance'] in ('cad','reconstructed')
            if name in ('wing','horizontal_tail','pylon'):
                assert section['chord_m']>0
                for key in ('upper','lower'):assert np.isfinite(section[key]).all()
            if name in ('fuselage','nacelle'):
                assert 'skinning' in section
    with np.load(DATA/'reference_samples.npz') as samples:
        for name in COMPONENTS:
            p=samples[name+'_points'];w=samples[name+'_weights'];assert len(p)==len(w)==manifest['reference_sample_counts'][name]
            assert np.isfinite(p).all() and np.all(w>0)
            assert p.shape[1]==3


def test_nacelle_ring_coverage():
    part=json.loads((DATA/'nacelle.json').read_text());sections=part['sections']
    assert len(sections)==14 and all(s['type']=='CIRCLE' for s in sections)
    np.testing.assert_allclose(sections[0]['centre_m'],sections[-1]['centre_m'])
    for s in sections:
        assert s['circle_rms_m']<.005 and s['plane_max_m']<.006
        assert s['radius_m']>0
    assert part['axis_fit']['status']=='SCREEN_ONLY'


def test_sparse_design_and_independent_fitting_data():
    body=json.loads((DATA/'fuselage.json').read_text())['sections']
    assert len(body)==9 and sum(s['type']=='FILE_FUSE' for s in body)<len(body)/2
    fairing=json.loads((DATA/'fairing.json').read_text())['sections'];assert len(fairing)==5
    assert body[-1]['type']=='ELLIPSE' and body[-1]['height_m']==pytest.approx(1.230625,abs=1e-5)
    assert body[-1]['width_m']==pytest.approx(.001)
    barrel=[s for s in body if s['type']=='CIRCLE']
    assert len(barrel)==2
    assert all(s['width_m']==pytest.approx(6.1976) and s['skinning']['symmetry']=='ALL' for s in barrel)
    pylon=json.loads((DATA/'pylon.json').read_text())
    assert len(pylon['sections'])==6
    assert max(s['width_m'] for s in pylon['sections'])<.86
    assert len(pylon['source_curves'])==5
    with np.load(DATA/'fit_samples.npz') as fit,np.load(DATA/'reference_samples.npz') as ref:
        for k in ('fuselage','nacelle','pylon','fairing'):
            p=fit[k+'_points'];q=ref[k+'_points']
            assert len(p)>100 and np.isfinite(p).all()
            assert not any(tuple(r) in set(map(tuple,q)) for r in p[:20])


def test_section_area_closed_and_open():
    from validate_geometry import section_loop_areas, triangle_section
    t=np.linspace(0,2*np.pi,257);p=np.c_[np.zeros(len(t)),2*np.cos(t),2*np.sin(t)]
    segments=np.stack([p[:-1],p[1:]],axis=1)
    area=section_loop_areas(segments,[0,0,0],[1,0,0])
    assert area[0]==pytest.approx(4*np.pi,rel=.001)
    assert section_loop_areas(segments[:-1],[0,0,0],[1,0,0]) is None
    tri=np.array([[[-1.,0,0],[1,0,0],[1,1,0]]])
    cut=triangle_section(tri,np.zeros(3),np.array([1.,0,0]))
    assert cut.shape==(1,2,3)
    np.testing.assert_allclose(cut[:,:,0],0)


def test_pylon_file_airfoil_monotonic():
    part=json.loads((DATA/'pylon.json').read_text())
    for s in part['sections']:
        upper,lower=np.array(s['upper']),np.array(s['lower'])
        np.testing.assert_allclose(upper[:,0],lower[:,0])
        assert np.all(np.diff(upper[:,0])>0)
        assert np.all(upper[:,1]>=lower[:,1]-1e-6)


def test_file_fuse_quadrants_and_tail():
    from fit_fuselage import quadrant_ring
    t=np.linspace(-np.pi/2,np.pi/2,81);half=np.c_[2*np.cos(t)*(1+.15*np.sin(t)),3*np.sin(t)]
    half[[0,-1],0]=0
    r=quadrant_ring(half);assert r.shape==(64,2)
    np.testing.assert_allclose(r[[16,48],0],0,atol=1e-12)
    np.testing.assert_allclose(r, r[(32-np.arange(64))%64]*[-1,1],atol=1e-12)
    for key in ('fuselage','fairing'):
        for s in json.loads((DATA/(key+'.json')).read_text())['sections']:
            if s['type']=='FILE_FUSE':
                r=np.array(s['points_2d_m']);assert len(r)==64
                np.testing.assert_allclose(r,r[(32-np.arange(64))%64]*[-1,1],atol=1e-12)
                assert r[16,0]==pytest.approx(0) and r[48,0]==pytest.approx(0)


def test_angle_branch_and_stack_end_scale():
    from fit_nacelle import continuous_angles
    a=continuous_angles([-174.338,179.59,174.705,-179.222],180)
    np.testing.assert_allclose(a,[185.662,179.59,174.705,180.778])
    s=json.loads((DATA/'nacelle.json').read_text())['sections'];xyz=np.array([p['centre_m'] for p in s]);r=np.array([p['radius_m'] for p in s]);gap=np.sqrt(np.sum(np.diff(xyz,axis=0)**2,axis=1)+np.diff(r)**2)
    assert s[0]['native_scale_m']==pytest.approx(gap[0]);assert s[-1]['native_scale_m']==pytest.approx(gap[-1])
    for p in s:
        for side in p['skinning']['sides'].values():
            assert np.ptp(side['angle'])<180 and max(abs(np.array(side['angle'])))<=360
            assert np.all(np.array(side['strength'])>=0)


def test_fairing_reference_partition_and_pylon_provenance():
    from extract_geometry import GROUPS
    assert set(GROUPS['fairing'])=={10,21};assert not set(GROUPS['fairing'])&set(GROUPS['fuselage'])
    with np.load(DATA/'reference_samples.npz') as r:
        assert set(r['fairing_faces'])=={10,21}
        assert not set(r['fuselage_faces'])&{10,21}
        assert len(r['fairing_points'])+len(r['fuselage_points'])==5385
    p=json.loads((DATA/'pylon.json').read_text());assert any(s['station_m']==3.24 for s in p['sections'])
    for row in p['source_curves']:
        assert len(row['trimmed'])==len(row['trimmed_face_ids'])
        assert len(row['underlying'])==len(row['underlying_face_ids'])


def test_nacelle_cardinal_control_inverse():
    from fit_nacelle import native_controls
    from scipy.spatial.transform import Rotation
    # Source-equivalent radial, clockwise circumferential, axial basis.
    radial=np.array([[0,0,1],[0,1,0],[0,0,-1],[0,-1,0]],float)
    clockwise=np.array([[0,1,0],[0,0,-1],[0,-1,0],[0,0,1]],float)
    axial=np.tile([1.,0,0],(4,1));frame=Rotation.from_euler('XYZ',[1,2,3],degrees=True)
    for direction in (1,-1):
        t=direction*axial+np.array([.1,-.15,.05,-.1])[:,None]*radial+.07*clockwise
        v=native_controls(frame.apply(t),frame,2.,.5);a=np.radians(v['angle']);p=np.radians(np.array(v['slew'])*[1,1,-1,-1]);mag=np.asarray(v['strength'])/4
        reconstructed=(radial*np.sin(a)[:,None]+axial*(np.cos(a)*np.cos(p))[:,None]+clockwise*(np.cos(a)*np.sin(p))[:,None])*mag[:,None]
        np.testing.assert_allclose(reconstructed,t,atol=1e-12)

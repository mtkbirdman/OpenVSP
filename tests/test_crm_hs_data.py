"""CRM extraction/math checks, without OCP, OpenVSP, GUI or original CAD."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
TOOLS=ROOT/'tools/crm_hs'; DATA=ROOT/'examples/models/CRM-HS/data'
sys.path.insert(0,str(TOOLS))
from extract_geometry import COMPONENTS, STEP_HASH, IGES_HASH, match_faces, normalize_airfoil, radial_ring, reconstructed_root, ROOT as ROOT_SECTIONS, sha256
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


def test_half_ring_mirror_and_missing_sector():
    a=np.linspace(-np.pi/2,np.pi/2,401); p=np.column_stack((3*np.cos(a),4+3*np.sin(a)))
    s=radial_ring(p,centre=np.array([0.,4.]),half=True)
    assert s['width_m']==pytest.approx(6);assert s['height_m']==pytest.approx(6)
    np.testing.assert_allclose(s['centre_2d_m'],[0,4],atol=1e-12)
    assert radial_ring(p,centre=np.array([0.,4.]))['provenance']=='reconstructed'


def test_area_weighted_statistics():
    s=statistics([0,2],[3,1]);assert s['rms']==pytest.approx(1);assert s['mean']==pytest.approx(.5);assert s['max']==2
    with pytest.raises(ValueError):statistics([np.nan])
    with pytest.raises(ValueError):statistics([-1.])


def test_real_extracted_dataset_contract():
    manifest=json.loads((DATA/'manifest.json').read_text()); a=json.loads((DATA/'aircraft.json').read_text())
    assert manifest['extraction_completed'] and manifest['status']=='PARTIAL'
    assert [x['sha256'] for x in manifest['inputs']]==[STEP_HASH,IGES_HASH]
    assert manifest['face_count']==manifest['iges_face_count']==61
    assert a['units']=='m' and a['configuration']=='WBNPH';assert a['reference']['Sref']==pytest.approx(383.6895552)
    assert a['reference']['bref']==pytest.approx(58.7629);assert 2*a['bbox_m'][4]>a['reference']['bref']
    for name in COMPONENTS:
        part=json.loads((DATA/(name+'.json')).read_text());assert part['component']==name
        sections=part['sections'] if name!='nacelle' else part['outer']+part['inner']+part['lip']
        assert len(sections)>8
        if name!='nacelle':assert np.all(np.diff([s['station_m'] for s in sections])>0)
        for s in sections:
            assert s['source_faces'] and s['provenance'] in ('cad','reconstructed')
            if name in ('wing','horizontal_tail'):
                assert s['chord_m']>0 and s['te_thickness_m']>0
                for key in ('upper','lower'):assert np.isfinite(s[key]).all()
            else:assert np.isfinite(s['points_2d_m']).all()
    with np.load(DATA/'reference_samples.npz') as samples:
        for name in COMPONENTS:
            p=samples[name+'_points'];w=samples[name+'_weights'];assert len(p)==len(w)==manifest['reference_sample_counts'][name]
            assert np.isfinite(p).all() and np.all(w>0)
            assert p.shape[1]==3


def test_nacelle_ring_coverage():
    part=json.loads((DATA/'nacelle.json').read_text())
    for region in ('outer','inner','lip'):
        for s in part[region]:
            assert s['max_angular_gap_deg']<2.
            assert len(s['points_2d_m'])==160
            assert s['plane_max_m']<.006
    assert part['axis_fit']['status']=='NOT_VERIFIED'

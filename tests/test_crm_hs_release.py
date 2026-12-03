"""Contract and provenance checks for the published geometry."""
import json
from pathlib import Path
import sys
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[1]
CRM=ROOT/'examples/models/CRM-HS'; DATA=CRM/'data'
sys.path.insert(0,str(ROOT/'tools/crm_hs'))
from run_pipeline import input_fingerprint,replace_with_retry
from validate_geometry import body_projection_diagnostic


def load(p):return json.loads(p.read_text())


def test_body_projection_never_counts_hidden_or_unresolved_as_zero():
    result,best=body_projection_diagnostic([.01,.02,.03],[.005,.04,.06],['internal','exposed','unknown'],['exposed','internal','internal'],[1.,2.,3.])
    np.testing.assert_allclose(best[:2],[.005,.02]);assert np.isinf(best[2])
    assert result['unresolved_count']==1 and result['unresolved_area_fraction']==.5
    assert result['status']=='NOT_VERIFIED'


def test_status_atomic_retry(monkeypatch,tmp_path):
    source=tmp_path/'tmp';target=tmp_path/'json';source.write_text('new');target.write_text('old')
    original=Path.replace;calls=[]
    def flaky(p,dst):
        calls.append(p)
        if len(calls)<3:raise PermissionError('transient')
        return original(p,dst)
    monkeypatch.setattr(Path,'replace',flaky);monkeypatch.setattr('run_pipeline.time.sleep',lambda _:None)
    replace_with_retry(source,target);assert len(calls)==3 and target.read_text()=='new'


def test_fairing_finite_buried_ends_and_mirrored_profiles():
    d=load(DATA/'fairing.json');s=d['sections'];assert len(s)==15
    assert [r['station_m'] for r in s]==[21.7,22.2,23.,24.,25.,26.,28.,31.5,34.,36.5,38.,40.,40.9,41.6,42.16]
    assert d['start_cap']==d['end_cap']=='FLAT'
    for r in s:
        p=np.asarray(r['points_2d_m']);n=len(p);assert n==128 and r['type']=='FILE_FUSE'
        np.testing.assert_allclose(p,p[(n//2-np.arange(n))%n]*[-1,1],atol=1e-12)
        assert p[n//4,0]==pytest.approx(0.) and p[3*n//4,0]==pytest.approx(0.)
        y,z=p[0]+r['centre_2d_m'];assert y==pytest.approx(5.616956-z)
    for r in (s[0],s[-1]):
        assert np.max(np.linalg.norm(np.asarray(r['points_2d_m']),axis=1))==pytest.approx(3.0988-.06)

def test_released_model_and_evidence_hashes():
    from run_pipeline import sha256
    val=CRM/'validation'; m=load(val/'manifest.json')
    assert m['geometry_revision']=='v20261202.10' and m['release_status']=='RELEASED'
    assert m['formal_acceptance']=='NOT_VERIFIED' and m['aerodynamic_validation']=='NOT_RUN'
    assert sha256(CRM/'CRM-HS.vsp3')==m['model']['sha256']=='ae257de6cc6d8967b919da7902a737fe90fefea7cf6c399268f0057a16f80e6d'
    assert sha256(CRM/m['dense_model']['path'])==m['dense_model']['sha256']
    for rel,digest in m['files'].items():assert sha256(val/rel)==digest,rel
    eq=load(val/'tessellation/equal_tess_summary.json')
    assert eq['output_model_sha256']==m['model']['sha256'] and eq['input_model_sha256']==m['dense_model']['sha256']
    assert eq['status']=='PASS' and eq['requested_tess_w']==33
    assert not (CRM/'CRM-HS.polar').exists() and not (CRM/'CRM-HS.vspaero').exists()


def test_final_data_provenance_and_station_contract():
    from run_pipeline import sha256
    m=load(DATA/'manifest.json')
    for name,row in m['design_hashes'].items():assert sha256(DATA/name)==row['sha256'],name
    for rel,row in m['source_sections'].items():assert sha256(CRM/rel)==row['sha256'],rel
    assert m['design_stage']=='released_geometry' and m['geometry_revision']=='v20261202.10'
    p=load(DATA/'pylon.json')
    assert [s['station_m'] for s in p['sections']]==[3.1585,3.165,3.17,3.2,3.24,3.28,3.32,3.4,3.6,3.7,3.85,4.0,4.15,4.2,4.26,4.3,4.32,4.338,4.343,4.38,4.494]
    for key in ('pylon','wing'):
        for rel in load(DATA/(key+'.json'))['design_intent_source_cuts']:assert (CRM/rel).is_file()
    assert not (CRM/'design_intent').exists()


def test_final_native_evidence_and_known_limitations():
    val=CRM/'validation/geometry';summary=load(val/'new_pylon_holdout.json')
    assert summary['regions']['upper']['threshold_status']=='PASS'
    assert summary['regions']['lower']['over_max_count']==3
    assert summary['regions']['all']['threshold_status']=='FAIL'
    with np.load(val/'reference_grid.npz') as ref,np.load(val/'native_comparison.npz') as native:
        total=0
        for key in ('wing','horizontal_tail','fuselage','fairing','nacelle','pylon'):
            err=np.linalg.norm(ref[key+'_xyz']-native[key+'_native'],axis=-1)
            assert np.isfinite(err).all() and err.max()<1e-9
            total+=err.size
        assert total==69561

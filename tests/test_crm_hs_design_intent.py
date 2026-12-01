"""Deterministic intent application, no native search or silently changed seed."""
import json
import shutil
from pathlib import Path
import sys
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[1]
CRM=ROOT/'examples/models/CRM-HS'; DATA=CRM/'data'; INTENT=CRM/'design_intent'
sys.path.insert(0,str(ROOT/'tools/crm_hs'))
from apply_design_intent import materialize,content_hash
from run_pipeline import input_fingerprint,replace_with_retry
from validate_geometry import body_projection_diagnostic


def load(p):return json.loads(p.read_text())


def test_explicit_intent_preserves_seed_and_reference(tmp_path):
    original={p.name:content_hash(p) for p in DATA.iterdir()}
    a=tmp_path/'effective';b=tmp_path/'second';materialize(DATA,INTENT,a);materialize(DATA,INTENT,b)
    assert {p.name:content_hash(p) for p in DATA.iterdir()}==original
    assert input_fingerprint(a)==input_fingerprint(b)!=input_fingerprint(DATA)
    for name in ('wing.json','horizontal_tail.json','nacelle.json','pylon.json','reference_samples.npz','fit_samples.npz','aircraft.json'):
        assert content_hash(a/name)==original[name]
    assert load(a/'manifest.json')['design_stage']=='manual_design_intent'
    assert load(a/'design_intent_audit.json')['status']=='NOT_VERIFIED'
    with pytest.raises(ValueError,match='new output'):materialize(DATA,INTENT,a)


def test_crlf_seed_and_reject_changed_data(tmp_path):
    seed=tmp_path/'seed';shutil.copytree(DATA,seed)
    p=seed/'fuselage.json';p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n').replace(b'\n',b'\r\n'))
    materialize(seed,INTENT,tmp_path/'effective')
    p.write_bytes(p.read_bytes()+b' ')
    with pytest.raises(ValueError,match='Seed mismatch'):materialize(seed,INTENT,tmp_path/'bad')
    assert not (tmp_path/'bad').exists()


def test_body_terminal_intent_is_local():
    old=load(DATA/'fuselage.json')['sections'];new=load(INTENT/'fuselage.json')['sections']
    assert len(old)==len(new)==9 and old[:-2]==new[:-2]
    for a,b in zip(old[-2:],new[-2:]):
        for key in ('station_m','type','width_m','height_m','centre_2d_m','points_2d_m'):assert a[key]==b[key]
    assert new[-1]['skinning']['sides']['L']['slew'][1]==pytest.approx(-4.1696870538)
    assert new[-1]['skinning']['sides']['L']['strength'][1]==pytest.approx(1.071926455)


def test_fairing_finite_buried_ends_and_mirrored_profiles():
    d=load(INTENT/'fairing.json');s=d['sections'];assert len(s)==7
    assert [r['station_m'] for r in s]==[21.7,23.,25.,31.5,38.,40.,42.16]
    assert d['start_cap']==d['end_cap']=='FLAT'
    for r in (s[0],s[-1]):
        assert r['type']=='CIRCLE' and r['width_m']/2==pytest.approx(3.0988-.06)
    for r in s[1:-1]:
        p=np.asarray(r['points_2d_m']);n=len(p);assert n==96
        np.testing.assert_allclose(p,p[(n//2-np.arange(n))%n]*[-1,1],atol=1e-12)
        assert p[n//4,0]==pytest.approx(0.) and p[3*n//4,0]==pytest.approx(0.)
        assert r['section_proxy_max_m']<.015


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

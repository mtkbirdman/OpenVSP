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
    for name in ('horizontal_tail.json','reference_samples.npz','fit_samples.npz','aircraft.json'):
        assert content_hash(a/name)==original[name]
    assert content_hash(a/'wing.json')==content_hash(INTENT/'wing.json')!=original['wing.json']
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
    assert len(old)==9 and len(new)==16
    assert [r['station_m'] for r in new][5:12]==[10.,12.573,46.,49.,53.,57.,59.]
    for a,b in [(old[-1],new[-1])]:
        for key in ('station_m','type','width_m','height_m','centre_2d_m','points_2d_m'):assert a[key]==b[key]
    assert new[-1]['skinning']['sides']['L']['slew'][1]==pytest.approx(-4.1696870538)
    assert new[-1]['skinning']['sides']['L']['strength'][1]>0
    assert [s['station_m'] for s in new][-5:]==[59.,60.4,61.8,63.45,new[-1]['station_m']]

def test_fairing_finite_buried_ends_and_mirrored_profiles():
    d=load(INTENT/'fairing.json');s=d['sections'];assert len(s)==15
    assert [r['station_m'] for r in s]==[21.7,22.2,23.,24.,25.,26.,28.,31.5,34.,36.5,38.,40.,40.9,41.6,42.16]
    assert d['start_cap']==d['end_cap']=='FLAT'
    for r in s:
        p=np.asarray(r['points_2d_m']);n=len(p);assert n==128 and r['type']=='FILE_FUSE'
        np.testing.assert_allclose(p,p[(n//2-np.arange(n))%n]*[-1,1],atol=1e-12)
        assert p[n//4,0]==pytest.approx(0.) and p[3*n//4,0]==pytest.approx(0.)
        y,z=p[0]+r['centre_2d_m'];assert y==pytest.approx(5.616956-z)
    for r in (s[0],s[-1]):
        assert np.max(np.linalg.norm(np.asarray(r['points_2d_m']),axis=1))==pytest.approx(3.0988-.06)

def test_nacelle_intent_changes_only_first_interval_strengths():
    a=load(DATA/'nacelle.json')['sections'];b=load(INTENT/'nacelle.json')['sections']
    assert len(a)==len(b)==14 and a[2:]==b[2:]
    for i in (0,1):
        for k in ('centre_m','radius_m','rotation_deg','path_t'):assert a[i][k]==b[i][k]
        for side in ('L','R'):
            for k in ('angle','slew'):assert a[i]['skinning']['sides'][side][k]==b[i]['skinning']['sides'][side][k]
    assert a[1]['skinning']['sides']['R']==b[1]['skinning']['sides']['R']
    assert all(np.asarray(b[0]['skinning']['sides']['L']['strength'])<np.asarray(a[0]['skinning']['sides']['L']['strength']))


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


def test_pylon_intent_is_explicit_and_blend_unaccepted():
    a=load(DATA/'pylon.json');b=load(INTENT/'pylon.json')
    assert len(a['sections'])==6 and len(b['sections'])==21
    assert [s['station_m'] for s in b['sections']]==[3.1585,3.165,3.17,3.2,3.24,3.28,3.32,3.4,3.6,3.7,3.85,4.0,4.15,4.2,4.26,4.3,4.32,4.338,4.343,4.38,4.494]
    assert next(s for s in b['sections'] if s['station_m']==3.7)['le_m'][0]>a['sections'][3]['le_m'][0]
    for path in b['design_intent_source_cuts']:assert (CRM/path).is_file()
    assert load(INTENT/'manifest.json')['status']=='NOT_VERIFIED'


def test_v6_cockpit_and_pylon_terminal_choices():
    body=load(INTENT/'fuselage.json')['sections']
    cockpit=next(s for s in body if s['station_m']==4.05)
    assert cockpit['type']=='FILE_FUSE' and cockpit['source_faces']==[5,11,16,61]
    p=load(INTENT/'pylon.json')['sections']
    assert p[-2]['station_m']==4.38 and p[-2]['chord_m']==p[-1]['chord_m']
    assert p[-1]['chord_m']<next(s for s in p if s['station_m']==4.3)['chord_m']
    assert load(INTENT/'manifest.json')['revision']=='v20261202.10'


def test_pylon_terminal_cap_and_driver_limits():
    sys.path.insert(0,str(ROOT/'tools/crm_hs/research'))
    from review_wing import flat_cap
    w=np.linspace(0,4,131);rib=np.c_[np.cos(w*np.pi/2),np.sin(w*np.pi/2),np.zeros(len(w))]
    g=flat_cap(rib,[0.,.25,1.]);np.testing.assert_allclose(g[0],(rib+rib[::-1])/2,atol=1e-14)
    np.testing.assert_allclose(g[-1],rib,atol=1e-14)
    np.testing.assert_allclose(flat_cap(rib,[0.,1.],False),g[[2,0]],atol=1e-14)
    p=load(INTENT/'pylon.json')['sections'];assert p[0]['station_m']==3.1585 and .07<p[0]['chord_m']<.09
    d=np.diff([s['le_m'] for s in p],axis=0)
    assert max(abs(np.degrees(np.arctan2(d[:,0],np.hypot(d[:,1],d[:,2])))))<89
    assert p[-1]['station_m']==4.494


def test_p20_retains_p14_intermediate_physical_ribs():
    prior=load(CRM/'validation/offline_skinning_v20261202.6/candidates/P14_upper_transition.json')['sections']
    current=load(CRM/'validation/offline_skinning_v20261202.9/previous_intent/pylon.json')['sections']
    by_station={s['station_m']:s for s in current}
    for old in prior[:-1]:
        new=by_station[old['station_m']]
        for key in ('station_m','le_m','chord_m','twist_deg','upper','lower'):
            assert old[key]==new[key]
    for key in ('chord_m','twist_deg','upper','lower'):
        assert prior[-1][key]==current[-1][key]
    np.testing.assert_allclose(np.array(current[-1]['le_m'])-prior[-1]['le_m'],[0.,.04,0.],atol=1e-12)


def test_v8_changes_only_reviewed_components():
    v8=CRM/'validation/offline_skinning_v20261202.9/previous_intent'
    evidence=CRM/'validation/offline_skinning_v20261202.8';old=evidence/'previous_intent'
    for name in ('fairing.json','nacelle.json'):
        assert content_hash(v8/name)==content_hash(old/name)
    assert load(v8/'fuselage.json')==load(evidence/'candidates/B12_rear604_base.json')
    assert load(v8/'pylon.json')==load(evidence/'candidates/P26_upper434.json')
    for k in ('fuselage','pylon'):
        old_sections=load(old/(k+'.json'))['sections'];new_sections={s['station_m']:s for s in load(v8/(k+'.json'))['sections']}
        for sec in old_sections:
            new=new_sections[sec['station_m']]
            if k=='pylon':assert new==sec
            else:assert {a:b for a,b in new.items() if a!='skinning'}=={a:b for a,b in sec.items() if a!='skinning'}
    result=load(evidence/'reclassification.json')
    assert all(all(v) for v in result['sampled_shell_closed'].values())
    assert sum(v['reverse_regions']['unknown']['count'] for v in result['components'].values())==0


def test_v9_reviewed_wing_and_pylon_locality():
    old=CRM/'validation/offline_skinning_v20261202.9/previous_intent'
    for name in ('fuselage','fairing','nacelle'):
        assert content_hash(INTENT/(name+'.json'))==content_hash(old/(name+'.json'))
    w=load(INTENT/'wing.json');base=load(DATA/'wing.json')
    assert len(w['sections'])==28 and w['nominal_semispan_m']==base['nominal_semispan_m']
    changed={3.03,3.06,29.42};before={s['station_m']:s for s in base['sections']}
    assert set(before)-{3.07}=={s['station_m'] for s in w['sections']}-changed
    for sec in w['sections']:
        if sec['station_m'] not in changed:assert sec==before[sec['station_m']]
    assert len(next(s for s in w['sections'] if s['station_m']==3.03)['upper'])==201
    sys.path.insert(0,str(ROOT/"tools/crm_hs/research"))
    from wing_round import cap_factor
    assert cap_factor(w)==pytest.approx(1.5519251163109131)
    for key,changed,removed in [('pylon',{3.32,3.4,4.2,4.335,4.36},{4.34})]:
        before={s['station_m']:s for s in load(old/(key+'.json'))['sections']}
        after={s['station_m']:s for s in load(CRM/'validation/offline_skinning_v20261202.10/previous_intent'/(key+'.json'))['sections']}
        assert set(after)-set(before)==changed-{3.4} and set(before)-set(after)==removed
        for z in set(after)&set(before)-changed:assert {k:v for k,v in after[z].items() if k!='blend_seed'}=={k:v for k,v in before[z].items() if k!='blend_seed'}
    for key in ('wing','pylon'):
        for path in load(INTENT/(key+'.json'))['design_intent_source_cuts']:assert (CRM/path).is_file()


def test_v10_p28_locality_and_source_cuts():
    evidence=CRM/'validation/offline_skinning_v20261202.10'
    prior=evidence/'previous_intent'
    for name in ('wing','fuselage','fairing','nacelle'):
        assert content_hash(INTENT/(name+'.json'))==content_hash(prior/(name+'.json'))
    before={s['station_m']:s for s in load(prior/'pylon.json')['sections']}
    after={s['station_m']:s for s in load(INTENT/'pylon.json')['sections']}
    assert set(before)-set(after)=={4.25,4.335,4.36}
    assert set(after)-set(before)=={4.26,4.32,4.338,4.343}
    for z in before.keys() & after.keys(): assert before[z]==after[z]
    for z in after.keys()-before.keys():
        cut=load(evidence/'cad_sections'/f'{z}.json')['section']
        for key in ('station_m','le_m','chord_m','twist_deg','upper','lower'):
            assert cut[key]==after[z][key]
    assert list(after.values())==load(evidence/'candidates/P28_research.json')['sections']

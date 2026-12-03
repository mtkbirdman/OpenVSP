"""Offline B4 design/reference contract; native execution is a separate CLI."""
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'tools/crm_hs/vertical_tail'))
import contract as vt
import verify_native as verify
from independent_reference import ribs, parallel_edges


def test_frozen_b4_design_and_reference():
    d, p, u, w, xyz = vt.load_inputs()
    assert d['candidate_id'] == 'B4_refined'
    assert d['status'] == 'RESEARCH_ONLY_NATIVE_UNVERIFIED'
    assert d['stations'] == [7.858433183, 8.638553921, 9.072999999999999, 18.420684701848987]
    assert len(d['blends']) == 1 and d['blends'][0][0] == 1
    assert d['blends'][0][3:] == [1.1669203464263025, .9525459727383871]
    assert d['tip_cap']['CapUMaxLength'] == .498667714927624
    assert d['tip_cap']['CapUMaxSweepFlag'] == 1
    assert len(p['upper']) > 2 and len(p['lower']) > 2
    assert xyz.shape == (253, 405, 3)
    assert np.max(np.linalg.norm(xyz[:, 0] - xyz[:, -1], axis=-1)) == 0
    np.testing.assert_allclose(xyz[u <= .2, :, 2], d['stations'][0], atol=1e-12, rtol=0)
    assert np.max(xyz[u >= .8, :, 2]) == pytest.approx(18.486544239019647, abs=1e-12)
    # The derived model is optional until the native integration gate passes.
    model = vt.CRM/'CRM-HS-VT.vsp3'
    publication = vt.CRM/'validation/integration/manifest.json'
    assert model.exists() == publication.exists()
    if model.exists():
        record = vt.read(publication)
        assert record['release_status'] == 'RELEASED'
        assert record['formal_geometry_acceptance'] == 'FAILED'
        assert record['model_sha256'] == vt.digest(model)
        assert record['integration_status'] == 'PASSED'
        for name, sha in record['files'].items():
            assert vt.digest(publication.parent/name) == sha


def test_ribs_and_native_inputs_preserve_design():
    d, p, *_ = vt.load_inputs()
    r = np.asarray(ribs())
    assert r.shape == (9, 5)
    assert r[r[:, 4] == 1, 0].tolist() == [1.02, 1.25, 1.5, 1.75, 1.98]
    sections = verify.wing_data(d, p)['sections']
    np.testing.assert_array_equal([s['le_m'] for s in sections], np.c_[d['le'], np.zeros(4)])
    assert all(s['upper'] == p['upper'] and s['lower'] == p['lower'] and s['twist_deg'] == 0 for s in sections)


def test_parallel_edges_use_native_le_station_without_changing_design():
    d, *_ = vt.load_inputs()
    original_te = np.array(d['te'])
    le, te = parallel_edges(d)
    assert original_te[1, 1] != le[1, 1]
    np.testing.assert_array_equal(te[:, 1], le[:, 1])
    np.testing.assert_array_equal(te[:, 0], original_te[:, 0])
    np.testing.assert_array_equal(d['te'], original_te)
    r = np.asarray(ribs())
    fraction = np.array([.02, .25, .5, .75, .98])
    expected_z = le[1, 1] + fraction * (le[2, 1] - le[1, 1])
    np.testing.assert_array_equal(r[r[:, 4] == 1, 2], expected_z)


def test_parallel_edges_reject_nonparallel_input():
    d, *_ = vt.load_inputs()
    d['te'][1][1] += 1e-5
    with pytest.raises(ValueError, match='parallel B4 sections'):
        parallel_edges(d)


def test_uv_metrics_localize_failure_and_include_boundaries():
    u = np.linspace(0, 1, 11); w = np.linspace(0, 1, 3)
    reference = np.zeros((len(u), len(w), 3))
    actual = reference.copy()
    actual[5, 1, 2] = 2*vt.TOL
    result = vt.metrics(actual, reference, u, w)
    assert not result['passed'] and not result['regions']['blend']['passed']
    assert result['regions']['tip_cap']['passed']
    assert result['regions']['all']['max_uv'] == [.5, .5]
    assert result['regions']['all']['delta_at_max_m'] == [0., 0., 2*vt.TOL]
    assert vt.metrics(reference, reference, u, w)['passed']
    actual[5, 1, 2] = vt.TOL
    assert vt.metrics(actual, reference, u, w)['passed']
    actual[5, 1, 2] = np.nan
    with pytest.raises(ValueError, match='Nonfinite'):
        vt.metrics(actual, reference, u, w)
    with pytest.raises(ValueError, match='reference UV grid'):
        vt.metrics(reference[:-1], reference, u, w)


def test_measure_preserves_vectorized_uv_order():
    def comp(gid, surf, u, w):
        assert gid == 'test' and surf == 0
        return [SimpleNamespace(x=lambda a=a:a, y=lambda b=b:b, z=lambda a=a,b=b:a+b)
                for a, b in zip(u, w)]
    u = np.linspace(0, 1, 73); w = np.linspace(0, 1, 83)
    a = verify.measure(SimpleNamespace(CompVecPnt01=comp), 'test', u, w)
    uu, ww = np.meshgrid(u, w, indexing='ij')
    np.testing.assert_array_equal(a, np.stack([uu, ww, uu+ww], axis=-1))


def test_blend_settings_two_active_modes_and_strengths():
    d, *_ = vt.load_inputs()
    fake = SimpleNamespace(GetXSecSurf=lambda *_:'surf', GetNumXSec=lambda *_:4,
                           GetXSec=lambda _, i:i, GetXSecParm=lambda i, k:(i,k),
                           BLEND_FREE=0, BLEND_MATCH_IN_LE_TRAP=1, BLEND_MATCH_OUT_LE_TRAP=2)
    values = dict(verify.blend_settings(fake, 'gid', d))
    assert {k:v for k,v in values.items() if k[1].endswith('Mode') and v != 0} == {(1,'OutLEMode'):1,(2,'InLEMode'):2}
    assert {k:v for k,v in values.items() if k[1].endswith('Strength')} == {(1,'OutLEStrength'):d['blends'][0][3],(2,'InLEStrength'):d['blends'][0][4]}


def test_native_error_report_retains_stage(tmp_path, monkeypatch):
    def fail():
        raise RuntimeError('simulated preflight failure')
    monkeypatch.setattr(verify, 'load_inputs', fail)
    out = tmp_path/'test'
    result = verify.run(out)
    assert result['status'] == 'ERROR'
    assert result['stages']['preflight']['status'] == 'ERROR'
    assert vt.read(out/'native_equivalence.json')['error'] == 'simulated preflight failure'
    assert not (out/'Vertical_Tail_B4_candidate.vsp3').exists()
    with pytest.raises(FileExistsError):
        verify.run(out)


@pytest.mark.parametrize('mismatch', [False, True])
def test_native_report_save_reload_flow_with_mock_api(tmp_path, monkeypatch, mismatch):
    """Exercise report orchestration, not the OpenVSP implementation."""
    d, p, *_ = vt.load_inputs()
    u = np.linspace(0, 1, 11); w = np.linspace(0, 1, 3)
    reference = np.zeros((len(u), len(w), 3))
    before = reference.copy()
    if mismatch:
        before[5, 1, 2] = 2*vt.TOL
    after = before.copy()
    fake = SimpleNamespace(SET_ALL=0, GetVSPVersion=lambda:'OpenVSP 3.50.5 (mock)',
                           ClearVSPModel=lambda:None, Update=lambda:None,
                           FindGeoms=lambda:['reloaded'], ReadVSPFile=lambda _:None,
                           WriteVSPFile=lambda path, _:Path(path).write_text('mock model'))
    builder = SimpleNamespace(build_wing=lambda *_args, **_kw:'built', set_checked=lambda *_:None,
                              native_api=lambda:fake)
    monkeypatch.setitem(sys.modules, 'build_model', builder)
    monkeypatch.setattr(verify, 'load_inputs', lambda:(d, p, u, w, reference))
    monkeypatch.setattr(verify, 'geom_settings', lambda *_:[])
    monkeypatch.setattr(verify, 'blend_settings', lambda *_:[])
    monkeypatch.setattr(verify, 'validate_parameters', lambda *_:[{'passed':True}])
    monkeypatch.setattr(verify, 'measure', lambda _, gid, *_uv:before if gid=='built' else after)
    out = tmp_path/'run'
    result = verify.run(out)
    assert result['status'] == ('FAILED' if mismatch else 'PASSED')
    assert result['before_save']['passed'] == (not mismatch)
    assert result['after_reload']['passed'] == (not mismatch)
    assert result['serialization']['passed'] and result['base_unchanged']
    assert (out/'native_before.npz').is_file() and (out/'Vertical_Tail_B4_candidate.vsp3').is_file()
    with np.load(out/'native_samples.npz') as arrays:
        np.testing.assert_array_equal(arrays['before'], before)
        np.testing.assert_array_equal(arrays['after'], after)
    assert vt.read(out/'native_equivalence.json')['status'] == result['status']

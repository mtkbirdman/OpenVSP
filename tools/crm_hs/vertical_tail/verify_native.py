"""Generate and check the isolated frozen ONERA B4 tail in OpenVSP 3.50.5."""
from __future__ import annotations
import argparse
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np
from contract import ROOT, CRM, DATA, BASE_HASH, TOL, digest, load_inputs, metrics, write


def measure(vsp, gid, u, w):
    uu, ww = np.meshgrid(u, w, indexing='ij')
    uv, wv = uu.ravel(), ww.ravel()
    rows = []
    for start in range(0, len(uv), 4096):
        points = vsp.CompVecPnt01(gid, 0, uv[start:start+4096].tolist(), wv[start:start+4096].tolist())
        rows.extend((p.x(), p.y(), p.z()) for p in points)
    xyz = np.asarray(rows).reshape(len(u), len(w), 3)
    if not np.isfinite(xyz).all():
        raise RuntimeError('Nonfinite native coordinates')
    return xyz


def wing_data(design, profile):
    # Span is local +Y; global +Z after rotation. The shared builder's pylon
    # branch supplies only flat caps, not build_pylon's transform/symmetry.
    return {'sections': [{'le_m': [l[0], l[1], 0.], 'chord_m': t[0]-l[0],
                          'twist_deg': 0., 'upper': profile['upper'], 'lower': profile['lower']}
                         for l, t in zip(design['le'], design['te'])],
            'cap_extension_m': design['tip_cap']['length_input_m']}


def geom_settings(vsp, gid, d):
    cap = d['tip_cap']
    spec = [('X_Rel_Location', 'XForm', d['le'][0][0]),
            ('Y_Rel_Location', 'XForm', 0.), ('Z_Rel_Location', 'XForm', d['stations'][0]),
            ('X_Rel_Rotation', 'XForm', 90.), ('Y_Rel_Rotation', 'XForm', 0.),
            ('Z_Rel_Rotation', 'XForm', 0.), ('Sym_Planar_Flag', 'Sym', 0),
            ('CapUMinOption', 'EndCap', vsp.FLAT_END_CAP), ('CapUMinSweepFlag', 'EndCap', 0),
            ('CapUMaxOption', 'EndCap', vsp.ROUND_END_CAP),
            ('CapUMaxLength', 'EndCap', cap['CapUMaxLength']),
            ('CapUMaxOffset', 'EndCap', cap['CapUMaxOffset']),
            ('CapUMaxStrength', 'EndCap', cap['CapUMaxStrength']),
            ('CapUMaxSweepFlag', 'EndCap', cap['CapUMaxSweepFlag'])]
    return [(vsp.GetParm(gid, k, g), value) for k, g, value in spec]


def blend_settings(vsp, gid, d):
    surf = vsp.GetXSecSurf(gid, 0)
    if vsp.GetNumXSec(surf) != 4:
        raise RuntimeError('Expected four design sections')
    spec = []
    for i in range(4):
        xid = vsp.GetXSec(surf, i)
        for mode in ('InLEMode', 'OutLEMode', 'InTEMode', 'OutTEMode'):
            value = vsp.BLEND_FREE
            if i == 1 and mode == 'OutLEMode':
                value = vsp.BLEND_MATCH_IN_LE_TRAP
            if i == 2 and mode == 'InLEMode':
                value = vsp.BLEND_MATCH_OUT_LE_TRAP
            spec.append((vsp.GetXSecParm(xid, mode), value))
        if i == 1:
            spec.append((vsp.GetXSecParm(xid, 'OutLEStrength'), d['blends'][0][3]))
        if i == 2:
            spec.append((vsp.GetXSecParm(xid, 'InLEStrength'), d['blends'][0][4]))
    return spec


def validate_parameters(vsp, gid, d, profile):
    """Check active parameters again after the final update and serialization."""
    if vsp.GetGeomName(gid) != 'Vertical Tail' or vsp.GetNumMainSurfs(gid) != 1 or vsp.GetTotalNumSurfs(gid) != 1:
        raise RuntimeError('Unexpected vertical-tail name or surface count')
    surf = vsp.GetXSecSurf(gid, 0)
    assignments = geom_settings(vsp, gid, d) + blend_settings(vsp, gid, d)
    for k, v in [('RelativeTwistFlag', 0), ('RelativeDihedralFlag', 0),
                 ('RotateAirfoilMatchDideralFlag', 0), ('CorrectAirfoilthicknessFlag', 0),
                 ('TwistAllInXZPlaneFlag', 1)]:
        assignments.append((vsp.GetParm(gid, k, 'WingGeom'), v))
    sections = wing_data(d, profile)['sections']
    for i, s in enumerate(sections):
        xid = vsp.GetXSec(surf, i)
        if vsp.GetXSecShape(xid) != vsp.XS_FILE_AIRFOIL:
            raise RuntimeError(f'Unexpected XSec shape at {i}')
        target = [('Twist', 0.), ('Twist_Location', 0.), ('RotateMatchDideralFlag', 0),
                  ('TE_Close_Type', vsp.CLOSE_NONE)]
        if i:
            prev = sections[i-1]
            dx, dy, dz = np.asarray(s['le_m']) - prev['le_m']
            span = np.hypot(dy, dz)
            target += [('Span', span), ('Root_Chord', prev['chord_m']), ('Tip_Chord', s['chord_m']),
                       ('Sweep_Location', 0.), ('Sweep', np.degrees(np.arctan2(dx, span))), ('Dihedral', 0.)]
        assignments.extend((vsp.GetXSecParm(xid, k), v) for k, v in target)
    rows = []
    for pid, expected in assignments:
        if not pid or not vsp.ValidParm(pid):
            raise RuntimeError(f'Missing active parameter: expected {expected}')
        actual = float(vsp.GetParmVal(pid))
        if not np.isfinite(actual):
            raise RuntimeError(f'Nonfinite active parameter: {vsp.GetParmName(pid)}')
        rows.append({'name': vsp.GetParmName(pid), 'id': pid, 'expected': float(expected),
                     'actual': actual, 'passed': bool(np.isclose(actual, expected, rtol=1e-10, atol=1e-10))})
    return rows


def run(out):
    """Save progress before native calls so a crash is distinguishable from FAIL."""
    out = Path(out).resolve()
    if out.is_relative_to(ROOT.resolve()):
        raise ValueError('Use a new output directory outside the repository')
    out.mkdir(parents=True, exist_ok=False)
    report_path = out / 'native_equivalence.json'
    report = {'status': 'RUNNING', 'scope': 'isolated B4 fixed-UV equivalence',
              'formal_geometry_acceptance': 'NOT_VERIFIED', 'integration': 'NOT_RUN',
              'aerodynamics': 'NOT_RUN', 'max_tolerance_m': TOL, 'stages': {}}
    start = time.perf_counter()

    def record():
        write(report_path, report)

    def stage(name, fn):
        row = report['stages'][name] = {'status': 'RUNNING'}
        record()
        print(f'[START] {name}', flush=True)
        t = time.perf_counter()
        try:
            result = fn()
        except Exception:
            row.update(status='ERROR', elapsed_s=time.perf_counter()-t)
            record()
            raise
        row.update(status='COMPLETED', elapsed_s=time.perf_counter()-t)
        record()
        print(f'[END] {name} {row["elapsed_s"]:.3f}s', flush=True)
        return result

    cwd = Path.cwd()
    try:
        d, profile, u, w, expected = stage('preflight', load_inputs)
        report.update(candidate_id=d['candidate_id'], base_sha256=BASE_HASH,
                      reference_sha256=digest(DATA/'native_reference.npz'),
                      design_sha256=digest(DATA/'design_candidate.json'),
                      profile_sha256=digest(DATA/'profile.json'), reference_points=len(u)*len(w))
        record()
        os.chdir(out)
        sys.path.insert(0, str(ROOT/'tools/crm_hs'))
        sys.path.insert(0, str(ROOT/'src'))
        from build_model import build_wing, set_checked, native_api
        vsp = stage('load_api', native_api)
        report['native_version'] = str(vsp.GetVSPVersion())
        record()

        def build():
            vsp.ClearVSPModel()
            gid = build_wing(vsp, wing_data(d, profile), 'Vertical Tail', pylon=True)
            set_checked(vsp, geom_settings(vsp, gid, d), gid)
            set_checked(vsp, blend_settings(vsp, gid, d), gid)
            vsp.Update()
            return gid

        gid = stage('build', build)
        model = out/'Vertical_Tail_B4_candidate.vsp3'
        def check(gid, key):
            rows = validate_parameters(vsp, gid, d, profile)
            report[key] = rows
            record()
            if not all(r['passed'] for r in rows):
                raise RuntimeError(f'Active parameter mismatch: {key}')
        stage('check_before', lambda: check(gid, 'parameters_before'))
        before = stage('measure_before', lambda: measure(vsp, gid, u, w))
        np.savez_compressed(out/'native_before.npz', u=u, w=w, xyz=before)
        report['before_save'] = metrics(before, expected, u, w)
        record()
        stage('save', lambda: vsp.WriteVSPFile(str(model), vsp.SET_ALL))
        if not model.is_file() or model.stat().st_size == 0:
            raise RuntimeError('Candidate VSP3 was not written')
        report['candidate_sha256'] = digest(model)
        record()

        def reload():
            vsp.ClearVSPModel()
            vsp.ReadVSPFile(str(model))
            vsp.Update()
            ids = vsp.FindGeoms()
            if len(ids) != 1:
                raise RuntimeError('Expected one reloaded Geom')
            return ids[0]

        gid = stage('reload', reload)
        stage('check_after', lambda: check(gid, 'parameters_after'))
        after = stage('measure_after', lambda: measure(vsp, gid, u, w))
        np.savez_compressed(out/'native_samples.npz', u=u, w=w, before=before, after=after)
        report['after_reload'] = metrics(after, expected, u, w)
        report['serialization'] = metrics(after, before, u, w)
        report['native_tip_max_z_m'] = {k: float(a[u >= .8, :, 2].max()) for k, a in [('before', before), ('after', after)]}
        if digest(CRM/'CRM-HS.vsp3') != BASE_HASH:
            raise RuntimeError('Base model changed during verification')
        report['base_unchanged'] = True
        report['status'] = 'PASSED' if all(report[k]['passed'] for k in ('before_save', 'after_reload', 'serialization')) else 'FAILED'
    except Exception as exc:
        report.update(status='ERROR', error=str(exc), traceback=traceback.format_exc())
        traceback.print_exc()
    finally:
        os.chdir(cwd)
        report['elapsed_s'] = time.perf_counter()-start
        record()
    print(f'Native equivalence: {report["status"]}; {report_path}', flush=True)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    report = run(args.output)
    return {'PASSED': 0, 'FAILED': 1, 'ERROR': 2}[report['status']]


if __name__ == '__main__':
    sys.exit(main())

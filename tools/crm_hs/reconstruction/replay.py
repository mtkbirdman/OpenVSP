"""Reproduce the recorded independent CRM surface samples with OpenVSP 3.50.5 libraries."""
from pathlib import Path
import argparse
import json
import tempfile
import numpy as np
import offline_skinning as body
from body_skinning import eval_data
from wing_skinning import compile_airfoil, ribs, linear_skin, flat_cap
from wing_round import evaluate, compile_cap

ROOT = Path(__file__).resolve().parents[3] / 'examples/models/CRM-HS'
KEYS = ('wing', 'horizontal_tail', 'fuselage', 'fairing', 'nacelle', 'pylon')


def surface(data, key, u, w, airfoil_exe, cap_exe):
    """Normalized native U; W in [0,4]. Body cap interiors excluded."""
    n = len(data['sections']) - 1
    if key in ('wing', 'horizontal_tail'):
        return evaluate(data, u*(n+2), w, airfoil_exe, cap_exe)
    if key == 'pylon':
        r, _ = ribs(data, w, airfoil_exe)
        t = u*(n+2)
        g = np.empty((len(u), len(w), 3))
        left = t < 1
        right = t > n+1
        middle = ~(left | right)
        if left.any():
            g[left] = flat_cap(r[0], t[left])
        if right.any():
            g[right] = flat_cap(r[-1], t[right]-n-1, False)
        if middle.any():
            g[middle] = linear_skin(r, t[middle]-1)
        return g
    start = int(data.get('start_cap') == 'FLAT')
    end = int(data.get('end_cap') == 'FLAT')
    return eval_data(data, u*(n+start+end)-start, w)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--openvsp-source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--compiler', default='g++')
    p.add_argument('--data', type=Path, default=ROOT/'data')
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=False)
    reference = ROOT/'validation/geometry/reference_grid.npz'
    rows = {}
    with tempfile.TemporaryDirectory(prefix='crm_replay_') as folder, np.load(reference) as ref:
        work = Path(folder)
        body.SECTION_EXE = body.compile_section(a.openvsp_source, work, a.compiler)
        airfoil = compile_airfoil(work, a.compiler)
        cap = compile_cap(work, a.compiler)
        arrays = {}
        for key in KEYS:
            data = json.loads((a.data/(key+'.json')).read_text(encoding='utf-8'))
            u = ref[key+'_u']; w = 4*ref[key+'_w']
            actual = surface(data, key, u, w, airfoil, cap)
            distance = np.linalg.norm(actual-ref[key+'_xyz'], axis=-1)
            if not np.isfinite(distance).all():
                raise RuntimeError(f'{key}: invalid reconstruction')
            rows[key] = {'count': int(distance.size), 'max_m': float(distance.max()),
                         'status': 'PASS' if distance.max() <= 1e-9 else 'FAIL'}
            arrays[key+'_xyz'] = actual
            print(key, rows[key], flush=True)
        np.savez_compressed(a.output/'coordinates.npz', **arrays)
    (a.output/'comparison.json').write_text(json.dumps(rows, indent=2)+'\n', encoding='utf-8')
    if any(row['status'] != 'PASS' for row in rows.values()):
        raise RuntimeError('Reference reconstruction mismatch')


if __name__ == '__main__':
    main()

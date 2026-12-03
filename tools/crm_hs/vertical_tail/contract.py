"""Frozen ONERA B4 design and fixed-UV verification contract."""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
CRM = ROOT / 'examples/models/CRM-HS'
DATA = CRM / 'vertical_tail'
BASE_HASH = 'ae257de6cc6d8967b919da7902a737fe90fefea7cf6c399268f0057a16f80e6d'
TOL = 1e-8
REGIONS = {'root_cap': (0., .2), 'root_base': (.2, .4),
           'blend': (.4, .6), 'main': (.6, .8), 'tip_cap': (.8, 1.)}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    tmp.replace(path)


def load_inputs():
    """Fail closed on changed base, data or unexpected reference shape."""
    if digest(CRM / 'CRM-HS.vsp3') != BASE_HASH:
        raise RuntimeError('Released CRM-HS model hash mismatch')
    manifest = read(DATA / 'manifest.json')
    for name, expected in manifest['files'].items():
        if digest(DATA / name) != expected:
            raise RuntimeError(f'Frozen B4 input hash mismatch: {name}')
    design, profile = read(DATA / 'design_candidate.json'), read(DATA / 'profile.json')
    with np.load(DATA / 'native_reference.npz', allow_pickle=False) as ref:
        u, w, xyz = (ref[k] for k in ('u', 'w', 'xyz'))
    if (u.shape != (253,) or w.shape != (405,) or xyz.shape != (253, 405, 3)
            or not all(np.isfinite(a).all() for a in (u, w, xyz))
            or any(a[0] != 0 or a[-1] != 1 or not np.all(np.diff(a) > 0) for a in (u, w))):
        raise RuntimeError('Invalid B4 fixed-UV reference')
    if len(design['stations']) != 4 or len(design['blends']) != 1:
        raise RuntimeError('Unexpected B4 topology')
    return design, profile, u, w, xyz


def metrics(actual, expected, u, w):
    """Fixed-UV position difference, not distance to CAD or Hausdorff distance."""
    actual, expected = np.asarray(actual), np.asarray(expected)
    u, w = np.asarray(u), np.asarray(w)
    if actual.shape != expected.shape or actual.shape != (len(u), len(w), 3):
        raise ValueError('Coordinate arrays do not share the reference UV grid')
    if not (np.isfinite(actual).all() and np.isfinite(expected).all()):
        raise ValueError('Nonfinite coordinates')
    error = np.linalg.norm(actual - expected, axis=-1)
    rows = {}
    for name, (lo, hi) in {'all': (0., 1.), **REGIONS}.items():
        # Shared boundaries deliberately appear in both adjacent regions.
        ix = np.flatnonzero((u >= lo) & (u <= hi))
        e = error[ix]
        i, j = np.unravel_index(e.argmax(), e.shape)
        rows[name] = {'count': int(e.size), 'rms_m': float(np.sqrt(np.mean(e**2))),
                      'p95_m': float(np.percentile(e, 95)), 'max_m': float(e.max()),
                      'max_uv': [float(u[ix[i]]), float(w[j])],
                      'delta_at_max_m': (actual[ix[i], j] - expected[ix[i], j]).tolist(),
                      'passed': bool(e.max() <= TOL)}
    return {'regions': rows, 'passed': rows['all']['passed']}

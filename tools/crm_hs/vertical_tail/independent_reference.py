"""Restricted B4 reference evaluator, independent of native OpenVSP runtime.
Requires a compiled wing_blend.cpp with the supplied 3.50.5 Code-Eli/Eigen.
Only the fixed ONERA profile, straight TE, zero twist/dihedral, 4 sections.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from scipy.optimize import brentq

from contract import ROOT, DATA, TOL, load_inputs, metrics, write

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((DATA / 'design_candidate.json').read_text(encoding='utf-8'))
PROFILE = json.loads((DATA / 'profile.json').read_text(encoding='utf-8'))
MODES = ['ROUND_END_CAP', 'ROUND_EXT_END_CAP_NONE', 'ROUND_EXT_END_CAP_LE',
         'ROUND_EXT_END_CAP_TE', 'ROUND_EXT_END_CAP_BOTH']


def parallel_edges(design):
    """Use the LE station for both edges, as wing_data/build_wing do.

    This evaluator supports only parallel sections (zero twist/dihedral).
    Reject a non-parallel input rather than silently flattening it.
    The 10 nm limit is an input consistency check, not a change to TOL.
    """
    le = np.asarray(design['le'], dtype=float)
    te = np.asarray(design['te'], dtype=float).copy()
    if (le.shape != (4, 2) or te.shape != le.shape
            or not np.isfinite(le).all() or not np.isfinite(te).all()
            or np.any(np.abs(te[:, 1] - le[:, 1]) > 1e-8)):
        raise ValueError('Expected four parallel B4 sections with common LE/TE stations')
    te[:, 1] = le[:, 1]
    return le, te


def ribs(approximate=False):
    le, te = parallel_edges(DESIGN)
    section, m0, m1, k0, k1 = DESIGN['blends'][0]
    assert section == 1 and len(le) == 4
    p0, p1 = le[section:section+2]
    d = np.linalg.norm(p1-p0)
    q0 = d*k0*np.array([m0, 1])/np.hypot(m0, 1)
    q1 = d*k1*np.array([m1, 1])/np.hypot(m1, 1)
    def guide(t):
        return (2*t**3-3*t*t+1)*p0 + (t**3-2*t*t+t)*q0 + (-2*t**3+3*t*t)*p1 + (t**3-t*t)*q1
    if approximate:
        g = np.asarray([guide(t) for t in np.linspace(0,1,10001)])
    result = []
    for i, (l,t) in enumerate(zip(le,te)):
        result.append([i,l[0],l[1],t[0]-l[0],0])
        if i == section:
            for v in [.02,.25,.5,.75,.98]:
                t1=t+v*(te[i+1]-t)
                x=np.interp(t1[1],g[:,1],g[:,0]) if approximate else guide(brentq(lambda z: guide(z)[1]-t1[1],0,1,xtol=1e-14))[0]
                result.append([i+v,x,t1[1],t1[0]-x,1])
    return result


def evaluate(exe,u,w,mode=0,length=None,approximate=False):
    u,w=np.asarray(u,float),np.asarray(w,float)
    if not (np.isfinite(u).all() and np.isfinite(w).all() and np.all((u>=0)&(u<=1)) and np.all((w>=0)&(w<=1))):
        raise ValueError('Normalized UV outside [0,1]')
    if length is None: length=DESIGN['tip_cap']['CapUMaxLength']
    r=ribs(approximate)
    lo,up=np.array(PROFILE['lower']),np.array(PROFILE['upper'])
    text=f'{len(r)} {len(u)} {len(w)} {length:.17g}\n{len(lo)} {len(up)} 1 0 0 0 0\n'
    text+='\n'.join(' '.join(map(str,p)) for p in np.r_[lo,up])+'\n'
    text+='\n'.join(' '.join(map(str,p)) for p in r)+'\n'+' '.join(map(str,u))+'\n'+' '.join(map(str,w*4))+'\n'
    p=subprocess.run([str(Path(exe).resolve()),'0','1',str(mode)],input=text,text=True,capture_output=True,check=True,timeout=120)
    domain=list(map(float,p.stderr.strip().split()[-4:]))
    if not np.allclose(domain,[0,5,0,4],atol=1e-12,rtol=0): raise RuntimeError(f'Unexpected domain: {domain}')
    g=np.fromstring(p.stdout,sep=' ').reshape(len(u),len(w),3)
    if not np.isfinite(g).all(): raise RuntimeError('Nonfinite surface')
    return g


def reproduce(exe, output):
    """Evaluate the frozen UV grid and compare against the original independent data."""
    _, _, u, w, expected = load_inputs()
    xyz = evaluate(exe, u, w)
    result = metrics(xyz, expected, u, w)
    np.savez_compressed(output/'reproduced_reference.npz', u=u, w=w, xyz=xyz)
    write(output/'replay_comparison.json', {'status': 'PASSED' if result['passed'] else 'FAILED',
          'max_tolerance_m': TOL, 'comparison': result, 'native_equivalence': 'NOT_RUN'})
    print(json.dumps(result, indent=2), flush=True)
    return 0 if result['passed'] else 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument('--exe', type=Path, help='Previously built wing_blend harness')
    group.add_argument('--openvsp-source', type=Path, help='Exact OpenVSP 3.50.5 source ZIP')
    p.add_argument('--compiler', default='g++')
    p.add_argument('--output', type=Path, required=True, help='New directory outside checkout')
    args = p.parse_args()
    output = args.output.resolve()
    if output.is_relative_to(ROOT.resolve()):
        p.error('Use a new output directory outside the repository')
    load_inputs()
    output.mkdir(parents=True, exist_ok=False)
    if args.exe:
        return reproduce(args.exe, output)
    sys.path.insert(0, str(HERE.parent/'reconstruction'))
    from offline_skinning import prepare_libraries
    with tempfile.TemporaryDirectory(prefix='crm_vt_replay_') as folder:
        work = Path(folder)
        include, eigen = prepare_libraries(args.openvsp_source, work)
        exe = work/('wing_blend.exe' if sys.platform == 'win32' else 'wing_blend')
        subprocess.run([args.compiler, '-std=c++17', '-O1', '-DNDEBUG', '-I', str(include),
                        '-I', str(eigen), str(HERE/'wing_blend.cpp'), '-o', str(exe)], check=True)
        return reproduce(exe, output)


if __name__ == '__main__':
    sys.exit(main())

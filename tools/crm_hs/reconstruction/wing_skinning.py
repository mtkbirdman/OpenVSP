"""Reproduce reviewed CRM pylon FILE_AIRFOIL ribs, no modifiers or blending.

Uses the bundled Code-Eli library. This is not a general WING implementation;
FLAT cap reconstruction is separately available; other cap types, intersections
and non-default airfoil modifiers are excluded.
"""
from pathlib import Path
import subprocess
import numpy as np
from scipy.spatial.transform import Rotation


def compile_airfoil(work, compiler):
    work = Path(work)
    include = next((work/'eli').glob('*/include'))
    eigen = next((work/'eigen').glob('*/Eigen/Core')).parents[1]
    exe = work/'file_airfoil'
    source = Path(__file__).with_name('file_airfoil.cpp')
    subprocess.run([compiler, '-std=c++17', '-O1', '-I', str(include), '-I', str(eigen), str(source), '-o', str(exe)], check=True)
    return exe


def ribs(data, w, exe):
    """For the reviewed pylon builder only (90 deg X rotation, unit scale)."""
    if data.get('representation') != 'pylon_wing_v3':
        raise ValueError('Only reviewed pylon representation is supported')
    out, thickness = [], []
    for s in data['sections']:
        lo, up = np.asarray(s['lower']), np.asarray(s['upper'])
        text = f'{len(lo)} {len(up)} {len(w)} {s["chord_m"]:.17g}\n'
        text += '\n'.join(' '.join(map(str, p)) for p in np.r_[lo, up])+'\n'
        text += ' '.join(map(str, w))+'\n'
        result = subprocess.run([str(exe)], input=text, text=True, capture_output=True, check=True)
        lines = result.stdout.splitlines()
        thickness.append(float(lines[0]))
        xy = np.loadtxt(lines[1:]).reshape(-1,2)
        xyz = Rotation.from_euler('y', s['twist_deg'], degrees=True).apply(np.c_[xy[:,0], np.zeros(len(w)), xy[:,1]])
        xyz += s['le_m']
        out.append(xyz[:,[0,2,1]]*[1,-1,1])
    return np.array(out), thickness


def linear_skin(r, u):
    """Unit-width intervals, excluding both end-cap parameter intervals."""
    u = np.asarray(u)
    if np.any(u<0) or np.any(u>len(r)-1):
        raise ValueError('U outside side-surface intervals')
    k = np.minimum(u.astype(int), len(r)-2)
    t = u-k
    return r[k]*(1-t[:,None,None])+r[k+1]*t[:,None,None]


def surface(data, exe, n=120, nw=521):
    r, thickness = ribs(data, np.linspace(0,4,nw), exe)
    return linear_skin(r, np.linspace(0,len(r)-1,(len(r)-1)*n+1)), thickness


def flat_cap(rib, t, root=True):
    """Reviewed FLAT cap: Code-Eli averages the two reflected edge halves.

    rib must be on a uniform 0..4 grid including both endpoints. The root
    seam is at t=0 and the tip seam at t=1. Other cap types are not covered.
    """
    rib=np.asarray(rib,float); t=np.asarray(t,float)
    if rib.ndim!=2 or rib.shape[1]!=3 or len(rib)<3 or not np.allclose(rib[0],rib[-1],atol=1e-9,rtol=0):
        raise ValueError('Expected a closed sampled rib')
    if t.ndim!=1 or np.any((t<0)|(t>1)):
        raise ValueError('Expected cap coordinates in [0,1]')
    t=t if root else 1-t
    seam=(rib+rib[::-1])/2
    return seam[None,:,:]+t[:,None,None]*(rib-seam)[None,:,:]

"""Source-derived WING replay for CRM FILE_AIRFOIL, blend OFF, round tip.

Research only: uses Code-Eli harnesses built from the supplied 3.50.5 source.
Root FLAT cap uses the validated seam convention. Not a general wing evaluator.
"""
from pathlib import Path
import subprocess
import numpy as np
from scipy.spatial.transform import Rotation
from wing_skinning import flat_cap, linear_skin


def cap_factor(data):
    tip=data['sections'][-1]
    thickness=tip['chord_m']*np.ptp(np.r_[np.asarray(tip['upper'])[:,1],np.asarray(tip['lower'])[:,1]])
    return data['cap_extension_m']/max(.5*thickness,1e-5)


def ribs(data,w,exe):
    rows=[]
    for s in data['sections']:
        lo,up=np.asarray(s['lower']),np.asarray(s['upper'])
        text=f'{len(lo)} {len(up)} {len(w)} {s["chord_m"]:.17g}\n'
        text+='\n'.join(' '.join(map(str,p)) for p in np.r_[lo,up])+'\n'+' '.join(map(str,w))+'\n'
        q=np.loadtxt(subprocess.run([str(exe)],input=text,text=True,capture_output=True,check=True).stdout.splitlines()[1:]).reshape(-1,2)
        rows.append(Rotation.from_euler('y',s['twist_deg'],degrees=True).apply(np.c_[q[:,0],np.zeros(len(w)),q[:,1]])+s['le_m'])
    return np.asarray(rows)


def round_cap(data,t,w,exe):
    text=f'{len(data["sections"])} {len(t)} {len(w)} {cap_factor(data):.17g}\n'
    for s in data['sections']:
        lo,up=np.asarray(s['lower']),np.asarray(s['upper'])
        text+=f'{len(lo)} {len(up)} {s["chord_m"]:.17g} {s["twist_deg"]:.17g} '+' '.join(map(str,s['le_m']))+'\n'
        text+='\n'.join(' '.join(map(str,p)) for p in np.r_[lo,up])+'\n'
    text+=' '.join(map(str,t))+'\n'+' '.join(map(str,w))+'\n'
    r=subprocess.run([str(exe)],input=text,text=True,capture_output=True,check=True)
    return np.loadtxt(r.stdout.splitlines()).reshape(len(t),len(w),3)


def evaluate(data,u,w,airfoil_exe,cap_exe):
    """U in unit native patch intervals: root cap, side ribs, tip cap."""
    u=np.asarray(u,float);w=np.asarray(w,float);n=len(data['sections']);rr=ribs(data,w,airfoil_exe)
    if np.any((u<0)|(u>n+1)):raise ValueError('U outside wing patch range')
    result=np.empty((len(u),len(w),3));a=u<1;b=u>n;c=~(a|b)
    if a.any():result[a]=flat_cap(rr[0],u[a])
    if c.any():result[c]=linear_skin(rr,u[c]-1)
    if b.any():result[b]=round_cap(data,u[b]-n,w,cap_exe)
    return result


def compile_cap(work,compiler):
    work=Path(work);include=next((work/'eli').glob('*/include'));eigen=next((work/'eigen').glob('*/Eigen/Core')).parents[1];exe=work/'wing_cap'
    subprocess.run([compiler,'-std=c++17','-O1','-I',str(include),'-I',str(eigen),str(Path(__file__).with_name('wing_cap.cpp')),'-o',str(exe)],check=True)
    return exe

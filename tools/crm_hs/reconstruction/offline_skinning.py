"""Section and derivative reconstruction for the reviewed CRM body conditions."""
import io,zipfile,subprocess,hashlib
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial.transform import Rotation
HERE=Path(__file__).resolve().parent
SECTION_EXE=None

def section(s,w):
 kind=s['type']; a=s.get('width_m',2*s.get('radius_m',0));b=s.get('height_m',a)
 if kind=='POINT': typ=0;p=[]
 elif kind in ('ELLIPSE','CIRCLE'): typ=1;p=[]
 elif kind=='FILE_FUSE':
  typ=2;p=np.asarray(s['points_2d_m']);
  if np.linalg.norm(p[0]-p[-1])<=1e-8:p=p[:-1]
  a,b=np.ptp(p,axis=0)
 elif kind=='GENERAL_FUSE':
  typ=3; q=s['shape_parms'];assert q['CornerRad']==0
  top=np.array([0,b/2]);bot=-top;right=np.array([a/2,q['MaxWidthLoc']*b/2]);
  t=np.deg2rad(q['TopTanAngle']);v=np.deg2rad(q['BotTanAngle']);
  upper=np.array([top,top+[q['TopStr']*a/3,0],right-q['UpStr']*b/3*np.array([np.cos(t),-np.sin(t)]),right]);
  lower=np.array([right,right-q['LowStr']*b/3*np.array([np.cos(v),np.sin(v)]),bot+[q['BotStr']*a/3,0],bot]);
  p=np.concatenate([lower,lower[::-1]*[-1,1],upper[::-1]*[-1,1],upper]);
 else: raise ValueError(kind)
 p=np.asarray(p).reshape(-1,2)
 text=f'{typ} {a:.17g} {b:.17g} {len(p)} {len(w)}\n'+'\n'.join(' '.join(map(str,xy)) for xy in p)+'\n'+' '.join(map(str,w))+'\n'
 r=subprocess.run([str(SECTION_EXE)],input=text,text=True,capture_output=True,check=True); lines=r.stdout.splitlines();pm=np.fromstring(lines[1],sep=' ');yz=np.loadtxt(lines[2:]);
 return pm,yz,(a,b)

def frame(s):
 if 'centre_m' in s:return np.array(s['centre_m']),Rotation.from_euler('XYZ',s['rotation_deg'],degrees=True)
 return np.array([s['station_m'],*s['centre_2d_m']]),Rotation.identity()

def derivative(s,side,pm,w,scale):
 v=s['skinning']['sides'].get(side);assert v is not None
 def interp(k,sign=False):
  a=list(v[k]);a=a if len(a)==4 else a+[a[1]];a=np.array(a)[[1,2,3,0,1]]
  if sign:a*=np.array([1,-1,-1,1,1])
  return CubicSpline(np.arange(5),a,bc_type='periodic')(pm)
 a=np.deg2rad(interp('angle'));b=np.deg2rad(interp('slew',True));strength=interp('strength')*scale
 phi=pm*np.pi/2; radial=np.stack([phi*0,np.cos(phi),-np.sin(phi)],axis=1);up=np.stack([phi*0,np.sin(phi),np.cos(phi)],axis=1);ax=np.array([1,0,0]);d=np.cos(a)[:,None]*np.cos(b)[:,None]*ax+np.sin(a)[:,None]*radial-np.cos(a)[:,None]*np.sin(b)[:,None]*up
 d*=strength[:,None];d=frame(s)[1].apply(d);d[-1]=d[0]
 return CubicSpline(pm,d,bc_type='periodic')(w)

def prepare(data,w):
 ss=data['sections']; pms=[];pts=[];dims=[];centres=[]
 for s in ss:
  pm,yz,dim=section(s,w); c,r=frame(s); pms.append(pm);pts.append(c+r.apply(np.column_stack([np.zeros(len(w)),yz])));dims.append(dim);centres.append(c)
 delta=np.sqrt(np.sum(np.diff(centres,axis=0)**2,axis=1)+np.max((np.diff(dims,axis=0)/2)**2,axis=1));scales=np.minimum(np.r_[np.inf,delta],np.r_[delta,np.inf]);return pms,np.array(pts),scales

def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare_libraries(source, work):
    # Extract only the exact libraries bundled with the provided OpenVSP source.
    if sha256(source) != 'f6ab402a463149af5e6e1a3ca90b1ba6852310c682f466ce65e94bfd8bcd84aa':
        raise ValueError('Unexpected OpenVSP source archive hash')
    with zipfile.ZipFile(source) as z:
        for prefix, dirname in [('Code-Eli-', 'eli'), ('eigen-5.0.0', 'eigen')]:
            entry=next(n for n in z.namelist() if '/Libraries/'+prefix in n and n.endswith('.zip'))
            with zipfile.ZipFile(io.BytesIO(z.read(entry))) as nested:
                nested.extractall(work/dirname)
    include=next((work/'eli').glob('*/include'))
    template=include.parent/'cmake/code_eli.hpp.in'
    config=template.read_text()
    # These placeholders describe build metadata only, not numerical options.
    for key in ('ELI_VERSION_MAJOR','ELI_VERSION_MINOR','ELI_VERSION_PATCH','ELI_BUILD_DATE','ELI_BUILD_TIME'):
        config=config.replace('@'+key+'@','0')
    (include/'eli/code_eli.hpp').write_text(config)
    eigen=next((work/'eigen').glob('*/Eigen/Core')).parents[1]
    return include, eigen


def compile_section(source, work, compiler):
    include, eigen = prepare_libraries(source, work)
    exe=work/'section_curve'
    subprocess.run([compiler,'-std=c++17','-O1','-I',str(include),'-I',str(eigen),str(HERE/'section_curve.cpp'),'-o',str(exe)],check=True)
    return exe



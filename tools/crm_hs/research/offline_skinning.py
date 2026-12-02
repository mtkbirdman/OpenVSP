"""Independent, limited source-derived surface evaluator; never writes a VSP3.

For the reviewed CRM data only: default XSec transformations/modifiers, C0,
explicit first derivatives on both ends of each reconstructed interval.
Cap surfaces and the free outlet of the nacelle are not reproduced.
"""
import json,io,zipfile,subprocess,argparse,hashlib,tempfile
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
ROOT=Path(__file__).resolve().parents[3]/'examples/models/CRM-HS'
HERE=Path(__file__).resolve().parent
EVIDENCE=ROOT/'validation/offline_skinning_v20261202.3'
ARCHIVE=None
SECTION_EXE=None

def read(key,rev='data'):
 if rev=='design_intent':
  archived=EVIDENCE/'intent_snapshot'/(key+'.json')
  if archived.exists():return json.loads(archived.read_text())
 return json.loads((ROOT/rev/(key+'.json')).read_text())

def grid(key):
 with zipfile.ZipFile(ARCHIVE) as z:
  n=next(n for n in z.namelist() if n.replace(chr(92),'/').endswith(f'pipeline/components/{key}/candidate_samples.npz'))
  return np.load(io.BytesIO(z.read(n)))[key+'_grid'][0].reshape(65,131,3)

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

def eval_intervals(data,u,w,only=None):
 ss=data['sections'];assert all(s['skinning']['continuity']==0 for s in ss), 'Only C0 explicit-derivative intervals are supported';pms,pts,scales=prepare(data,w);out=np.zeros((len(u),len(w),3));out.fill(np.nan)
 for i in range(len(ss)-1):
  if only is not None and i not in only:continue
  s0,s1=ss[i:i+2];side='L' if i==0 else 'R';v0=s0['skinning']['sides'].get(side);v1=s1['skinning']['sides'].get('L');assert v0 is not None and v1 is not None
  assert v0.get('curvature') is None and v1.get('curvature') is None
  d0=derivative(s0,side,pms[i],w,scales[i]);d1=derivative(s1,'L',pms[i+1],w,scales[i+1]); sel=(u>=i-1e-12)&(u<=i+1+1e-12);t=(u[sel]-i)[:,None,None];out[sel]=(2*t**3-3*t**2+1)*pts[i]+(t**3-2*t**2+t)*d0+(-2*t**3+3*t**2)*pts[i+1]+(t**3-t**2)*d1
 return out


import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from scipy.interpolate import interp1d
import copy
ref=np.load(ROOT/'data/reference_samples.npz')
def mesh(g,mask=None):
 n,m,_=g.shape
 a=np.arange(n*m).reshape(n,m); aa=a[:-1,:-1].ravel();bb=a[1:,:-1].ravel();cc=a[1:,1:].ravel();dd=a[:-1,1:].ravel();tri=np.concatenate([np.stack([aa,bb,cc],axis=1),np.stack([aa,cc,dd],axis=1)])
 if mask is not None:tri=tri[mask(g.reshape(-1,3)[tri].mean(axis=1))]
 p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(g.reshape(-1,3)),deep=True));cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0,3*len(tri)+1,3,dtype=np.int64),deep=True),numpy_to_vtkIdTypeArray(tri.ravel().astype(np.int64),deep=True));poly=vtk.vtkPolyData();poly.SetPoints(p);poly.SetPolys(cells);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator();return loc

def distance(loc,p):
 d=[];foot=[];x=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);dist=vtk.reference(0.)
 for pt in p:
  loc.FindClosestPoint(pt,x,cell,sub,dist);d.append(np.sqrt(float(dist)));foot.append(x.copy())
 return np.array(d),np.array(foot)

def stats(d,w):
 j=np.argsort(d);return [float(np.sqrt(np.average(d*d,weights=w))*1000),float(d[j[np.searchsorted(np.cumsum(w[j]),.95*w.sum())]]*1000),float(d.max()*1000)]

def cuts(g,x):
 # Intersect longitudinal grid lines with x plane. Return points at each crossing.
 xg=g[:,:,0];ix,jx=np.where((xg[:-1]<=x)&(xg[1:]>=x)|(xg[:-1]>=x)&(xg[1:]<=x));a=g[ix,jx];b=g[ix+1,jx];good=abs(b[:,0]-a[:,0])>1e-12;a=a[good];b=b[good];return a+(b-a)*((x-a[:,0])/(b[:,0]-a[:,0]))[:,None]

def radial(q,ang):
 # contour segments interpolated along periodic polar coordinate, max at same angle
 q=q[:,1:]-[0,5.616956];phi=np.arctan2(q[:,0],-q[:,1]);r=np.linalg.norm(q,axis=1);o=np.argsort(phi);return np.interp(ang,phi[o],r[o],period=2*np.pi)

def assess(key,rev,custom=None,res=120, nw=521):
 data=custom or read(key,rev);s=data['sections'];n=len(s)-1;w=np.linspace(0,4,nw)
 if key=='fuselage':u=np.linspace(6,8,2*res+1);g=eval_intervals(data,u,w,[6,7]);sel=(ref[key+'_faces']==29)&(ref[key+'_points'][:,0]>=53);p=ref[key+'_points'][sel];weights=ref[key+'_weights'][sel]
 else:u=np.linspace(0,n,n*res+1);g=eval_intervals(data,u,w);p=ref[key+'_points'];weights=ref[key+'_weights']
 loc=mesh(g);d,foot=distance(loc,p);print(key,rev,'direct',stats(d,weights), 'min dx/du',np.diff(g[:,:,0],axis=0).min()*res)
 if key=='fairing':
  r=np.hypot(p[:,1],p[:,2]-5.616956);proxy=np.minimum(d,abs(r-3.0988));print('union proxy',stats(proxy,weights))
  # compare radial outer envelope at each CAD point via interpolated sections on x positions
  # ray interpolation: longitudinal lines might fold; use approximate sorted polar, for monotone x only
  for x in [22.2,23,24,25,28,31.5,34,37,38,40,41]:
   q=cuts(g,x);r=radial(q,np.deg2rad(45))-3.0988 if len(q) else 0;print(x,round(max(0,r),5),end='; ')
  print()
 else:
  for x in [61.8,62.5,63,63.634213,64,64.5,65,65.09722820009999]:
   q=cuts(g,x);print(x, np.ptp(q[:,1:3],axis=0).round(6) if len(q) else None,end='; ')
  print()
 return g,d,dict(component=key,case=rev,stats_mm=stats(d,weights),min_dx_du_m=float(np.diff(g[:,:,0],axis=0).min()*res),u_samples_per_interval=res,w_samples=nw,reference_count=len(p))

def assess_union(data,name,res=120):
 n=len(data['sections'])-1;w=np.linspace(0,4,521);u=np.linspace(0,n,n*res+1);g=eval_intervals(data,u,w)
 assert np.diff(g[:,:,0],axis=0).min()>0
 # Same physical station across all w. All revised rings contain the barrel axis.
 x=np.linspace(data['sections'][0]['station_m'],data['sections'][-1]['station_m'],501)
 q=np.zeros((len(x),len(w),3));q[:,:,0]=x[:,None]
 for j in range(len(w)):
  for k in [1,2]:q[:,j,k]=np.interp(x,g[:,j,0],g[:,j,k])
 rho=np.hypot(q[:,:,1],q[:,:,2]-5.616956);phi=np.unwrap(np.arctan2(q[:,:,1],5.616956-q[:,:,2]),axis=1);maxphi=float(np.diff(phi,axis=1).max());print(name,'max phase increment deg',np.rad2deg(maxphi))
 # Only evaluate radial union if star-shaped at every sampled section.
 if maxphi>1e-5:print('Non-star-shaped, cannot use envelope');return
 ang=np.linspace(-np.pi,np.pi,721);r=np.array([np.maximum(3.0988,np.interp(ang,phi[i,::-1],rho[i,::-1],period=2*np.pi)) for i in range(len(x))]);envelope=np.stack([np.broadcast_to(x[:,None],r.shape),r*np.sin(ang),5.616956-r*np.cos(ang)],axis=2)
 loc=mesh(envelope);p=ref['fairing_points'];weights=ref['fairing_weights'];d,_=distance(loc,p);print(name,'outer radial union',stats(d,weights))
 # Intersections and tangent planes: no wing clipping. Finite difference of q(x,w).
 du=np.gradient(q,x,axis=0);dw=np.gradient(q,w,axis=1);norm=np.cross(du,dw);dr=rho-3.0988;angles=[];coords=[]
 for i,j in zip(*np.where(dr[:,:-1]*dr[:,1:]<0)):
  t=-dr[i,j]/(dr[i,j+1]-dr[i,j]);p=q[i,j]*(1-t)+q[i,j+1]*t;v=norm[i,j]*(1-t)+norm[i,j+1]*t;nc=np.array([0,p[1],p[2]-5.616956]);a=np.rad2deg(np.arccos(np.clip(abs(v@nc)/(np.linalg.norm(v)*np.linalg.norm(nc)),0,1)));angles.append(a);coords.append(p)
 print(name,'intersection',len(angles), 'angle rms/p95/max',np.sqrt(np.mean(np.array(angles)**2)),np.percentile(angles,95),np.max(angles));return dict(name=name,union_stats_mm=stats(d,weights),max_phase_increment_deg=float(np.rad2deg(maxphi)),intersection_count=len(angles),angle_rms=float(np.sqrt(np.mean(np.array(angles)**2))),angle_p95=float(np.percentile(angles,95)),angle_max=float(np.max(angles)))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compile_section(source, work, compiler):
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
    exe=work/'section_curve'
    subprocess.run([compiler,'-std=c++17','-O1','-I',str(include),'-I',str(eigen),str(HERE/'section_curve.cpp'),'-o',str(exe)],check=True)
    return exe


def main():
    global ARCHIVE, SECTION_EXE
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--openvsp-source',type=Path,required=True)
    ap.add_argument('--baseline-zip',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--compiler',default='g++')
    args=ap.parse_args()
    ARCHIVE=args.baseline_zip.resolve()
    result={'status':'NOT_VERIFIED','method':'Code-Eli section reconstruction + periodic spline of native derivative controls + cubic Hermite', 'source_archive_sha256':sha256(args.openvsp_source), 'baseline_archive_sha256':sha256(ARCHIVE), 'native_comparison':[], 'local_distance_comparisons':[], 'union_diagnostics':[]}
    # Match candidate model and NPZ to recorded hashes; do not label a prediction as native.
    with zipfile.ZipFile(ARCHIVE) as z:
        for key in ('fuselage','fairing','nacelle'):
            name=next(n for n in z.namelist() if n.replace(chr(92),'/').endswith(f'pipeline/components/{key}/candidate.json'))
            report=json.loads(z.read(name))
            for file, field in [('CRM-HS-candidate.vsp3','model_sha256'),('candidate_samples.npz','samples_sha256')]:
                assert hashlib.sha256(z.read(name.replace('candidate.json',file))).hexdigest()==report[field]
        name=next(n for n in z.namelist() if n.replace(chr(92),'/').endswith('pipeline/integrated/candidate.json'))
        report=json.loads(z.read(name));result['baseline_integrated_model_sha256']=report['model_sha256']
        assert result['baseline_integrated_model_sha256']==read_manifest()['baseline_model_sha256']
    args.output.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory(prefix='crm_skinning_') as work:
        SECTION_EXE=compile_section(args.openvsp_source,Path(work),args.compiler)
        w=np.linspace(0,4,131)
        for key,intervals,total in [('fuselage',[6,7],9),('fairing',None,4),('nacelle',[0,1,2,6,7,8,9,10,11,12],13)]:
            u=np.linspace(0,total,65);g=grid(key);p=eval_intervals(read(key),u,w,intervals);d=np.linalg.norm(p-g,axis=2);finite=d[np.isfinite(d)]
            row=dict(component=key,intervals=intervals if intervals is not None else list(range(total)),sample_count=len(finite),rms_m=float(np.sqrt(np.mean(finite**2))),max_m=float(finite.max()))
            print('Native baseline comparison:',row,flush=True);assert row['max_m']<1e-9;result['native_comparison'].append(row)
        # The fuselage patch affects only these two rear intervals. All metrics below
        # are restricted to Face 29 and x >= 53 m, not the entire component.
        for rev in ('data','design_intent'):
            g,d,row=assess('fuselage',rev);result['local_distance_comparisons'].append(row)
        cases=[('data',read('fairing'))]+[(key,json.loads((EVIDENCE/'candidates'/f'{key}.json').read_text())) for key in ('7_original','7_rib_tangents','7_aligned','9_rib_plateau','9_aligned')]
        for name,data in cases:
            g,d,row=assess('fairing',name,data);result['local_distance_comparisons'].append(row)
            if name in ('7_original','7_aligned','9_aligned'):
                result['union_diagnostics'].append(assess_union(data,name))
        # Sampling convergence of the selected fairing distance, not exact projection.
        g,d,row=assess('fairing','9_aligned_finer',read('fairing','design_intent'),res=240,nw=1041);result['local_distance_comparisons'].append(row)
        # Direct derivative reconstruction at the actual loop endpoints.
        d=read('nacelle');w=np.linspace(0,4,521);pm,p,sc=prepare(d,w);s=d['sections']
        a=derivative(s[0],'L',pm[0],w,sc[0]);b=derivative(s[-1],'L',pm[-1],w,sc[-1])
        def angle(a,b):
            return np.degrees(np.arccos(np.clip(np.sum(a*b,axis=1)/np.linalg.norm(a,axis=1)/np.linalg.norm(b,axis=1),-1,1)))
        def angle_stats(q):return dict(rms=float(np.sqrt(np.mean(q*q))),p95=float(np.percentile(q,95)),max=float(q.max()))
        dw=np.gradient(p[0],w,axis=0)
        result['nacelle_seam']=dict(position_gap_m=float(np.linalg.norm(p[0]-p[-1],axis=1).max()),tangent_deg=angle_stats(angle(a,b)),plane_deg=angle_stats(angle(np.cross(a,dw),np.cross(b,dw))))
    result['limitations']=['Reconstruction uses original Code-Eli cross-section functions and equivalent explicit first derivative Hermite interpolation; no OpenVSP runtime.', 'Distances use VTK triangle nearest points, not native exact curve projection. Fuselage metrics are Face 29, x>=53 only.', 'Radial union includes only barrel and fairing, not wing; angle diagnostic includes all barrel intersections; not exact Boolean or certified OML.', 'Cap surfaces, other U constraints, native VSP3 generation, wing/pylon, CFD and solver compatibility not tested.']
    (args.output/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('Offline candidate comparison complete; formal acceptance NOT_VERIFIED')


def read_manifest():return json.loads((ROOT/'design_intent/manifest.json').read_text())


if __name__=='__main__':main()

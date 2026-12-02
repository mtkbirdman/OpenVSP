import sys,json,glob,copy
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
repo=Path('/tmp/crm/repo/OpenVSP-main');sys.path[:0]=[str(repo/'tools/crm_hs/research'),str(repo/'tools/crm_hs')]
import offline_skinning as o
from review_wing import linear_skin
from extract_geometry import read_cad,match_faces,base_face,wing_section,section_curves,sha256,STEP_HASH,reference_samples
import subprocess
n=Path(glob.glob('/tmp/crm/native/*')[0]); a=np.load(n/'pipeline/validation/all/reverse_distances.npz'); r=np.load(n/'reference_grid.npz'); native=np.load(n/'native_health/comparison/native_comparison.npz')
exe='/tmp/crm/work/file_airfoil'
def ribs(d,w):
 out=[]
 for s in d['sections']:
  lo,up=np.asarray(s['lower']),np.asarray(s['upper']); text=f'{len(lo)} {len(up)} {len(w)} {s["chord_m"]:.17g}\n'+'\n'.join(' '.join(map(str,p)) for p in np.r_[lo,up])+'\n'+' '.join(map(str,w))+'\n'
  q=np.loadtxt(subprocess.run([exe],input=text,text=True,capture_output=True,check=True).stdout.splitlines()[1:]).reshape(-1,2)
  out.append(Rotation.from_euler('y',s['twist_deg'],degrees=True).apply(np.c_[q[:,0],np.zeros(len(w)),q[:,1]])+s['le_m'])
 return np.array(out)
def load(k):return json.loads((o.ROOT/'data'/f'{k}.json').read_text())
def dump(x):print(json.dumps(x),flush=True)

def cap(data,u,w,length):
 text=f'{len(data["sections"])} {len(u)} {len(w)} {length:.17g}\n'
 for s in data['sections']:
  lo,up=np.asarray(s['lower']),np.asarray(s['upper']);text+=f'{len(lo)} {len(up)} {s["chord_m"]:.17g} {s["twist_deg"]:.17g} '+' '.join(map(str,s['le_m']))+'\n'+'\n'.join(' '.join(map(str,p)) for p in np.r_[lo,up])+'\n'
 text+=' '.join(map(str,u))+'\n'+' '.join(map(str,w))+'\n'
 r=subprocess.run(['/tmp/crm/work/wing_cap'],input=text,text=True,capture_output=True,check=True);return np.loadtxt(r.stdout.splitlines()).reshape(len(u),len(w),3)

from review_c0 import eval_data
from review_pylon_caps import shell,signed
from review_wing import flat_cap
from extract_geometry import GROUPS
from validate_geometry import exact_distances
o.SECTION_EXE=Path('/tmp/crm/work/section_curve');loadj=lambda p:json.loads(p.read_text());old=load('wing');new=loadj(Path('/tmp/crm/W_root303_tip2942_201.json'));
step=next(Path('/mnt/data').glob('*.stp'));assert sha256(step)==STEP_HASH;faces,bounds,_=read_cad(step);order=match_faces(bounds,np.array(loadj(o.HERE.parent/'face_signatures.json')['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order]
def dist(p,ids):
 idx=np.array(ids)-1;d,f=exact_distances(p,[faces[i] for i in idx],bounds[idx],True);return d,np.array(ids)[f]
# Keep exact cylinder and fairing surface shape, dense approximations of material shells.
sh=[]
for k in ['fuselage','fairing']:
 d=loadj(o.ROOT/'design_intent'/f'{k}.json');num=len(d['sections'])-1;grid=eval_data(d,np.linspace(0,num,num*60+1),np.linspace(0,4,321));grid=np.concatenate([flat_cap(grid[0],np.linspace(0,1,9))[:-1],grid,flat_cap(grid[-1],np.linspace(0,1,9),False)[1:]]) if k=='fairing' else np.concatenate([grid,flat_cap(grid[-1],np.linspace(0,1,9),False)[1:]]);sh.append(shell(grid));print('shell',k,'closed',flush=True)
ref=o.ref;fresh=np.load('/tmp/crm/wing_fresh.npz');result={}
for tag,d,L in [('W_root303_tip2942_201',new,1.5519251163109131)]:
 w=np.linspace(0,4,521);rr=ribs(d,w);num=len(rr)-1;side=linear_skin(rr,np.linspace(0,num,num*100+1));end=cap(d,np.linspace(0,1,101),w,L);grid=np.concatenate([flat_cap(rr[0],np.linspace(0,1,9))[:-1],side,end[1:]]);loc=o.mesh(grid);row={'n':len(rr),'half_span_extreme':float(grid[:,:,1].max())}
 for label,rf in [('original',ref),('fresh',fresh)]:
  p=rf['wing_points'];wt=rf['wing_weights'];dd,_=o.distance(loc,p);row[label]=o.stats(dd,wt);row[label+'_max_point']=p[np.argmax(dd)].tolist()
 # matched root physical stations, with dense exposure reclassification.
 y=np.linspace(3.01,3.10,19);wq=np.linspace(0,4,25,endpoint=False);r0=ribs(d,wq);st=[s['station_m'] for s in d['sections']];pts=linear_skin(r0,np.interp(y,st,np.arange(len(st)))).reshape(-1,3);sd=np.minimum(signed(pts,sh[0]),signed(pts,sh[1]));keep=sd>=-.005;dd,ff=dist(pts[keep],[i for i in GROUPS['wing'] if i!=51]);ad,_=dist(pts[keep],GROUPS['fuselage']+GROUPS['fairing']);row['root_reverse']={'n':len(pts),'kept':int(keep.sum()),'outside':int((sd>.005).sum()),'inside':int((sd<-.005).sum()),'assigned':o.stats(dd,np.ones(len(dd))),'proxy':o.stats(np.minimum(dd,ad),np.ones(len(dd))),'max_point':pts[keep][np.argmax(dd)].tolist()}
 # physically sample each candidate tip side interval and rounded cap. Area-weighted actual triangulation sample, 300 points.
 from review_pylon_caps import triangles
 # include all sections from nominal span through cap
 tipg=grid[grid[:,0,1]>=29.381449999-1e-8];tri,area=triangles(tipg);rng=np.random.default_rng(778);ix=rng.choice(len(area),300,p=area/area.sum());v=rng.random((300,2));v[v.sum(1)>1]=1-v[v.sum(1)>1];pts=tri[ix,0]+v[:,0,None]*(tri[ix,1]-tri[ix,0])+v[:,1,None]*(tri[ix,2]-tri[ix,0]);dd,ff=dist(pts,[18,46,48,2,12,19,43]);row['tip_reverse']={'n':300,'assigned':o.stats(dd,np.ones(len(dd))),'max_point':pts[np.argmax(dd)].tolist(),'max_face':int(ff[np.argmax(dd)])}
 print(tag,json.dumps(row),flush=True);result[tag]=row;Path('/tmp/crm/wing_combined_201_results.json').write_text(json.dumps(result,indent=2));del grid,loc

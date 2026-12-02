import sys,json,glob,copy
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
repo=Path('/tmp/crm/repo/OpenVSP-main');sys.path[:0]=[str(repo/'tools/crm_hs/research'),str(repo/'tools/crm_hs')]
import offline_skinning as o
from review_wing import linear_skin
from extract_geometry import read_cad,match_faces,base_face,wing_section,section_curves,sha256,STEP_HASH,reference_samples,normalize_airfoil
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

from scipy.interpolate import PchipInterpolator
cuts=json.loads(Path('/tmp/crm/cuts.json').read_text());ref=o.ref; fresh=np.load('/tmp/crm/wing_fresh.npz');w=np.linspace(0,4,521)
orig=load('wing');q=json.loads(Path('/tmp/crm/W_3.06.json').read_text()); root_moved=copy.deepcopy(q);root_moved['sections']=[v for v in root_moved['sections'] if v['station_m']!=3.07]
# Reconstructed hidden section: interpolate LE/TE between bracketing sections,
# then replace only observed upper arc. Smoothly decay correction on the unobserved side.
def root_partial(d,y):
 ss=d['sections'];i=np.searchsorted([s['station_m'] for s in ss],y);s0,s1=ss[i-1:i+1];t=(y-s0['station_m'])/(s1['station_m']-s0['station_m']);le=(1-t)*np.array(s0['le_m'])+t*np.array(s1['le_m']);te=(1-t)*np.array(s0['te_m'])+t*np.array(s1['te_m']);ch=np.linalg.norm(te-le);ec=(te-le)/ch;en=np.array([-ec[2],0,ec[0]]);x=.5-.5*np.cos(np.linspace(0,np.pi,201));r={}
 for key in ['upper','lower']:
  r[key]=(1-t)*np.interp(x,np.array(s0[key])[:,0],np.array(s0[key])[:,1])+t*np.interp(x,np.array(s1[key])[:,0],np.array(s1[key])[:,1]);
 c=np.array(next(c for f,c in cuts[str(y)] if f==15));u=(c-le)@ec/ch;v=(c-le)@en/ch;j=np.argsort(u);u,v=u[j],v[j];obs=PchipInterpolator(u,v);inside=(x>=u[0])&(x<=u[-1]);corr=obs(np.clip(x,u[0],u[-1]))-np.interp(np.clip(x,u[0],u[-1]),x,r['upper']);# taper correction in 0.25 m of unobserved region
 t0=np.clip(1-np.maximum(u[0]-x,x-u[-1])*ch/.25,0,1);r['upper']+=corr*t0*t0*(3-2*t0)
 if np.min(r['upper']-r['lower'])<-1e-5:raise ValueError('crossed partial rib')
 section=copy.deepcopy(s0);section.update(station_m=y,le_m=le.tolist(),te_m=te.tolist(),chord_m=float(ch),twist_deg=float(-np.degrees(np.arctan2(ec[2],ec[0]))),upper=np.c_[x,r['upper']].tolist(),lower=np.c_[x,r['lower']].tolist(),provenance='reconstructed',exposure='unknown',source_faces=[15],reason='Measured trimmed Face 15 arc; preserve interpolated missing sides and LE/TE; 0.25 m smooth transition in unobserved upper portion.',chord_axis=ec.tolist(),normal_axis=en.tolist(),te_upper_m=(le+ch*(ec+r['upper'][-1]*en)).tolist(),te_lower_m=(le+ch*(ec+r['lower'][-1]*en)).tolist(),te_thickness_m=float(ch*(r['upper'][-1]-r['lower'][-1])),sample_y_m=y)
 q=copy.deepcopy(d);q['sections'].insert(i,section);return q

for count in [201]:
 d=root_partial(root_moved,3.03);tip=json.loads(Path('/tmp/crm/tip29.42.json').read_text());d['sections'].append(tip['sections'][-1]);d['cap_extension_m']=tip['cap_extension_m'];name='W_root303_tip2942_201';Path('/tmp/crm/'+name+'.json').write_text(json.dumps(d,indent=2));
 try: g=cap(d,np.linspace(0,1,101),w,1.5519251163109131)
 except subprocess.CalledProcessError as e: print(name,'CAP ERROR',e.stderr,flush=True);continue
 rr=ribs(d,w);side=linear_skin(rr,np.linspace(0,len(rr)-1,(len(rr)-1)*100+1));grid=np.concatenate([side,g[1:]]);loc=o.mesh(grid);row={'n':len(rr),'halfspan':float(grid[:,:,1].max())}
 for label,rf in [('original',ref),('fresh',fresh)]:
  p=rf['wing_points'];ww=rf['wing_weights'];dd,_=o.distance(loc,p);row[label]=o.stats(dd,ww);row[label+'_max_point']=p[np.argmax(dd)].tolist()
 print(name,json.dumps(row),flush=True);Path('/tmp/crm/wing_201_results.json').write_text(json.dumps(row,indent=2))

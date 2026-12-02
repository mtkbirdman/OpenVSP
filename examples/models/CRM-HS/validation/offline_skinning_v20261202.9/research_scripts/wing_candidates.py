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
 ss=d['sections'];i=np.searchsorted([s['station_m'] for s in ss],y);s0,s1=ss[i-1:i+1];t=(y-s0['station_m'])/(s1['station_m']-s0['station_m']);le=(1-t)*np.array(s0['le_m'])+t*np.array(s1['le_m']);te=(1-t)*np.array(s0['te_m'])+t*np.array(s1['te_m']);ch=np.linalg.norm(te-le);ec=(te-le)/ch;en=np.array([-ec[2],0,ec[0]]);x=.5-.5*np.cos(np.linspace(0,np.pi,301));r={}
 for key in ['upper','lower']:
  r[key]=(1-t)*np.interp(x,np.array(s0[key])[:,0],np.array(s0[key])[:,1])+t*np.interp(x,np.array(s1[key])[:,0],np.array(s1[key])[:,1]);
 c=np.array(next(c for f,c in cuts[str(y)] if f==15));u=(c-le)@ec/ch;v=(c-le)@en/ch;j=np.argsort(u);u,v=u[j],v[j];obs=PchipInterpolator(u,v);inside=(x>=u[0])&(x<=u[-1]);corr=obs(np.clip(x,u[0],u[-1]))-np.interp(np.clip(x,u[0],u[-1]),x,r['upper']);# taper correction in 0.25 m of unobserved region
 t0=np.clip(1-np.maximum(u[0]-x,x-u[-1])*ch/.25,0,1);r['upper']+=corr*t0*t0*(3-2*t0)
 if np.min(r['upper']-r['lower'])<-1e-5:raise ValueError('crossed partial rib')
 section=copy.deepcopy(s0);section.update(station_m=y,le_m=le.tolist(),te_m=te.tolist(),chord_m=float(ch),twist_deg=float(-np.degrees(np.arctan2(ec[2],ec[0]))),upper=np.c_[x,r['upper']].tolist(),lower=np.c_[x,r['lower']].tolist(),provenance='reconstructed',exposure='unknown',source_faces=[15],reason='Measured trimmed Face 15 arc; preserve interpolated missing sides and LE/TE; 0.25 m smooth transition in unobserved upper portion.',chord_axis=ec.tolist(),normal_axis=en.tolist(),te_upper_m=(le+ch*(ec+r['upper'][-1]*en)).tolist(),te_lower_m=(le+ch*(ec+r['lower'][-1]*en)).tolist(),te_thickness_m=float(ch*(r['upper'][-1]-r['lower'][-1])),sample_y_m=y)
 q=copy.deepcopy(d);q['sections'].insert(i,section);return q
cases={'W0':orig,'W_move306':root_moved,'W_add306':q}
for y in [3.02,3.025,3.03]:
 try:cases['W_root'+str(y)]=root_partial(root_moved,y)
 except Exception as e:print('root rejected',y,repr(e),flush=True)
for tag,d in cases.items():
 rr=ribs(d,w);g=linear_skin(rr,np.linspace(0,len(rr)-1,(len(rr)-1)*100+1));loc=o.mesh(g);row={'n':len(rr)}
 for label,rf in [('original',ref),('fresh',fresh)]:
  p=rf['wing_points'];ww=rf['wing_weights'];ids=rf['wing_faces'];sel=np.isin(ids,[2,8,12,15]);local=sel&(p[:,1]>=2.8)&(p[:,1]<=3.2);ds,_=o.distance(loc,p[sel]);dd,_=o.distance(loc,p[local]);row[label+'_side']=o.stats(ds,ww[sel]);row[label+'_root']=o.stats(dd,ww[local]);row[label+'_root_max_point']=p[local][np.argmax(dd)].tolist()
 print(tag,json.dumps(row),flush=True);Path('/tmp/crm/'+tag+'.json').write_text(json.dumps(d));del g,loc
# Add CAD-measured tip ribs without altering existing nominal span reference. Exact cap length determined by CAD extrema.
base_length=.6055204975744534;target=29.4601646;t=np.linspace(0,1,101);tipcases={'tip_current':orig}
def addtip(d,y):
 c=cuts[str(y)];s=normalize_airfoil(np.array(next(p for i,p in c if i==48)),np.array(next(p for i,p in c if i==18)));s.update(provenance='cad',exposure='exposed',source_faces=[18,48]+([46] if any(i==46 for i,_ in c) else []),sample_y_m=y,reason='Trimmed CAD tip section beyond nominal semispan; preserve reference span.');d=copy.deepcopy(d);d['sections'].append(s);return d
for y in [29.42,29.44]:tipcases['tip'+str(y)]=addtip(orig,y)
tipcases['tip29.42_29.44']=addtip(tipcases['tip29.42'],29.44)
for tag,d in tipcases.items():
 g=cap(d,t,w,base_length);base=d['sections'][-1]['station_m'];length=base_length*(target-base)/(g[:,:,1].max()-base);g=cap(d,t,w,length);d['cap_extension_m']=length*.5*d['sections'][-1]['chord_m']*float(np.ptp(np.r_[np.array(d['sections'][-1]['upper'])[:,1],np.array(d['sections'][-1]['lower'])[:,1]]));rr=ribs(d,w);n=len(rr);side=linear_skin(rr,np.linspace(0,n-1,(n-1)*100+1));grid=np.concatenate([side,g[1:]]);loc=o.mesh(grid);row={'n':n,'length':length,'extension':d['cap_extension_m'],'span':float(g[:,:,1].max())}
 for label,rf in [('original',ref),('fresh',fresh)]:
  p=rf['wing_points'];ww=rf['wing_weights'];ids=rf['wing_faces'];sel=np.isin(ids,[18,46,48]);dist,_=o.distance(loc,p[sel]);row[label+'_tip']=o.stats(dist,ww[sel]);row[label+'_max_point']=p[sel][np.argmax(dist)].tolist()
 print(tag,json.dumps(row),flush=True);Path('/tmp/crm/'+tag+'.json').write_text(json.dumps(d));del side,grid,loc

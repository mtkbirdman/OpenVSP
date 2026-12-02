import sys,json,glob
from pathlib import Path
import numpy as np
repo=Path('/tmp/crm/repo/OpenVSP-main');sys.path[:0]=[str(repo/'tools/crm_hs/research'),str(repo/'tools/crm_hs')]
import offline_skinning as o
from review_pylon_caps import full_grid,shell,signed,triangles,summary
from review_c0 import eval_data
from review_wing import ribs,linear_skin,flat_cap
from extract_geometry import read_cad,match_faces,sha256,STEP_HASH,GROUPS,reference_samples
from validate_geometry import exact_distances
exe=Path('/tmp/crm/work/file_airfoil');o.SECTION_EXE=Path('/tmp/crm/work/section_curve');load=lambda p:json.loads(p.read_text());n=Path(glob.glob('/tmp/crm/native/*')[0]);g=np.load(n/'pipeline/integrated/candidate_samples.npz');
step=next(Path('/mnt/data').glob('*.stp'));assert sha256(step)==STEP_HASH;faces,bounds,_=read_cad(step);order=match_faces(bounds,np.array(load(o.HERE.parent/'face_signatures.json')['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order]
def dist(p,ids):
 idx=np.array(ids)-1;d,f=exact_distances(p,[faces[i] for i in idx],bounds[idx],True);return d,np.array(ids)[f]
reference_samples(faces,bounds,Path('/tmp/crm'),seed=4159,density=60,filename='pylon_fresh3.npz',keys=('pylon',));rf=np.load('/tmp/crm/pylon_fresh3.npz');print('third CAD n',len(rf['pylon_points']),flush=True)
ns=shell(eval_data(load(o.ROOT/'design_intent/nacelle.json'),np.linspace(0,13,261),np.linspace(0,4,521)));ws=shell(g['wing_grid'][0].reshape(65,131,3));result={}
for tag,d in [('P26',load(Path('/tmp/crm/ready/evidence/P26.json'))),('P20_move4.335',load(Path('/tmp/crm/P20_move4.335.json')))]:
 grid,rib=full_grid(d,exe);ps=shell(grid);row={};dd,_=o.distance(ps[1],rf['pylon_points']);row['third_forward']=o.stats(dd,rf['pylon_weights']);row['third_max_point']=rf['pylon_points'][np.argmax(dd)].tolist();row['third_max_face']=int(rf['pylon_faces'][np.argmax(dd)]);tri,area=triangles(grid);rng=np.random.default_rng(2027);ix=rng.choice(len(area),600,p=area/area.sum());v=rng.random((600,2));v[v.sum(1)>1]=1-v[v.sum(1)>1];pts=tri[ix,0]+v[:,0,None]*(tri[ix,1]-tri[ix,0])+v[:,1,None]*(tri[ix,2]-tri[ix,0]);sd=np.minimum(signed(pts,ns),signed(pts,ws));keep=sd>=-.005;a,f=dist(pts[keep],GROUPS['pylon']);b,bf=dist(pts[keep],[i for i in GROUPS['wing']+GROUPS['nacelle'] if i!=51]);proxy=np.minimum(a,b);row['global_reverse']={'n':len(pts),'kept':int(keep.sum()),'assigned':o.stats(a,np.ones(len(a))),'proxy':o.stats(proxy,np.ones(len(proxy))),'proxy_max_point':pts[keep][np.argmax(proxy)].tolist(),'proxy_max_signed_mm':float(sd[keep][np.argmax(proxy)]*1000),'assigned_max_point':pts[keep][np.argmax(a)].tolist(),'assigned_max_signed_mm':float(sd[keep][np.argmax(a)]*1000)}
 for key,i,sh in [('lower',0,ns),('upper',-1,ws)]:
  cap=flat_cap(rib[i],np.linspace(0,1,17),i==0);row[key+'_cap']=summary(signed(cap.reshape(-1,3),sh))
 # Physical witness candidates sampled on chord-interior strips.
 r,_=ribs(d,np.linspace(0,4,129),exe);s=linear_skin(r,np.linspace(0,len(r)-1,4*(len(r)-1)+1));x=s[:,:65];y=s[:,::-1][:,:65];pts=np.concatenate([(x*(1-t)+y*t).reshape(-1,3) for t in [.25,.5,.75]]);dp=signed(pts,ps);row['overlap_witness']={}
 for key,sh in [('nacelle',ns),('wing',ws)]:
  sd=signed(pts,sh);j=np.argmax(np.minimum(-dp,-sd));row['overlap_witness'][key]=dict(n=int(((dp<-.005)&(sd<-.005)).sum()),point_m=pts[j].tolist(),pylon_signed_m=float(dp[j]),other_signed_m=float(sd[j]))
 print(tag,json.dumps(row),flush=True);result[tag]=row;Path('/tmp/crm/pylon_global_results.json').write_text(json.dumps(result,indent=2));del grid,ps

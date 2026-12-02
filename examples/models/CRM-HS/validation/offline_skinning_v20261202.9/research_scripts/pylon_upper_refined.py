import sys,json,copy
from pathlib import Path
import numpy as np
repo=Path('/tmp/crm/repo/OpenVSP-main');sys.path[:0]=[str(repo/'tools/crm_hs/research'),str(repo/'tools/crm_hs')]
import offline_skinning as o
from review_pylon_caps import full_grid
from extract_geometry import read_cad,match_faces,section_curves,base_face,sha256,STEP_HASH,GROUPS
from fit_pylon import chordwise_section,RECOVER
exe=Path('/tmp/crm/work/file_airfoil');load=lambda p:json.loads(p.read_text());step=next(Path('/mnt/data').glob('*.stp'));assert sha256(step)==STEP_HASH
faces,bounds,_=read_cad(step);order=match_faces(bounds,np.array(load(o.HERE.parent/'face_signatures.json')['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order];ids=GROUPS['pylon'];bbox=np.r_[bounds[np.array(ids)-1,:3].min(0),bounds[np.array(ids)-1,3:].max(0)];base={i:base_face(faces[i-1]) for i in RECOVER}
b=load(Path('/tmp/crm/P22_z4.2_4.36.json'));cases={'P20_base':b}
for z in [4.33,4.335]:
 trim=[];ext=[]
 for i in ids:
  if bounds[i-1,2]-.0002<=z<=bounds[i-1,5]+.0002:trim.extend((i,c) for c in section_curves([faces[i-1]],[0,0,z],[0,0,1],301))
  if i in base and bounds[i-1,2]-.15<=z<=bounds[i-1,5]+.15:
   for c in section_curves([base[i]],[0,0,z],[0,0,1],301):
    if np.all(c[:,:2]>=bbox[:2]-.20) and np.all(c[:,:2]<=bbox[3:5]+.20):ext.append((i,c))
 try:s=chordwise_section(trim,ext,z)
 except ValueError as e:print('rejected',z,str(e),flush=True);continue
 s['reason']='Local CAD-derived upper station; hidden completion unresolved';s['blend_seed']=copy.deepcopy(b['sections'][12]['blend_seed']);q=copy.deepcopy(b);q['sections'].insert(int(np.searchsorted([s['station_m'] for s in q['sections']],z)),s);cases['P20_add'+str(z)]=q;q2=copy.deepcopy(q);q2['sections']=[s for s in q2['sections'] if s['station_m']!=4.34];cases['P20_move'+str(z)]=q2;print('station',z,'chord',s['chord_m'],'coverage',s['two_side_coverage'],flush=True)
from review_wing import ribs,linear_skin
from review_pylon_caps import shell,signed
from review_c0 import eval_data
from validate_geometry import exact_distances
import glob
o.SECTION_EXE=Path('/tmp/crm/work/section_curve');n=Path(glob.glob('/tmp/crm/native/*')[0]);g=np.load(n/'pipeline/integrated/candidate_samples.npz');ws=shell(g['wing_grid'][0].reshape(65,131,3));ns=shell(eval_data(load(o.ROOT/'design_intent/nacelle.json'),np.linspace(0,13,261),np.linspace(0,4,521)));
def cad_dist(p,ids):
 idx=np.array(ids)-1;return exact_distances(p,[faces[i] for i in idx],bounds[idx])
fresh=np.load(o.ROOT/'validation/offline_skinning_v20261202.5/fresh_reference.npz');result={}
for k,d in cases.items():
 g,_=full_grid(d,exe,n=120,nw=521);loc=o.mesh(g);row={'xsec':len(d['sections'])}
 for label,r in [('original',o.ref),('fresh',fresh)]:
  p=r['pylon_points'];w=r['pylon_weights'];dist,_=o.distance(loc,p);row[label]=o.stats(dist,w);sel=p[:,2]>=4.15;row[label+'_upper']=o.stats(dist[sel],w[sel]);row[label+'_max_point']=p[np.argmax(dist)].tolist()
 z=np.unique(np.r_[np.linspace(4.15,4.38,24),4.335,4.34,4.36]);w=np.linspace(0,4,25,endpoint=False);rib,_=ribs(d,w,exe);st=[s['station_m'] for s in d['sections']];pts=linear_skin(rib,np.interp(z,st,np.arange(len(st)))).reshape(-1,3);sd=np.minimum(signed(pts,ns),signed(pts,ws));keep=sd>=-.005;dd=cad_dist(pts[keep],GROUPS['pylon']);adj=cad_dist(pts[keep],[i for i in GROUPS['wing']+GROUPS['nacelle'] if i!=51]);proxy=np.minimum(dd,adj);row['upper_reverse']={'n':len(pts),'kept':int(keep.sum()),'assigned':o.stats(dd,np.ones(len(dd))),'proxy':o.stats(proxy,np.ones(len(proxy))),'max_point':pts[keep][np.argmax(proxy)].tolist()}
 print(k,json.dumps(row),flush=True);result[k]=row;Path('/tmp/crm/pylon_upper_refined_results.json').write_text(json.dumps(result,indent=2));Path('/tmp/crm/'+k+'.json').write_text(json.dumps(d));del g,loc

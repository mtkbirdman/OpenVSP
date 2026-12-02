import sys,json,copy
from pathlib import Path
import numpy as np
r=Path('/tmp/crm/repo/OpenVSP-main');sys.path[:0]=[str(r/'tools/crm_hs/research'),str(r/'tools/crm_hs')]
import offline_skinning as o, fit_pylon as f
from review_pylon_caps import full_grid
load=lambda p:json.loads(p.read_text());p=load(Path('/tmp/crm/research9/candidates/pylon_P27_research.json'));f.INBOARD=f.INBOARD-{1};f.OUTBOARD=f.OUTBOARD|{1};cases={'P27':p}
for z in [3.25,3.26,3.27,3.285,3.29]:
 d=load(Path(f'/tmp/crm/v9_study/pylon_{z}.json'));trim=[(i,np.asarray(c)) for i,c in d['trimmed']]
 try:s=f.chordwise_section(trim,[],z)
 except ValueError as e: print(z,'reject',e,flush=True);continue
 s['reason']='Trial lower trim-only branch; Face 1 on high-Y branch.';s['blend_seed']=copy.deepcopy(next(s for s in p['sections'] if s['station_m']==3.28)['blend_seed'])
 for mode in ('add','move'):
  q=copy.deepcopy(p);q['sections']=[a for a in q['sections'] if mode=='add' or a['station_m']!=3.28];q['sections'].append(s);q['sections'].sort(key=lambda a:a['station_m']);cases[f'{mode}_{z}']=q
refs={'original':o.ref,'fresh':np.load(o.ROOT/'validation/offline_skinning_v20261202.5/fresh_reference.npz'),'third':np.load('/tmp/crm/pylon_fresh3.npz')};result={}
for tag,d in cases.items():
 g,_=full_grid(d,Path('/tmp/crm/work/file_airfoil'),n=100,nw=521);loc=o.mesh(g);row={}
 for k,rf in refs.items():
  p=rf['pylon_points'];w=rf['pylon_weights'];dd,_=o.distance(loc,p);mask=(p[:,2]>=3.23)&(p[:,2]<=3.34);row[k]=o.stats(dd,w);row[k+'_local']=o.stats(dd[mask],w[mask]);row[k+'_max_point']=p[np.argmax(dd)].tolist()
 print(tag,json.dumps(row),flush=True);result[tag]=row;Path('/tmp/crm/v9_lower_results.json').write_text(json.dumps(result,indent=2));del loc,g

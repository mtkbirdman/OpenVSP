from pathlib import Path
import sys,json,numpy as np
sys.path.insert(0,'repo/OpenVSP-main/tools/crm_hs/research');sys.path.insert(0,'repo/OpenVSP-main/tools/crm_hs')
import offline_skinning as o
from review_pylon_caps import full_grid
r=np.load('new_reference.npz');p=r['pylon_points'];w=r['pylon_weights'];f=r['pylon_faces'];res={}
for name in ['P27','add_4.32_move335_4.338_move360_4.343','add_4.32_4.343_move335_4.338']:
 d=json.load(open(f'candidates/{name}.json'));g,_=full_grid(d,'build/file_airfoil',n=80,nw=641);l=o.mesh(g);dd,foot=o.distance(l,p);sel=p[:,2]>=4.15; row={'all':o.stats(dd,w),'upper_n':int(sel.sum()),'upper':o.stats(dd[sel],w[sel]),'over30':[{'point':p[i].tolist(),'face':int(f[i]),'distance_mm':float(dd[i]*1000),'foot':foot[i].tolist()} for i in np.where(dd>.03)[0]],'upper_max_point':p[sel][dd[sel].argmax()].tolist()};print(name,row,flush=True);res[name]=row;del g,l
Path('new_reference_details.json').write_text(json.dumps(res,indent=2))

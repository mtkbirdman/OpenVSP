import sys,json,copy
from pathlib import Path
import numpy as np
root=Path('/tmp/crm/repo/OpenVSP-main');sys.path[:0]=[str(root/'tools/crm_hs/research'),str(root/'tools/crm_hs')]
import offline_skinning as o
from review_pylon_caps import full_grid
from extract_geometry import read_cad,match_faces,section_curves,base_face,sha256,STEP_HASH,GROUPS
from fit_pylon import chordwise_section,RECOVER
out=Path('/tmp/crm/v9_study');out.mkdir(exist_ok=True);load=lambda p:json.loads(p.read_text());write=lambda p,d:p.write_text(json.dumps(d,indent=2)+'\n')
step=next(Path('/mnt/data').glob('*.stp'));assert sha256(step)==STEP_HASH
faces,bounds,_=read_cad(step);order=match_faces(bounds,np.array(load(root/'tools/crm_hs/face_signatures.json')['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order];ids=GROUPS['pylon'];bbox=np.r_[bounds[np.array(ids)-1,:3].min(0),bounds[np.array(ids)-1,3:].max(0)];base={i:base_face(faces[i-1]) for i in RECOVER}
for z in [4.2,4.335,4.36,3.25,3.26,3.27,3.285,3.29,3.4]:
 trim=[];ext=[]
 for i in ids:
  if bounds[i-1,2]-.0002<=z<=bounds[i-1,5]+.0002:trim.extend((i,c) for c in section_curves([faces[i-1]],[0,0,z],[0,0,1],301))
  if i in base and bounds[i-1,2]-.15<=z<=bounds[i-1,5]+.15:
   for c in section_curves([base[i]],[0,0,z],[0,0,1],301):
    if np.all(c[:,:2]>=bbox[:2]-.20) and np.all(c[:,:2]<=bbox[3:5]+.20):ext.append((i,c))
 write(out/f'pylon_{z}.json',dict(station_m=z,trimmed=[(i,c.tolist()) for i,c in trim],underlying=[(i,c.tolist()) for i,c in ext]))
 print(z,'trim',[(i,len(c)) for i,c in trim],flush=True)
print('cuts done',flush=True)

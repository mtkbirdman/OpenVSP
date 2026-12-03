from pathlib import Path
import sys,json,numpy as np
root=Path('/tmp/p27work/repo/OpenVSP-main');sys.path[:0]=[str(root/'tools/crm_hs/research'),str(root/'tools/crm_hs')]
import offline_skinning as o
from review_wing import compile_airfoil,ribs,linear_skin,flat_cap
from review_pylon_caps import full_grid,shell,signed
from extract_geometry import read_cad,match_faces,section_curves,base_face,sha256,STEP_HASH,GROUPS,reference_samples
from fit_pylon import chordwise_section,RECOVER
from validate_geometry import exact_distances
from copy import deepcopy
work=Path('/tmp/p27work/build');work.mkdir(exist_ok=True)
source=Path('/mnt/data/OpenVSP-OpenVSP_3.50.5.zip');step=next(Path('/mnt/data').glob('*.stp'));assert sha256(step)==STEP_HASH
exe=work/'file_airfoil'
if not exe.exists():
 o.SECTION_EXE=o.compile_section(source,work,'g++');compile_airfoil(work,'g++')
else:o.SECTION_EXE=work/'section_curve'
load=lambda p:json.loads(Path(p).read_text());base=load(o.ROOT/'design_intent/pylon.json');run=next(Path('/tmp/p27work/run2').iterdir());feat=np.load(run/'native_health/holdout/feature_distances.npz');
faces,bounds,_=read_cad(step);order=match_faces(bounds,np.array(load(root/'tools/crm_hs/face_signatures.json')['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order];ids=GROUPS['pylon'];bbox=np.r_[bounds[np.array(ids)-1,:3].min(0),bounds[np.array(ids)-1,3:].max(0)];bf={i:base_face(faces[i-1]) for i in RECOVER}
def cut(z):
 trim=[];ext=[]
 for i in ids:
  if bounds[i-1,2]-.0002<=z<=bounds[i-1,5]+.0002:trim.extend((i,c) for c in section_curves([faces[i-1]],[0,0,z],[0,0,1],301))
  if i in bf and bounds[i-1,2]-.15<=z<=bounds[i-1,5]+.15:
   for c in section_curves([bf[i]],[0,0,z],[0,0,1],301):
    if np.all(c[:,:2]>=bbox[:2]-.20) and np.all(c[:,:2]<=bbox[3:5]+.20):ext.append((i,c))
 return trim,ext

def distance(p,ids,return_face=False):
 ix=np.array(ids)-1; r=exact_distances(p,[faces[i] for i in ix],bounds[ix],return_face)
 return (r[0],np.array(ids)[r[1]]) if return_face else r

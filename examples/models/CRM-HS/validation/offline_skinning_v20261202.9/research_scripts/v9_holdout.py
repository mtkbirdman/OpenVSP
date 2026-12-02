import sys,json
from pathlib import Path
import numpy as np
r=Path('/tmp/crm/v9/OpenVSP-main');sys.path.insert(0,str(r/'tools/crm_hs'))
from extract_geometry import read_cad,match_faces,sha256,STEP_HASH,reference_samples
p=next(Path('/mnt/data').glob('*.stp'));assert sha256(p)==STEP_HASH
faces,bounds,_=read_cad(p);order=match_faces(bounds,np.array(json.loads((r/'tools/crm_hs/face_signatures.json').read_text())['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order]
out=r/'examples/models/CRM-HS/validation/offline_skinning_v20261202.9';reference_samples(faces,bounds,out,seed=20261209,density=25,filename='native_holdout_reference.npz');f=np.load(out/'native_holdout_reference.npz');print({k:len(f[k]) for k in f.files if k.endswith('_points')},flush=True)

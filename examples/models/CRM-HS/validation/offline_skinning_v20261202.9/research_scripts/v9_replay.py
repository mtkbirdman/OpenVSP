import sys,json,glob
from pathlib import Path
import numpy as np
r=Path('/tmp/crm/v9/OpenVSP-main');sys.path.insert(0,str(r/'tools/crm_hs'))
from validate_geometry import mesh_shell,classify_exposure,statistics
from junction_diagnostics import sampled_fallback,reverse_review
from extract_geometry import read_cad,match_faces,GROUPS,STEP_HASH,sha256
n=Path(glob.glob('/tmp/crm/native/*')[0]);a=np.load(n/'pipeline/integrated/candidate_samples.npz');rev=np.load(n/'pipeline/validation/all/reverse_distances.npz');ref=np.load(n/'data/reference_samples.npz');keys=('wing','horizontal_tail','fuselage','fairing','nacelle','pylon');shells={k:[mesh_shell(g.reshape(65,131,3)) for g in a[k+'_grid']] for k in keys}
p=next(Path('/mnt/data').glob('*.stp'));assert sha256(p)==STEP_HASH;faces,bounds,_=read_cad(p);order=match_faces(bounds,np.array(json.loads((r/'tools/crm_hs/face_signatures.json').read_text())['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order]
result={}
for k in ('fuselage','fairing','nacelle','pylon'):
 from run_pipeline import ADJACENT
 label=rev[k+'_forward_foot_classification'];ix=np.flatnonzero(label=='internal');p=ref[k+'_points'][ix];row={}
 if len(ix):
  best,owner=sampled_fallback(p,(k,*ADJACENT[k]),shells,a);keep=np.isfinite(best);row['fallback']={'input':len(ix),'resolved':int(keep.sum()),'stats_m':statistics(best[keep]) if keep.any() else None}
 d,_,_=reverse_review(k,rev[k+'_points'],rev[k+'_distance_m'],rev[k+'_classification'],faces,bounds,GROUPS);row['reverse']=d;result[k]=row;print(k,json.dumps(row),flush=True);Path('/tmp/crm/v9_replay_results.json').write_text(json.dumps(result,indent=2))

"""CAD-side local feature evaluation from an existing measured model and UV samples."""
import argparse
import json
from pathlib import Path
import numpy as np
from validate_geometry import mesh_shell,classify_exposure,exact_distances,statistics
from junction_diagnostics import reverse_review
from extract_geometry import GROUPS,read_cad,match_faces,sha256,STEP_HASH
HERE=Path(__file__).resolve().parent


def review(folder, health, step, out):
    if sha256(step)!=STEP_HASH:raise ValueError('STEP hash mismatch')
    report=json.loads((folder/'candidate.json').read_text(encoding='utf-8'))
    if sha256(folder/report['model'])!=report['model_sha256'] or sha256(folder/'candidate_samples.npz')!=report['samples_sha256']:
        raise ValueError('Measured model or sample hash mismatch')
    holdout=json.loads((health/'holdout_forward.json').read_text(encoding='utf-8'))
    if holdout['model_sha256']!=report['model_sha256']:raise ValueError('Holdout model hash mismatch')
    if sha256(health/'native_features.npz')!=holdout['feature_samples_sha256']:raise ValueError('Feature samples hash mismatch')
    out.mkdir(parents=True,exist_ok=False)
    faces,bounds,_=read_cad(step);order=match_faces(bounds,np.asarray(json.loads((HERE/'face_signatures.json').read_text())['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order]
    with np.load(folder/'candidate_samples.npz') as raw:
        grid=report['grid'];shells={k:[mesh_shell(g.reshape(grid,2*grid+1,3)) for g in raw[k+'_grid']] for k in report['components']}
    rows={};arrays={}
    with np.load(health/'native_features.npz') as samples:
        for name,key in [('wing_root','wing'),('wing_tip','wing'),('pylon_lower','pylon'),('pylon_upper','pylon')]:
            print('[START] local feature',name,flush=True)
            pts=samples[name+'_points'];ids=[i for i in GROUPS[key] if i!=51];ix=np.asarray(ids)-1
            d,nearest=exact_distances(pts,[faces[i] for i in ix],bounds[ix],True);others=[(f'{k}:{i}',s) for k,g in shells.items() if k!=key for i,s in enumerate(g)];labels,reasons=classify_exposure(pts,others)
            row,proxy,adj=reverse_review(key,pts,d,labels,faces,bounds,GROUPS);row['sample_count']=len(pts);row['region_counts']={k:int((labels==k).sum()) for k in ('exposed','junction','internal','unknown')};row['max_assigned_point_m']=pts[d.argmax()].tolist();row['assigned_all']=statistics(d);rows[name]=row;arrays[name+'_points']=pts;arrays[name+'_uv']=samples[name+'_uv'];arrays[name+'_assigned_m']=d;arrays[name+'_assigned_face']=np.asarray(ids)[nearest];arrays[name+'_classification']=labels;arrays[name+'_reason']=reasons;arrays[name+'_proxy_m']=proxy;arrays[name+'_adjacent_face']=adj
            print(name,json.dumps(row),flush=True)
    np.savez_compressed(out/'feature_distances.npz',**arrays)
    (out/'feature_review.json').write_text(json.dumps({'status':'NOT_VERIFIED','model_sha256':report['model_sha256'],'sampled_shell_closed':{k:[s['closed'] for s in g] for k,g in shells.items()},'scope':'Native local UV samples; equal point weights, not area-weighted. Adjacent trimmed face proxy is not exterior Boolean. No promotion.','regions':rows},indent=2,allow_nan=False)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('candidate','holdout','step','out'):p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();review(a.candidate,a.holdout,a.step,a.out)


if __name__=='__main__':main()

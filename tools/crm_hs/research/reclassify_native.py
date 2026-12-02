"""Reclassify saved native grids and distances without regenerating the model.
Distance values are unchanged; all results are provisional sampled diagnostics.
"""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from validate_geometry import mesh_shell, classify_exposure, statistics, body_projection_diagnostic
from extract_geometry import sha256


def main(run, output):
    candidate=run/'pipeline/integrated'; old=run/'pipeline/validation/all';data=run/'data'
    report=json.loads((candidate/'candidate.json').read_text())
    for p,expected in [(candidate/report['model'],report['model_sha256']), (candidate/'candidate_samples.npz',report['samples_sha256']), (data/'reference_samples.npz',report['reference_samples_sha256'])]:
        if sha256(p)!=expected:raise ValueError(f'Hash mismatch: {p}')
    previous=json.loads((old/'summary.json').read_text());aircraft=json.loads((data/'aircraft.json').read_text())
    if previous['model_sha256']!=report['model_sha256'] or previous['reference_samples_sha256']!=report['reference_samples_sha256']:raise ValueError('Summary provenance mismatch')
    a=np.load(candidate/'candidate_samples.npz');ref=np.load(data/'reference_samples.npz');r=np.load(old/'reverse_distances.npz');out=dict(r);g=report['grid'];keys=list(report['components'])
    shells={k:[mesh_shell(x.reshape(g,2*g+1,3)) for x in a[k+'_grid']] for k in keys}
    def others(k):return [(f'{q}:{i}',s) for q,ss in shells.items() if q!=k for i,s in enumerate(ss)]
    def stat(d,w=None):return statistics(d,w) if len(d) else None
    rows={}
    for k in keys:
        p=r[k+'_points'];d=r[k+'_distance_m'];labels,reasons=classify_exposure(p,others(k))
        if k=='nacelle':
            mask=(labels=='exposed')&np.isin(r[k+'_nearest_face'],[54,56]);labels[mask]='flowpath';reasons[mask]='nearest_inner_cad_face'
        f,fr=classify_exposure(a[k+'_forward_foot'],others(k));w=ref[k+'_weights'];fwd=statistics(a[k+'_forward_m'],w);external=np.isin(labels,['exposed','junction','flowpath']);ext=stat(d[external]);lim=aircraft['tolerances_m'][k]
        def passed(s):return s is not None and all(s[t]<=v for t,v in zip(('rms','p95','max'),lim))
        row=dict(forward=fwd,reverse_all=statistics(d),reverse_regions={t:dict(count=int(np.sum(labels==t)),statistics=stat(d[labels==t])) for t in ['exposed','flowpath','internal','junction','unknown']},reverse_external=ext,forward_target_regions={t:dict(count=int(np.sum(f==t)),area_fraction=float(w[f==t].sum()/w.sum())) for t in ['exposed','internal','junction','unknown']},external_diagnostic_threshold_status=('FAIL' if not passed(fwd) or (ext is not None and not passed(ext)) else 'NOT_VERIFIED' if ext is None or np.any(labels=='unknown') or np.any(np.isin(f,['internal','unknown'])) else 'PASS'))
        rows[k]=row;out[k+'_classification']=labels;out[k+'_reason']=reasons;out[k+'_forward_foot_classification']=f;out[k+'_forward_foot_reason']=fr
        print(k, row['reverse_regions'],row['reverse_external'],flush=True)
    for source,target in [('fuselage','fairing'),('fairing','fuselage')]:
        label,reason=classify_exposure(a[source+'_alternate_forward_foot'],others(target));out[source+'_alternate_forward_classification']=label;out[source+'_alternate_forward_reason']=reason
    ks=['fuselage','fairing'];cat=lambda suffix:np.concatenate([out[k+suffix] for k in ks]);diag,best=body_projection_diagnostic(cat('_forward_distance_m'),cat('_alternate_forward_distance_m'),cat('_forward_foot_classification'),cat('_alternate_forward_classification'),np.concatenate([ref[k+'_weights'] for k in ks]))
    out['body_admissible_candidate_distance_m']=np.where(np.isfinite(best),best,np.nan);out['body_admissible_candidate_resolved']=np.isfinite(best)
    output.mkdir(parents=True,exist_ok=True);np.savez_compressed(output/'reclassified_distances.npz',**out)
    result=dict(status='NOT_VERIFIED',model_sha256=report['model_sha256'],samples_sha256=report['samples_sha256'],source_reverse_sha256=sha256(old/'reverse_distances.npz'),source_summary_sha256=sha256(old/'summary.json'),sampled_shell_closed={k:[s['closed'] for s in ss] for k,ss in shells.items()},components=rows,body_projection=diag,scope='same saved native grids and OCCT distances; distance-based welding and true finite triangle proximity; two-ray sampled parity, not certified exterior union')
    (output/'reclassification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();main(a.run,a.output)

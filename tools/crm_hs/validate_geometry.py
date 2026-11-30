"""Validate a CRM candidate measured by the native builder against trimmed CAD.

No OpenVSP import. Forward distances come from native surface projections;
reverse distances use OCCT point-to-trimmed-face distance, not nearest vertices.
Unresolved OML classification and local features prevent automatic promotion.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from extract_geometry import COMPONENTS, GROUPS, STEP_HASH, read_cad, match_faces, sha256, write_json


def statistics(distance, weights=None):
    d=np.asarray(distance,float)
    w=np.ones(len(d)) if weights is None else np.asarray(weights,float)
    if len(d)==0 or d.shape!=w.shape or np.any(~np.isfinite(d)) or np.any(d<0) or np.any(~np.isfinite(w)) or np.any(w<0) or w.sum()<=0:
        raise ValueError('Distance samples/weights are invalid')
    order=np.argsort(d); cumulative=np.cumsum(w[order])/w.sum()
    q=d[order][np.minimum(np.searchsorted(cumulative,[.5,.95,.99]),len(d)-1)]
    return dict(n=len(d),mean=float(np.average(d,weights=w)),rms=float(np.sqrt(np.average(d*d,weights=w))),
                p50=float(q[0]),p95=float(q[1]),p99=float(q[2]),max=float(d.max()))


def exact_distances(points, faces, bounds):
    """OCCT distance to union of trimmed faces, bbox lower bounds for pruning."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.gp import gp_Pnt
    result=[]
    for p in points:
        lower=np.linalg.norm(np.maximum(np.maximum(bounds[:,:3]-p,p-bounds[:,3:]),0),axis=1)
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float,p*1000))).Vertex()
        best=np.inf
        for i in np.argsort(lower):
            if lower[i]>best+1e-8: break
            op=BRepExtrema_DistShapeShape(vertex,faces[i]); op.Perform()
            if not op.IsDone() or op.NbSolution()==0:
                raise RuntimeError('OCCT nearest-face evaluation failed')
            best=min(best,op.Value()/1000.)
        if not np.isfinite(best): raise RuntimeError('No CAD distance found')
        result.append(best)
    return np.asarray(result)


def plot_comparison(output, arrays, reference, rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(12,9),constrained_layout=True)
    for ax,(i,j,name) in zip(axes.ravel()[:3],[(0,1,'Top'),(0,2,'Side'),(1,2,'Front')]):
        for k in rows:
            p=reference[k+'_points']; q=arrays[k+'_points']
            # CAD is a right-half reference; show its mirror for visualization.
            p=np.concatenate((p,p*[1,-1,1])); ax.scatter(p[:,i],p[:,j],s=.5,c='black',alpha=.5)
            ax.scatter(q[::5,i],q[::5,j],s=.5,c='tab:orange',alpha=.45)
        ax.set_title(name+' (black CAD / orange VSP)');ax.set_aspect('equal');ax.set_xlabel('XYZ'[i]+' [m]');ax.set_ylabel('XYZ'[j]+' [m]')
    ax=axes.ravel()[3]
    for k in rows:
        d=np.sort(arrays[k+'_forward_m'])*1000; ax.plot(d,np.arange(1,len(d)+1)/len(d),label=k)
    ax.set_title('CAD → VSP empirical distance CDF');ax.set_xlabel('Distance [mm]');ax.set_ylabel('Fraction of samples');ax.legend(fontsize=8)
    fig.savefig(output/'comparison.png',dpi=160);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,required=True);parser.add_argument('--candidate',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--step',type=Path,required=True)
    parser.add_argument('--reverse-count',type=int,default=500,help='Independent area-weighted reverse draws per component')
    args=parser.parse_args(); data=args.data.resolve(); candidate=args.candidate.resolve(); output=args.output.resolve()
    if args.reverse_count<100:parser.error('--reverse-count must be >=100')
    aircraft=json.loads((data/'aircraft.json').read_text()); report=json.loads((candidate/'candidate.json').read_text())
    if not report['reloaded'] or '3.50.5' not in report['native_version']:raise ValueError('Native saved/reloaded candidate required')
    if sha256(args.step)!=STEP_HASH or sha256(candidate/report['model'])!=report['model_sha256'] or sha256(data/'manifest.json')!=report['data_manifest_sha256'] or sha256(data/'reference_samples.npz')!=report['reference_samples_sha256']:
        raise ValueError('CAD, model or extraction data hash mismatch')
    output.mkdir(parents=True,exist_ok=False)
    faces,bounds,_=read_cad(args.step.resolve())
    fingerprints=np.array(json.loads(Path(__file__).with_name('face_signatures.json').read_text())['bbox_m']); order=match_faces(bounds,fingerprints)
    faces=[faces[i] for i in order]; bounds=bounds[order]
    rng=np.random.default_rng(731); results={}; table=[]; reverse={}
    with np.load(data/'reference_samples.npz') as reference, np.load(candidate/'candidate_samples.npz') as arrays:
        for key,meta in report['components'].items():
            print('Validating '+key,flush=True)
            ids=GROUPS[key]+(GROUPS['seal'] if key=='fuselage' else [])
            if key=='wing':ids=[i for i in ids if i!=51]
            # Both directions restricted to logical component. Wing/HT inner
            # closure and intersection regions are not certified exposed. The
            # preliminary reverse evaluation retains them rather than hiding
            # a bad mismatch, and cannot automatically be accepted as OML.
            fwd=statistics(arrays[key+'_forward_m'],reference[key+'_weights'])
            p=arrays[key+'_points']; w=arrays[key+'_weights']; keep=(p[:,1]>=-1e-7)&(w>0)
            p,w=p[keep],w[keep]
            if len(p)==0:raise RuntimeError('Missing candidate surface samples')
            idx=rng.choice(len(p),size=args.reverse_count,replace=True,p=w/w.sum()); points=p[idx]
            d=exact_distances(points,[faces[i-1] for i in ids],bounds[np.array(ids)-1]); rev=statistics(d)
            reverse[key+'_points']=points;reverse[key+'_distance_m']=d
            limits=aircraft['tolerances_m'][key]
            def passed(s): return all(s[k]<=limit for k,limit in zip(('rms','p95','max'),limits))
            preliminary='PASS' if passed(fwd) and passed(rev) else 'FAIL'
            symmetry=meta['mirror_grid_max_m']; sym_status='NOT_VERIFIED' if symmetry is None else ('PASS' if symmetry<=aircraft['local_tolerances']['symmetry_m'] else 'FAIL')
            results[key]=dict(status='NOT_VERIFIED',diagnostic_threshold_status=preliminary,forward=fwd,reverse=rev,symmetry_grid=sym_status,mirror_grid_max_m=symmetry,reason='Exposure/hidden closures, local feature verification and sampling convergence outstanding')
            for direction,s in [('cad_to_vsp',fwd),('vsp_to_cad',rev)]:
                table.append(dict(component=key,direction=direction,**s))
        plot_comparison(output,arrays,reference,results)
    np.savez_compressed(output/'reverse_distances.npz',**reverse)
    with (output/'geometry_errors.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(table[0]));writer.writeheader();writer.writerows(table)
    dim={}; b=np.array(aircraft['bbox_m']); refs=dict(length=b[3]-b[0],span=2*b[4],height=b[5]-b[2],tail_span=aircraft['tail_span_m'])
    if set(report['components'])==set(COMPONENTS):
        boxes=np.array([v['bbox_sampled_m'] for v in report['components'].values()]); box=np.r_[boxes[:,:3].min(0),boxes[:,3:].max(0)]
        tail=np.array(report['components']['horizontal_tail']['bbox_sampled_m']); actual=dict(length=box[3]-box[0],span=box[4]-box[1],height=box[5]-box[2],tail_span=tail[4]-tail[1])
        for k,v in refs.items():
            error=abs(actual[k]-v)/v;dim[k]=dict(reference_m=float(v),sampled_m=float(actual[k]),relative_error=float(error),diagnostic_threshold_status='PASS' if error<=aircraft['dimension_tolerances'][k] else 'FAIL',status='NOT_VERIFIED',reason='sampled extrema; convergence not established')
    write_json(output/'summary.json',dict(status='NOT_VERIFIED',components=results,dimensions=dim,
        model_sha256=report['model_sha256'],reference_samples_sha256=report['reference_samples_sha256'],
        not_run=['Independent section/feature comparisons','Nacelle flowpath areas and analysis meshes','Trimmed wetted area','Intersection curves','Sampling convergence','GUI review','VSPAERO/6-force smoke'],
        notes=['Distances are in metres; RMS and percentiles use area weights for forward samples. Reverse draws are area-weighted.',
               'No automatic promotion: unresolved exposure and hidden CAD closures are retained in the diagnostic reverse distances.']))
    print('Diagnostic comparison complete; formal acceptance NOT_VERIFIED.',flush=True)

if __name__=='__main__':main()

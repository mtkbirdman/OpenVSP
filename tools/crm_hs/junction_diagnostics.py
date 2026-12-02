"""Sampled junction candidate diagnostics; not a certified exterior Boolean.

Retain assigned component metrics. A native foot classified as exposed is an
admissible candidate only. Junction/unknown/internal feet do not prove external
exposure. Search nearby sampled surface points only when no exposed native foot
exists. This returns an upper-candidate distance on the sampled surfaces, not
an exact constrained projection. Adjacent trimmed CAD distances are separate
optimistic proxies; never use them to promote or silently pass a model.
"""
from __future__ import annotations
import numpy as np
from scipy.spatial import cKDTree
from run_pipeline import ADJACENT


def exposed_candidates(distances, labels, weights):
    """Select minimum distance among strictly exposed candidates, preserving gaps."""
    from validate_geometry import statistics
    d=np.asarray(distances,float);labels=np.asarray(labels);w=np.asarray(weights,float)
    if d.ndim!=2 or labels.shape!=d.shape or d.shape[1:]!=w.shape or not np.isfinite(d).all() or np.any(d<0) or not np.isfinite(w).all() or np.any(w<0) or w.sum()<=0:
        raise ValueError('Invalid candidate distances, labels or weights')
    allowed=labels=='exposed';best=np.where(allowed,d,np.inf).min(axis=0);known=np.isfinite(best)
    return {'status':'NOT_VERIFIED','unrestricted_neighborhood_min':statistics(d.min(axis=0),w),
            'exposed_candidate_statistics':statistics(best[known],w[known]) if known.any() else None,
            'unresolved_count':int((~known).sum()),'unresolved_area_fraction':float(w[~known].sum()/w.sum())},best


def sampled_fallback(points, targets, shells, arrays, *, neighbors=24):
    """Find actual sampled nodes classified exposed; no interpolation across seams.

    Finite search, possibly misses a closer exterior point. Distances may be
    overestimated due to grid spacing. Keep unresolved as infinity.
    """
    from validate_geometry import classify_exposure
    result=np.full(len(points),np.inf);owner=np.full(len(points),'',dtype='<U24')
    for target in targets:
        nodes=arrays[target+'_grid'].reshape(-1,3)
        # Include independently evaluated native cell midpoints, not just nodes.
        nodes=np.concatenate([nodes,arrays[target+'_points']])
        k=min(neighbors,len(nodes));d,ix=cKDTree(nodes).query(points,k=k)
        d=np.asarray(d).reshape(len(points),k);ix=np.asarray(ix).reshape(len(points),k)
        others=[(f'{key}:{i}',sh) for key,group in shells.items() if key!=target for i,sh in enumerate(group)]
        # Evaluate rank by rank; no need to classify farther points after a hit.
        for rank in range(k):
            selected=np.flatnonzero(d[:,rank]<result)
            if not len(selected):break
            labels,_=classify_exposure(nodes[ix[selected,rank]],others)
            ok=selected[labels=='exposed'];result[ok]=d[ok,rank];owner[ok]=target
    return result,owner


def forward_review(key,arrays,reference,shells,primary_labels):
    from validate_geometry import classify_exposure,statistics
    targets=(key,*ADJACENT[key]);points=reference[key+'_points'];weights=reference[key+'_weights']
    distances=[arrays[key+'_forward_m']];labels=[primary_labels]
    for target in targets[1:]:
        stem=f'{key}_to_{target}'
        others=[(f'{k}:{i}',sh) for k,group in shells.items() if k!=target for i,sh in enumerate(group)]
        lab,_=classify_exposure(arrays[stem+'_foot'],others)
        distances.append(arrays[stem+'_m']);labels.append(lab)
    result,best=exposed_candidates(distances,labels,weights)
    native_known=np.isfinite(best);owner=np.full(len(points),'',dtype='<U24')
    d=np.asarray(distances);lab=np.asarray(labels);chosen=np.where(lab=='exposed',d,np.inf).argmin(axis=0);owner[native_known]=np.asarray(targets)[chosen[native_known]]
    unresolved=np.flatnonzero(~native_known)
    # Search only missing feet to keep this diagnostic bounded.
    if len(unresolved):
        fallback,source=sampled_fallback(points[unresolved],targets,shells,arrays)
        best[unresolved]=fallback;owner[unresolved]=source
    known=np.isfinite(best)
    result.update(targets=list(targets),native_unresolved_count=len(unresolved),fallback_resolved_count=int((known&~native_known).sum()),final_unresolved_count=int((~known).sum()),final_unresolved_area_fraction=float(weights[~known].sum()/weights.sum()),final_exposed_candidate_statistics=statistics(best[known],weights[known]) if known.any() else None,reason='Finite native feet and sampled-node candidates; 5 mm junction/unknown excluded; CAD exposure and continuous exterior union not certified.')
    return result,best,owner


def reverse_review(key,points,assigned,labels,faces,bounds,groups):
    from validate_geometry import exact_distances,statistics
    # Keep exposed, junction and flowpath distinguished; do not reclassify.
    keep=np.isin(labels,['exposed','flowpath','junction']);d=np.full(len(points),np.nan);nearest=np.full(len(points),-1,dtype=int)
    ids=sorted({i for target in ADJACENT[key] for i in groups[target]+(groups['seal'] if target=='fuselage' else [])}-{51})
    if keep.any():
        ix=np.asarray(ids)-1;adj,near=exact_distances(points[keep],[faces[i] for i in ix],bounds[ix],return_faces=True)
        d[keep]=np.minimum(assigned[keep],adj);nearest[keep]=np.where(adj<assigned[keep],np.asarray(ids)[near],-1)
    regions={}
    for name in ('exposed','junction','flowpath'):
        select=labels==name
        regions[name]={'count':int(select.sum()),'assigned':statistics(assigned[select]) if select.any() else None,'adjacent_proxy':statistics(d[select]) if select.any() else None}
    return {'status':'NOT_VERIFIED','adjacent_faces':ids,'regions':regions,'assigned_external':statistics(assigned[keep]) if keep.any() else None,'adjacent_proxy_external':statistics(d[keep]) if keep.any() else None,'reason':'Minimum to assigned and physically adjacent trimmed CAD faces. CAD face exposure not independently established. Never replaces assigned distances.'},d,nearest

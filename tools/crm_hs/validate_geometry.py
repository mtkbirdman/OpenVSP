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

from run_pipeline import input_fingerprint, ADJACENT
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


def exact_distances(points, faces, bounds, return_faces=False):
    """OCCT distance to union of trimmed faces, bbox lower bounds for pruning."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.gp import gp_Pnt
    result=[]; nearest=[]
    for p in points:
        lower=np.linalg.norm(np.maximum(np.maximum(bounds[:,:3]-p,p-bounds[:,3:]),0),axis=1)
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float,p*1000))).Vertex()
        best=np.inf; best_face=-1
        for i in np.argsort(lower):
            if lower[i]>best+1e-8: break
            op=BRepExtrema_DistShapeShape(vertex,faces[i]); op.Perform()
            if not op.IsDone() or op.NbSolution()==0:
                raise RuntimeError('OCCT nearest-face evaluation failed')
            distance=op.Value()/1000.
            if distance<best: best=distance; best_face=i
        if not np.isfinite(best): raise RuntimeError('No CAD distance found')
        result.append(best); nearest.append(best_face)
    return (np.asarray(result),np.asarray(nearest)) if return_faces else np.asarray(result)


def weld_vertices(points, tolerance=1e-7):
    """Deterministic connected components of actual Euclidean-near pairs.

    Transitive welding is a sampled topology diagnostic, not a CAD repair.
    """
    from scipy.spatial import cKDTree
    points=np.asarray(points,float)
    if not np.isfinite(points).all() or tolerance<=0:
        raise ValueError('Invalid weld input')
    parent=np.arange(len(points))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for a,b in cKDTree(points).query_pairs(tolerance, output_type='ndarray'):
        a,b=root(a),root(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    roots=np.array([root(i) for i in range(len(points))])
    _,first,inv=np.unique(roots,return_index=True,return_inverse=True)
    return first,inv


def triangle_distance_squared(point, tri):
    """Squared distance to finite triangles, including edges and vertices."""
    a,b,c=tri[:,0],tri[:,1],tri[:,2]
    ab=b-a;ac=c-a;ap=point-a
    n=np.cross(ab,ac);nn=np.einsum('ij,ij->i',n,n)
    # Barycentric tests of the orthogonal projection using oriented areas.
    u=np.einsum('ij,ij->i',np.cross(ap,ac),n)
    v=np.einsum('ij,ij->i',np.cross(ab,ap),n)
    inside=(nn>0)&(u>=0)&(v>=0)&(u+v<=nn)
    plane=np.full(len(tri),np.inf)
    plane[inside]=np.einsum('ij,ij->i',ap[inside],n[inside])**2/nn[inside]
    for start,end in ((a,b),(b,c),(c,a)):
        edge=end-start;delta=point-start
        den=np.einsum('ij,ij->i',edge,edge)
        t=np.divide(np.einsum('ij,ij->i',delta,edge),den,out=np.zeros_like(den),where=den>0)
        r=delta-np.clip(t,0,1)[:,None]*edge
        plane=np.minimum(plane,np.einsum('ij,ij->i',r,r))
    return plane


def mesh_shell(grid):
    """Weld coincident sampled nodes; require every undirected edge twice.

    No artificial caps. A non-watertight or degenerate sampled shell may not
    hide any points. This tests mesh topology, not smooth-surface validity.
    """
    n,m=grid.shape[:2]
    ij=np.arange(n*m).reshape(n,m)
    a,b,c,d=ij[:-1,:-1],ij[1:,:-1],ij[1:,1:],ij[:-1,1:]
    faces=np.concatenate([np.stack([a,b,c],-1).reshape(-1,3),np.stack([a,c,d],-1).reshape(-1,3)])
    points=grid.reshape(-1,3)
    first,inv=weld_vertices(points)
    faces=inv[faces]; faces=faces[(faces[:,0]!=faces[:,1])&(faces[:,1]!=faces[:,2])&(faces[:,2]!=faces[:,0])]
    tri=points[first][faces]
    good=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)>1e-14
    faces=faces[good];tri=tri[good]
    edges=np.sort(np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]]),axis=1)
    _,count=np.unique(edges,axis=0,return_counts=True)
    closed=bool(len(count) and np.all(count==2))
    return dict(closed=closed,lo=points.min(0),hi=points.max(0),tri=tri,
                tri_lo=tri.min(1),tri_hi=tri.max(1))


def classify_exposure(points, other_shells, margin=.005):
    """Conservative sampled-material diagnostic, never a certified Boolean.

    Closed shells only; two ray directions must agree. Triangle AABB is only a lower-bound filter; actual point-to-triangle
    distance determines proximity. A tube's air passage remains outside
    its material; no filling of open ends or hull-based containment.
    """
    labels=np.full(len(points),'exposed',dtype='<U12')
    reasons=np.full(len(points),'outside_other_sampled_bounds',dtype='<U100')
    directions=np.array([[1.,.317,.173],[.197,1.,.419]])
    directions/=np.linalg.norm(directions,axis=1)[:,None]
    for name,shell in other_shells:
        lo,hi=shell['lo'],shell['hi']
        selected=np.flatnonzero(np.all((points>=lo-margin)&(points<=hi+margin),axis=1))
        tri=shell['tri']; v0=tri[:,0]; e1=tri[:,1]-v0; e2=tri[:,2]-v0
        if shell['closed']:
            rays=[]
            for ray in directions:
                h=np.cross(ray,e2); det=np.einsum('ij,ij->i',e1,h)
                valid=abs(det)>1e-13; inv=np.zeros_like(det);inv[valid]=1/det[valid]
                rays.append((ray,h,valid,inv))
        for i in selected:
            if labels[i]=='internal': continue
            p=points[i]
            if not shell['closed']:
                labels[i]='unknown';reasons[i]='open_sampled_shell:'+name
                continue
            lower=np.maximum(np.maximum(shell['tri_lo']-p,p-shell['tri_hi']),0.)
            near=np.einsum('ij,ij->i',lower,lower)<=margin**2
            if near.any() and np.any(triangle_distance_squared(p,tri[near])<=margin**2):
                if labels[i]!='unknown': labels[i]='junction';reasons[i]='near_sampled_triangle:'+name
                continue
            parity=[]
            for ray,h,valid,inv in rays:
                rel=p-v0; u=inv*np.einsum('ij,ij->i',rel,h)
                q=np.cross(rel,e1); v=inv*np.einsum('ij,j->i',q,ray); t=inv*np.einsum('ij,ij->i',e2,q)
                hits=valid&(u>=-1e-10)&(v>=-1e-10)&(u+v<=1+1e-10)&(t>1e-9)
                # Rays through shared edges are ambiguous; never count them twice.
                if np.any(hits&((u<1e-9)|(v<1e-9)|(1-u-v<1e-9))): parity.append(None)
                else: parity.append(int(hits.sum())%2)
            if parity==[1,1]: labels[i]='internal';reasons[i]='inside_closed_sampled_shell:'+name
            elif parity==[0,0]:
                if labels[i]=='exposed': reasons[i]='outside_closed_sampled_shell:'+name
            else: labels[i]='unknown';reasons[i]='ray_disagreement:'+name
    return labels,reasons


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
        d=arrays[k+'_forward_m']*1000; w=reference[k+'_weights']; order=np.argsort(d)
        ax.plot(d[order],np.cumsum(w[order])/w.sum(),label=k)
    ax.set_title('CAD → VSP empirical distance CDF');ax.set_xlabel('Distance [mm]');ax.set_ylabel('Area-weighted fraction');ax.legend(fontsize=8)
    fig.savefig(output/'comparison.png',dpi=160);plt.close(fig)


def section_loop_areas(segments, origin, normal, weld=2e-5):
    """Areas of closed polylines from section segments. No invented closure."""
    segments=np.asarray(segments,float)
    if len(segments)==0:return None
    nodes=segments.reshape(-1,3);_,first,inv=np.unique(np.round(nodes/weld).astype(np.int64),axis=0,return_index=True,return_inverse=True)
    edges=np.unique(np.sort(inv.reshape(-1,2),axis=1),axis=0);edges=edges[edges[:,0]!=edges[:,1]]
    neighbours={}
    for a,b in edges:
        neighbours.setdefault(int(a),[]).append(int(b));neighbours.setdefault(int(b),[]).append(int(a))
    if not neighbours or any(len(n)!=2 for n in neighbours.values()):return None
    normal=np.asarray(normal,float);normal/=np.linalg.norm(normal);axis=np.eye(3)[np.argmin(abs(normal))];u=np.cross(normal,axis);u/=np.linalg.norm(u);v=np.cross(normal,u)
    visited=set();areas=[]
    for start in neighbours:
        if start in visited:continue
        loop=[start];prev=-1;current=start
        while True:
            nxt=next(i for i in neighbours[current] if i!=prev)
            if nxt==start:break
            if nxt in loop:return None
            loop.append(nxt);prev,current=current,nxt
        visited.update(loop);p=nodes[first[loop]]-origin;x=p@u;y=p@v
        areas.append(float(abs(np.dot(x,np.roll(y,-1))-np.dot(y,np.roll(x,-1)))/2))
    return sorted(areas)


def triangle_section(tri, origin, normal):
    """Triangle-plane intersection; coplanar triangles are unresolved."""
    d=(tri-origin)@normal;segments=[]
    for p,s in zip(tri,d):
        if s.min()>1e-10 or s.max()<-1e-10:continue
        if np.all(abs(s)<1e-10):return None
        hits=[]
        for a,b in ((0,1),(1,2),(2,0)):
            if abs(s[a])<1e-10:hits.append(p[a])
            elif s[a]*s[b]<0:hits.append(p[a]+(p[b]-p[a])*s[a]/(s[a]-s[b]))
        if len(hits)==2 and np.linalg.norm(hits[0]-hits[1])>1e-9:segments.append(hits)
        elif len(hits)>2:return None
    return np.array(segments)


def body_projection_diagnostic(primary, alternate, primary_labels, alternate_labels, weights):
    """Compare only the two available native feet; not constrained union projection.

    An unresolved point is never silently omitted from a reported full statistic.
    Junction is a provisional boundary classification, not certified exposure.
    """
    d=np.asarray([primary,alternate],float)
    labels=np.asarray([primary_labels,alternate_labels])
    accepted=np.isin(labels,['exposed','junction'])
    options=np.where(accepted,d,np.inf)
    best=options.min(0);known=np.isfinite(best);w=np.asarray(weights,float)
    return dict(status='NOT_VERIFIED',unrestricted_min=statistics(d.min(0),w),
                admissible_candidate_statistics=statistics(best[known],w[known]) if known.any() else None,
                unresolved_count=int((~known).sum()),unresolved_area_fraction=float(w[~known].sum()/w.sum()),
                reason='Min of two unconstrained native feet classified by sampled shells; hidden feet rejected. Not exact nearest exposed union; incomplete coverage cannot pass.'),best


def sparse_geometry_diagnostics(key,grids,faces,data,aircraft):
    """Sampled smoothness and intermediate flow areas, not CAD acceptance."""
    rows=[]
    for grid in grids:
        du=np.diff(grid,axis=0);dw=np.diff(grid,axis=1);n=np.cross(du[:,:-1],dw[:-1]);mag=np.linalg.norm(n,axis=2);valid=mag>1e-10
        n=n/np.maximum(mag[:,:,None],1e-10);cos=np.sum(n[:-1]*n[1:],axis=2);mask=valid[:-1]&valid[1:];angles=np.degrees(np.arccos(np.clip(cos[mask],-1,1)))
        rows.append(dict(adjacent_normal_angle_p95_deg=float(np.quantile(angles,.95)) if len(angles) else None,adjacent_normal_angle_max_deg=float(angles.max()) if len(angles) else None,
                         negative_axial_steps=int(np.sum(du[:,:,0]<-1e-6)) if key in ('fuselage','fairing') else None))
    result=dict(status='NOT_VERIFIED',sampled_smoothness=rows,reason='Grid-dependent normal changes; no CAD smoothness or self-intersection proof')
    if key=='fuselage':
        tri=mesh_shell(grids[0])['tri']; cuts=[]
        for x in (53.,57.,60.,61.8,62.5,63.,63.634213,64.,64.5,65.,65.09):
            seg=triangle_section(tri,np.array([x,0.,0.]),np.array([1.,0.,0.]))
            if seg is None or not len(seg):
                cuts.append(dict(x_m=x,status='NOT_VERIFIED'));continue
            p=seg.reshape(-1,3);cuts.append(dict(x_m=x,width_m=float(np.ptp(p[:,1])),height_m=float(np.ptp(p[:,2]))))
        result['aft_section_dimensions']=cuts
        # Diagnostic only, not strict acceptance of native extrema.
        if all('width_m' in row for row in cuts):
            result['aft_width_max_increase_m']=float(max(0.,np.diff([row['width_m'] for row in cuts]).max()))
            result['aft_height_max_increase_m']=float(max(0.,np.diff([row['height_m'] for row in cuts]).max()))
    if key=='nacelle':
        from extract_geometry import section_curves
        design=json.loads((data/'nacelle.json').read_text());records=[]
        # Interior ring planes only, avoiding exact lip/outlet singularities.
        right=max(grids,key=lambda g:float(g[:,:,1].mean()));tri=mesh_shell(right)['tri']
        for s in design['sections']:
            if s['region']!='inner' or not (0.05<s['source_u'][1]<.95*max(r['source_u'][1] for r in design['sections'] if r['region']=='inner')):continue
            origin=np.array(s['centre_m']);from scipy.spatial.transform import Rotation
            normal=Rotation.from_euler('XYZ',s['rotation_deg'],degrees=True).apply([1.,0.,0.])
            curves=section_curves([faces[53],faces[55]],origin,normal,401)
            seg=np.concatenate([np.stack((c[:-1],c[1:]),axis=1) for c in curves]) if curves else []
            cad=section_loop_areas(seg,origin,normal);vs=triangle_section(tri,origin,normal);candidate=section_loop_areas(vs,origin,normal) if vs is not None else None
            record=dict(origin_m=origin.tolist(),cad_loop_areas_m2=cad,candidate_loop_areas_m2=candidate,status='NOT_VERIFIED')
            if cad and candidate and len(cad)==1 and len(candidate)==2:
                err=abs(candidate[0]-cad[0])/cad[0];record.update(relative_error=err,diagnostic_threshold_status='PASS' if err<=aircraft['local_tolerances']['flow_area_relative'] else 'FAIL')
            records.append(record)
        result['intermediate_flow_area_planes']=records
        result['flow_area_note']='Only intermediate planes; sampled VSP mesh smaller loop assumed inner. Inlet/outlet/minimum and passage connectivity NOT_VERIFIED.'
    return result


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
    if report.get('input_fingerprint')!=input_fingerprint(data) or report.get('samples_sha256')!=sha256(candidate/'candidate_samples.npz'):
        raise ValueError('Candidate data or builder fingerprint mismatch; regenerate with this version')
    output.mkdir(parents=True,exist_ok=False)
    faces,bounds,_=read_cad(args.step.resolve())
    fingerprints=np.array(json.loads(Path(__file__).with_name('face_signatures.json').read_text())['bbox_m']); order=match_faces(bounds,fingerprints)
    faces=[faces[i] for i in order]; bounds=bounds[order]
    rng=np.random.default_rng(731); results={}; table=[]; reverse={}; logical_groups={}
    with np.load(data/'reference_samples.npz') as reference, np.load(candidate/'candidate_samples.npz') as arrays:
        shells={}
        grid=report['grid']
        for key in report['components']:
            shells[key]=[mesh_shell(g.reshape(grid,2*grid+1,3)) for g in arrays[key+'_grid']]
        full=set(shells)==set(COMPONENTS)
        shell_status={key:[s['closed'] for s in group] for key,group in shells.items()}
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
            reverse[key+'_half_sampled_area_m2']=np.array(float(w.sum()))
            if len(p)==0:raise RuntimeError('Missing candidate surface samples')
            idx=rng.choice(len(p),size=args.reverse_count,replace=True,p=w/w.sum()); points=p[idx]
            d,nearest=exact_distances(points,[faces[i-1] for i in ids],bounds[np.array(ids)-1],return_faces=True); rev=statistics(d)
            nearest=np.asarray(ids)[nearest]
            if full:
                others=[(f'{k}:{i}',shell) for k,group in shells.items() if k!=key for i,shell in enumerate(group)]
                labels,reasons=classify_exposure(points,others)
            else:
                labels=np.full(len(points),'unknown',dtype='<U12');reasons=np.full(len(points),'standalone_missing_other_components',dtype='<U100')
            # Nearest inner CAD face is a provisional flowpath label, not a
            # proof of channel continuity. Never override junction/unknown.
            if key=='nacelle':
                mask=(labels=='exposed')&np.isin(nearest,[54,56]);labels[mask]='flowpath';reasons[mask]='nearest_inner_cad_face'
            reverse[key+'_classification']=labels;reverse[key+'_reason']=reasons;reverse[key+'_nearest_face']=nearest
            # Check whether the *target* of the corresponding native projection
            # is buried by another Geom. Retain all distances; a hidden foot
            # cannot be used as evidence of successful external reproduction.
            feet=arrays[key+'_forward_foot']
            if full:
                foot_labels,foot_reasons=classify_exposure(feet,others)
            else:
                foot_labels=np.full(len(feet),'unknown',dtype='<U12');foot_reasons=np.full(len(feet),'standalone',dtype='<U100')
            reverse[key+'_forward_foot']=feet;reverse[key+'_forward_foot_classification']=foot_labels;reverse[key+'_forward_foot_reason']=foot_reasons
            # CAD reference exposure is not certified; preserve all forward points.
            cad_labels=np.full(len(reference[key+'_points']),'unknown',dtype='<U12')
            if key=='nacelle': cad_labels[np.isin(reference[key+'_faces'],[54,56])]='flowpath'
            reverse[key+'_forward_classification']=cad_labels
            reverse[key+'_forward_points']=reference[key+'_points']
            reverse[key+'_forward_distance_m']=arrays[key+'_forward_m']
            reverse[key+'_forward_face']=reference[key+'_faces']
            regions={}
            for region in ('exposed','flowpath','internal','junction','unknown'):
                mask=labels==region
                regions[region]=dict(count=int(mask.sum()),area_fraction_estimate=float(mask.mean()),statistics=statistics(d[mask]) if mask.any() else None)
            exposed=np.isin(labels,['exposed','flowpath','junction'])
            external=statistics(d[exposed]) if exposed.any() else None
            fwd_faces={str(int(i)):statistics(arrays[key+'_forward_m'][reference[key+'_faces']==i],reference[key+'_weights'][reference[key+'_faces']==i]) for i in np.unique(reference[key+'_faces'])}
            reverse[key+'_points']=points;reverse[key+'_distance_m']=d
            limits=aircraft['tolerances_m'][key]
            def passed(s): return all(s[k]<=limit for k,limit in zip(('rms','p95','max'),limits))
            preliminary='PASS' if passed(fwd) and passed(rev) else 'FAIL'
            symmetry=meta['mirror_grid_max_m']; sym_status='NOT_VERIFIED' if symmetry is None else ('PASS' if symmetry<=aircraft['local_tolerances']['symmetry_m'] else 'FAIL')
            results[key]=dict(status='NOT_VERIFIED',diagnostic_threshold_status=preliminary,forward=fwd,reverse=rev,reverse_regions=regions,reverse_external_diagnostic=external,external_diagnostic_threshold_status=('FAIL' if not passed(fwd) or (external is not None and not passed(external)) else ('NOT_VERIFIED' if external is None or regions['unknown']['count'] else 'PASS')),forward_by_face=fwd_faces,symmetry_grid=sym_status,mirror_grid_max_m=symmetry,reason='Sampled exposure is provisional; CAD exposure, shell validity, local features and sampling convergence outstanding')
            forward_regions={r:statistics(arrays[key+'_forward_m'][cad_labels==r],reference[key+'_weights'][cad_labels==r]) for r in np.unique(cad_labels)}
            results[key]['forward_regions']=forward_regions
            results[key]['forward_target_regions']={r:dict(count=int(np.sum(foot_labels==r)),area_fraction=float(reference[key+'_weights'][foot_labels==r].sum()/reference[key+'_weights'].sum())) for r in ('exposed','internal','junction','unknown')}
            if results[key]['external_diagnostic_threshold_status']=='PASS' and np.any(np.isin(foot_labels,['internal','unknown'])):
                results[key]['external_diagnostic_threshold_status']='NOT_VERIFIED'
            sq=arrays[key+'_forward_m']**2*reference[key+'_weights'];total=float(sq.sum())
            results[key]['forward_squared_error_fraction_by_face']={str(int(i)):float(sq[reference[key+'_faces']==i].sum()/total) if total else 0. for i in np.unique(reference[key+'_faces'])}
            if full:
                from junction_diagnostics import forward_review, reverse_review
                needed=[f'{key}_to_{target}_m' for target in ADJACENT[key]]
                if all(name in arrays for name in needed):
                    fdiag,best,owner=forward_review(key,arrays,reference,shells,foot_labels)
                    results[key]['junction_forward_candidates']=fdiag
                    reverse[key+'_junction_forward_candidate_m']=best
                    reverse[key+'_junction_forward_candidate_geom']=owner
                rdiag,proxy,neighbor=reverse_review(key,points,d,labels,faces,bounds,GROUPS)
                results[key]['junction_reverse_proxy']=rdiag
                reverse[key+'_junction_reverse_proxy_m']=proxy
                reverse[key+'_junction_reverse_adjacent_face']=neighbor
                results[key]['reverse_unique_coordinate_count']=int(len(np.unique(points,axis=0)))
            if key in ('fuselage','nacelle','pylon','fairing'):
                grids=[g.reshape(grid,2*grid+1,3) for g in arrays[key+'_grid']]
                results[key]['sparse_geometry_diagnostics']=sparse_geometry_diagnostics(key,grids,faces,data,aircraft)
            for direction,region,s in [('cad_to_vsp','all',fwd),('vsp_to_cad','all',rev),*[("vsp_to_cad",r,v['statistics']) for r,v in regions.items() if v['statistics'] is not None]]:
                table.append(dict(component=key,direction=direction,region=region,**s))
        if {'fuselage','fairing'}<=set(results):
            keys=('fuselage','fairing')
            d=np.concatenate([arrays[k+'_forward_m'] for k in keys]);w=np.concatenate([reference[k+'_weights'] for k in keys]);fwd=statistics(d,w)
            d=np.concatenate([reverse[k+'_distance_m'] for k in keys]);w=np.concatenate([np.full(len(reverse[k+'_distance_m']),float(reverse[k+'_half_sampled_area_m2'])/len(reverse[k+'_distance_m'])) for k in keys]);labels=np.concatenate([reverse[k+'_classification'] for k in keys]);external=np.isin(labels,['exposed','junction','flowpath'])
            logical_groups['body']=dict(members=list(keys),forward=fwd,reverse_all=statistics(d,w),reverse_external=statistics(d[external],w[external]) if external.any() else None,status='NOT_VERIFIED',reason='Area-weighted aggregation of assigned CAD-face/Geom distances; not certified nearest external union or intersection-line evaluation')
        if full and all(k+'_alternate_forward_m' in arrays for k in ('fuselage','fairing')):
            keys=('fuselage','fairing');alt_labels=[]
            for source,target in [('fuselage','fairing'),('fairing','fuselage')]:
                feet=arrays[source+'_alternate_forward_foot'];others=[(f'{k}:{i}',sh) for k,group in shells.items() if k!=target for i,sh in enumerate(group)]
                label,reason=classify_exposure(feet,others);alt_labels.append(label)
                reverse[source+'_alternate_forward_foot']=feet;reverse[source+'_alternate_forward_distance_m']=arrays[source+'_alternate_forward_m'];reverse[source+'_alternate_forward_classification']=label;reverse[source+'_alternate_forward_reason']=reason
            diag,best=body_projection_diagnostic(np.concatenate([arrays[k+'_forward_m'] for k in keys]),np.concatenate([arrays[k+'_alternate_forward_m'] for k in keys]),np.concatenate([reverse[k+'_forward_foot_classification'] for k in keys]),np.concatenate(alt_labels),np.concatenate([reference[k+'_weights'] for k in keys]))
            logical_groups['body']['alternate_projection_diagnostic']=diag
            # Unresolved entries remain explicit NaN, never silently included as zero.
            reverse['body_admissible_candidate_distance_m']=np.where(np.isfinite(best),best,np.nan)
            reverse['body_admissible_candidate_resolved']=np.isfinite(best)
        plot_comparison(output,arrays,reference,results)
    np.savez_compressed(output/'reverse_distances.npz',**reverse)
    # Localize the forward deviations without hiding small-area high errors.
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(len(results),2,figsize=(10,3*len(results)),squeeze=False,constrained_layout=True)
    for row,key in enumerate(results):
        points=reverse[key+'_forward_points']; distances=reverse[key+'_forward_distance_m']*1000
        for ax,j,label in zip(axes[row],[1,2],['Y','Z']):
            im=ax.scatter(points[:,0],points[:,j],c=distances,s=8,cmap='viridis',vmin=0)
            ax.set_aspect('equal');ax.set_title(f'{key}: X-{label}');ax.set_xlabel('X [m]');ax.set_ylabel(f'{label} [m]')
            fig.colorbar(im,ax=ax,label='CAD → VSP [mm]')
    fig.savefig(output/'error_locations.png',dpi=150);plt.close(fig)
    with (output/'geometry_errors.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(table[0]));writer.writeheader();writer.writerows(table)
    dim={}; b=np.array(aircraft['bbox_m']); refs=dict(length=b[3]-b[0],span=2*b[4],height=b[5]-b[2],tail_span=aircraft['tail_span_m'])
    if set(report['components'])==set(COMPONENTS):
        boxes=np.array([v['bbox_sampled_m'] for v in report['components'].values()]); box=np.r_[boxes[:,:3].min(0),boxes[:,3:].max(0)]
        tail=np.array(report['components']['horizontal_tail']['bbox_sampled_m']); actual=dict(length=box[3]-box[0],span=box[4]-box[1],height=box[5]-box[2],tail_span=tail[4]-tail[1])
        for k,v in refs.items():
            error=abs(actual[k]-v)/v;dim[k]=dict(reference_m=float(v),sampled_m=float(actual[k]),relative_error=float(error),diagnostic_threshold_status='PASS' if error<=aircraft['dimension_tolerances'][k] else 'FAIL',status='NOT_VERIFIED',reason='sampled extrema; convergence not established')
    write_json(output/'summary.json',dict(status='NOT_VERIFIED',components=results,logical_groups=logical_groups,dimensions=dim,exposure_method='two-ray parity on topologically closed sampled shells; Euclidean vertex weld and finite-triangle distance guard; NOT certified',sampled_shell_closed=shell_status,
        model_sha256=report['model_sha256'],reference_samples_sha256=report['reference_samples_sha256'],
        not_run=['Independent section/feature comparisons','Nacelle flowpath areas and analysis meshes','Trimmed wetted area','Intersection curves','Sampling convergence','GUI review','VSPAERO/6-force smoke'],
        notes=['Distances are in metres; RMS and percentiles use area weights for forward samples. Reverse draws are area-weighted.',
               'All distances are retained. Internal classification uses sampled other-component material only; no coordinate cutoffs. Forward CAD exposure remains unresolved; native projection foot classification is diagnostic and no point is dropped.']))
    print('Diagnostic comparison complete; formal acceptance NOT_VERIFIED.',flush=True)

if __name__=='__main__':main()

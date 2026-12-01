"""Six-section wing-like pylon with explicit CAD side and trim provenance.

The trimmed skin is authoritative. Bounded underlying faces may fill a missing
side, not overwrite a visible side. Closure is provisional, never certified
hidden. All samples remain in the reference V&V dataset.
"""
import numpy as np
from scipy.interpolate import PchipInterpolator

# Identified from the paired side patches of the fixed v04 STEP.
INBOARD={1,4,26,32,35,40,44,60}
OUTBOARD={9,27,34,37,39,47,49,50,58}
RECOVER={9,27,32,34,35,39,40,44}


def hits(curves,x):
    vals=[]
    for curve in curves:
        c=np.asarray(curve)[:,:2];a,b=c[:-1,0],c[1:,0];mask=((a<=x)&(x<=b)|(b<=x)&(x<=a))&(abs(b-a)>1e-12)
        vals.extend((c[:-1,1][mask]+(x-a[mask])/(b[mask]-a[mask])*(c[1:,1]-c[:-1,1])[mask]).tolist())
    return vals


def chordwise_section(trim,base,z):
    """Keep each physical side separate; observed -> underlying -> bounded gap.

    X coordinates of a trimmed boundary alone are NOT treated as a true LE/TE
    if the corresponding underlying side pair is available. No radial closure.
    """
    if not trim:raise ValueError('No observed pylon curve')
    observed=np.concatenate([c for _,c in trim]);p=observed[:,:2]
    groups=[]
    for side in (INBOARD,OUTBOARD):
        groups.append(([c for i,c in trim if i in side],[c for i,c in base if i in side]))
    # The underlying pair can extend the chord only where BOTH sides exist.
    x0,x1=p[:,0].min(),p[:,0].max()
    if all(g[1] for g in groups):
        bb=[np.concatenate(g[1])[:,0] for g in groups]
        x0=min(x0,max(v.min() for v in bb));x1=max(x1,min(v.max() for v in bb))
    chord=x1-x0
    if chord<.1:raise ValueError('Degenerate pylon chord')
    x=x0+chord*(.5-.5*np.cos(np.linspace(0,np.pi,101)));ys=np.full((2,len(x)),np.nan);source=np.full((2,len(x)),'gap',dtype='<U12')
    for j,a in enumerate(x):
        for k,(obs,under) in enumerate(groups):
            for curves,tag in ((obs,'trimmed'),(under,'underlying')):
                vals=hits(curves,a)
                if vals:
                    ys[k,j]=(min if k==0 else max)(vals);source[k,j]=tag;break
    # At the lower boundary both patches can meet at a thin/degenerate edge.
    # Do not silently swap crossed physical side labels. A crossed pair is
    # unresolved and replaced only from neighbouring valid values.
    crossing=np.isfinite(ys).all(axis=0)&(ys[0]>ys[1]+1e-5)
    if np.any(crossing):ys[:,crossing]=np.nan;source[:,crossing]='crossed'
    valid=np.isfinite(ys).all(axis=0);coverage=float(valid.mean())
    if valid.sum()<5:raise ValueError(f'Insufficient paired pylon coverage at z={z}: {valid.sum()}')
    for k in range(2):
        ok=np.isfinite(ys[k]);ys[k]=np.interp(x,x[ok],ys[k,ok])
    # One-side gap filling cannot create extra thickness beyond the observed
    # envelope. A crossing remaining after interpolation is a design failure.
    if np.any(ys[0]>ys[1]+.002):
        raise ValueError(f'Crossed completed pylon sides at z={z}')
    lo,hi=ys;hi=np.maximum(hi,lo)
    # Use measured endpoint Y at each chord end when there is CAD evidence;
    # close to common endpoint only for the missing tip, with a short taper.
    combined=np.concatenate([c for _,c in trim+base]);
    for j,xx in ((0,x0),(-1,x1)):
        near=combined[abs(combined[:,0]-xx)<.003,1]
        y=float(np.mean(near)) if len(near) else float((lo[j]+hi[j])/2)
        if source[0,j]=='gap' or source[1,j]=='gap' or abs(hi[j]-lo[j])<.01:
            lo[j]=hi[j]=y
    # LE must be a shared point for native FileAirfoil. TE may remain finite.
    le=float((lo[0]+hi[0])/2);lo[0]=hi[0]=le;te=float((lo[-1]+hi[-1])/2)
    upper=np.column_stack((x,-lo));lower=np.column_stack((x,-hi));le2=np.array([x0,-le]);te2=np.array([x1,-te]);ec=(te2-le2)/np.linalg.norm(te2-le2);en=np.array([-ec[1],ec[0]]);c=np.linalg.norm(te2-le2)
    def uv(a):
        u=(a-le2)@ec/c;v=(a-le2)@en/c
        # Preserve actual endpoint thickness at TE; normalized abscissa must
        # be strictly increasing. Out-of-domain near-edge points are recorded.
        keep=(u>1e-8)&(u<1-1e-8);uu=np.r_[0,u[keep],1];vv=np.r_[0,v[keep],v[-1]]
        order=np.argsort(uu);uu,vv=uu[order],vv[order];uu,ix=np.unique(uu,return_index=True)
        target=.5-.5*np.cos(np.linspace(0,np.pi,101));return np.c_[target,np.interp(target,uu,vv[ix])]
    up,low=uv(upper),uv(lower)
    if np.any(up[:,1]<low[:,1]-1e-5):raise ValueError(f'Crossed normalized airfoil at z={z}')
    return dict(station_m=float(z),le_m=[float(x0),float(z),float(-le)],chord_m=float(c),twist_deg=float(-np.degrees(np.arctan2(ec[1],ec[0]))),upper=up.tolist(),lower=low.tolist(),source_faces=sorted(set(i for i,_ in trim+base)),provenance='reconstructed',exposure='unknown',two_side_coverage=coverage,source_bbox_y_m=[float(p[:,1].min()),float(p[:,1].max())],width_m=float(np.max(hi-lo)),side_source_counts={tag:int(np.sum(source==tag)) for tag in np.unique(source)},side_sources=source.tolist())


def fit_pylon(faces,bounds):
    from extract_geometry import GROUPS,section_curves,base_face
    ids=GROUPS['pylon'];base_faces={i:base_face(faces[i-1]) for i in RECOVER}
    bbox=np.r_[bounds[np.array(ids)-1,:3].min(0),bounds[np.array(ids)-1,3:].max(0)]
    sections=[];reference=[]
    # Face 37 dominates the measured error. Move one station into its exposed
    # lower junction, without adding stations. Upper endpoint remains provisional.
    for z in [3.17,3.24,3.40,3.70,4.30]:
        print(f'  pylon plane z={z}',flush=True);trim=[];extended=[]
        for i in ids:
            if bounds[i-1,2]-.0002<=z<=bounds[i-1,5]+.0002:
                trim.extend((i,c) for c in section_curves([faces[i-1]],[0,0,z],[0,0,1],201))
            if i in RECOVER and bounds[i-1,2]-.15<=z<=bounds[i-1,5]+.15:
                for c in section_curves([base_faces[i]],[0,0,z],[0,0,1],201):
                    # Reject large extensions outside the total CAD envelope.
                    if np.all(c[:,:2]>=bbox[:2]-.20) and np.all(c[:,:2]<=bbox[3:5]+.20):extended.append((i,c))
        s=chordwise_section(trim,extended,z);sections.append(s)
        reference.append(dict(z_m=z,trimmed=[c.tolist() for _,c in trim],underlying=[c.tolist() for _,c in extended],trimmed_face_ids=[i for i,_ in trim],underlying_face_ids=[i for i,_ in extended]))
    from copy import deepcopy
    last=deepcopy(sections[-1]);last['station_m']=4.454;last['le_m'][1]=4.454;last['provenance']='reconstructed';last['reason']='Provisional upper continuation, not certified hidden';sections.append(last)
    # Edge slopes in the local wing frame are available for an optional
    # explicit blend trial. Avoid changing the validated wing/tail builders.
    z=np.array([s['station_m'] for s in sections]);le=np.array([s['le_m'] for s in sections]);tw=np.radians([s['twist_deg'] for s in sections]);c=np.array([s['chord_m'] for s in sections]);te=le+np.c_[c*np.cos(tw),np.zeros(len(c)),-c*np.sin(tw)]
    for tag,edge in [('LE',le),('TE',te)]:
        slope=PchipInterpolator(z,edge[:,0]).derivative()(z)
        for i,s in enumerate(sections):
            # Use source-derived LE/TE axial sweep; dihedral left at free seed.
            # This is an opt-in blend experiment, not an accepted fit.
            s.setdefault('blend_seed',{})[tag]=dict(sweep_deg=float(np.clip(np.degrees(np.arctan(slope[i])),-88.5,88.5)),strength=1.)
    return dict(sections=sections,representation='pylon_wing_v3',cap_extension_m=0.,source_curves=reference,notes=['Six stations with one moved to Face 37. Explicit physical side labels, trimmed priority, bounded basis completion. Upper continuation and edge blending remain provisional.'])

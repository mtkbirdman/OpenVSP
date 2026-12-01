"""Wing-like pylon design using separate chordwise sides, never radial closure.
Trimmed and underlying CAD curves are retained separately. Hidden closures
remain hypotheses until the integrated model is verified.
"""
import numpy as np


def chordwise_section(curves,z,faces):
    """Bounded side envelope on X, with no extrapolated polar radii."""
    p=np.concatenate(curves)[:,:2];x0,x1=p[:,0].min(),p[:,0].max();chord=x1-x0
    if chord<.1: raise ValueError('Degenerate pylon chord')
    # Intersect each observed polyline with chordwise grid. At a given X, preserve
    # both side extrema; single-sided gaps are filled from neighbouring values.
    x=x0+chord*(.5-.5*np.cos(np.linspace(0,np.pi,81)));lo=np.full(len(x),np.nan);hi=lo.copy()
    for j,a in enumerate(x):
        vals=[]
        for curve in curves:
            c=curve[:,:2];a0,a1=c[:-1,0],c[1:,0];mask=((a0<=a)&(a<=a1)|(a1<=a)&(a<=a0)) & (abs(a1-a0)>1e-12)
            vals.extend((c[:-1,1][mask]+(a-a0[mask])/(a1[mask]-a0[mask])*(c[1:,1]-c[:-1,1])[mask]).tolist())
        if len(vals)>=2 and np.ptp(vals)>1e-5:lo[j],hi[j]=min(vals),max(vals)
    valid=np.isfinite(lo);coverage=float(valid.mean())
    if valid.sum()<8: raise ValueError('Insufficient two-sided pylon coverage')
    for arr in (lo,hi):arr[:]=np.interp(x,x[valid],arr[valid])
    # Close LE and retain a finite TE only where actual two-sided evidence exists.
    le=(lo[0]+hi[0])/2;te=(lo[-1]+hi[-1])/2;lo[0]=hi[0]=le;lo[-1]=hi[-1]=te
    # Wing local frame: +Y span is global +Z, +Z thickness is global -Y.
    upper=np.column_stack((x,-lo));lower=np.column_stack((x,-hi));le2=np.array([x0,-le]);te2=np.array([x1,-te]);ec=(te2-le2)/np.linalg.norm(te2-le2);en=np.array([-ec[1],ec[0]]);c=np.linalg.norm(te2-le2)
    def uv(a):
        u=(a-le2)@ec/c;v=(a-le2)@en/c
        # The sharp reconstructed closure can put tiny near-LE samples before
        # the chord origin. Do not pass a non-monotone file-airfoil abscissa.
        # The unmodified input curves are retained separately for inspection.
        keep=(u>1e-8)&(u<1-1e-8);uu=np.r_[0,u[keep],1];vv=np.r_[0,v[keep],0]
        order=np.argsort(uu);uu,vv=uu[order],vv[order];uu,ix=np.unique(uu,return_index=True)
        target=.5-.5*np.cos(np.linspace(0,np.pi,81))
        return np.c_[target,np.interp(target,uu,vv[ix])].tolist()
    return dict(station_m=float(z),le_m=[float(x0),float(z),float(-le)],chord_m=float(c),twist_deg=float(-np.degrees(np.arctan2(ec[1],ec[0]))),upper=uv(upper),lower=uv(lower),source_faces=faces,provenance='reconstructed',exposure='unknown',two_side_coverage=coverage,source_bbox_y_m=[float(p[:,1].min()),float(p[:,1].max())],width_m=float(np.max(hi-lo)))


def fit_pylon(faces,bounds):
    from extract_geometry import GROUPS,section_curves,base_face
    ids=GROUPS['pylon']; recover={9,27,32,34,35,39,40,44}; base={i:base_face(faces[i-1]) for i in recover}
    sections=[];reference=[]
    for z in [3.17,3.40,3.70,4.02,4.30]:
        print(f'  pylon plane z={z}',flush=True);trim=[];extended=[];used=[]
        for i in ids:
            if bounds[i-1,2]-.15<=z<=bounds[i-1,5]+.15:
                c=section_curves([faces[i-1]],[0,0,z],[0,0,1],151)
                trim.extend(c);used.extend([i]*len(c))
                # Only recover a small list of bounded B-spline sides; never planes.
                if z>=3.65 and i in recover:
                    c2=section_curves([base[i]],[0,0,z],[0,0,1],151)
                    extended.extend(c2)
        curves=trim+extended if extended else trim
        s=chordwise_section(curves,z,sorted(set(used)));sections.append(s)
        reference.append(dict(z_m=z,trimmed=[c.tolist() for c in trim],underlying=[c.tolist() for c in extended]))
    # Upper continuation uses last full section, not a fictitious radial closure.
    # Preserve shape over a short span into the wing; exposure still unknown.
    last=dict(sections[-1]);last['station_m']=4.454;last['le_m']=[last['le_m'][0],4.454,last['le_m'][2]];last['provenance']='reconstructed';sections.append(last)
    return dict(sections=sections,representation='pylon_wing_v2',cap_extension_m=0.,source_curves=reference,notes=['Five observed/recovered cuts plus one provisional wing-side continuation. Piecewise chordwise bounded interpolation; gaps and end closures must be checked against the integrated wing/nacelle.'])

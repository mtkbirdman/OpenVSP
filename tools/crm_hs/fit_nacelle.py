"""Sparse planar analytic ring design from CAD isocurves (no old ring input)."""
import numpy as np
from scipy.spatial.transform import Rotation


def circle_fit(points):
    mat=np.column_stack((2*points,np.ones(len(points))))
    u,v,_=np.linalg.lstsq(mat,np.sum(points**2,axis=1),rcond=None)[0]
    c=np.array([u,v]);r=np.linalg.norm(points-c,axis=1)
    return c,float(r.mean()),float(np.sqrt(np.mean((r-r.mean())**2)))


def fit_nacelle(faces,bounds):
    from OCP.BRep import BRep_Tool
    from OCP.BRepTools import BRepTools
    groups={'outer':[24,36],'inner':[54,56],'lip':[6,31]}
    surfaces={i:BRep_Tool.Surface_s(faces[i-1]) for ids in groups.values() for i in ids}
    u54=BRepTools.UVBounds_s(faces[53])[0];u56=BRepTools.UVBounds_s(faces[55])[1]
    def ring(region,t):
        ids=groups[region]; u={'outer':[t,t],'inner':[1-(1-u54)*t,u56*t],'lip':[t,1-t]}[region]
        p=np.concatenate([np.array([surfaces[i].Value(float(a),float(v)).Coord() for v in np.linspace(0,1,241)])/1000 for i,a in zip(ids,u)])
        mean=p.mean(0);_,_,vh=np.linalg.svd(p-mean,full_matrices=False);normal=vh[-1]*np.sign(vh[-1,0]);ey=np.array([0.,1.,0.]);ey-=normal*np.dot(ey,normal);ey/=np.linalg.norm(ey);ez=np.cross(normal,ey);frame=np.column_stack((normal,ey,ez));local=(p-mean)@frame
        c,r,rms=circle_fit(local[:,1:]);centre=mean+frame[:,1:]@c
        return dict(region=region,source_faces=ids,source_u=list(map(float,u)),centre_m=centre.tolist(),station_m=float(centre[0]),rotation_deg=Rotation.from_matrix(frame).as_euler('XYZ',degrees=True).tolist(),radius_m=r,width_m=2*r,height_m=2*r,type='CIRCLE',circle_rms_m=rms,plane_max_m=float(abs(local[:,0]).max()),provenance='reconstructed',exposure='flowpath' if region=='inner' else 'exposed')
    outer=[ring('outer',t) for t in [0,.12,.38,.7,1]];inner=[ring('inner',t) for t in [0,.16,.42,.72,1]];lip=[ring('lip',t) for t in [.25,.5,.75]]
    sections=outer+inner[::-1]+lip+[dict(outer[0])]
    # Axis-fit screening (necessary but not sufficient for BOR). Retain STACK.
    centres=np.array([s['centre_m'] for s in sections[:-1]]); origin=centres.mean(0);_,_,vh=np.linalg.svd(centres-origin);axis=vh[0]*np.sign(vh[0,0]);offset=np.linalg.norm(np.cross(centres-origin,axis),axis=1)
    # Tangent seeds per ring: estimate local derivative along periodic ring path.
    # Each endpoint has an independent side length; use C0/G1 to avoid forcing
    # incompatible parameter speeds at nonuniformly spaced rings. At the outlet
    # the transition is intentionally unconstrained pending actual trim V&V.
    unique=sections[:-1];n=len(unique); xyz=np.array([s['centre_m'] for s in unique]);rad=np.array([s['radius_m'] for s in unique]);
    for i,s in enumerate(unique):
        prev=(i-1)%n;nxt=(i+1)%n
        if (s['region']=='outer' and i==len(outer)-1) or (s['region']=='inner' and i==len(outer)):
            s['skinning']=dict(continuity=0,symmetry='NONE',sides={},curvature=None);continue
        frame=Rotation.from_euler('XYZ',s['rotation_deg'],degrees=True);l=np.linalg.norm(np.r_[xyz[i]-xyz[prev],rad[i]-rad[prev]]);rr=np.linalg.norm(np.r_[xyz[nxt]-xyz[i],rad[nxt]-rad[i]])
        d=(xyz[i]-xyz[prev])/max(l,1e-8)+(xyz[nxt]-xyz[i])/max(rr,1e-8);dr=(rad[i]-rad[prev])/max(l,1e-8)+(rad[nxt]-rad[i])/max(rr,1e-8);d=frame.inv().apply(d)
        # Use four circumferential cardinal directions; slope sign is checked in native trials.
        radial=np.array([d[2],d[1],-d[2],-d[1]])+dr;cross=np.array([d[1],-d[2],d[1],-d[2]])
        sign=1 if d[0]>=0 else -1
        angle=np.degrees(np.arctan2(radial,sign*np.hypot(d[0],cross)));slew=np.degrees(np.arctan2(sign*cross,sign*d[0]));mag=np.sqrt(d[0]**2+radial**2+cross**2)/2
        s['skinning']=dict(continuity=0,symmetry='NONE',sides={side:dict(angle=angle.tolist(),slew=slew.tolist(),strength=(mag*gap/max(min(l,rr),1e-4)).tolist()) for side,gap in [('L',l),('R',rr)]},curvature=None)
    from copy import deepcopy
    sections[-1]=deepcopy(sections[0])
    sections[0]['skinning']['sides']['L']=deepcopy(sections[0]['skinning']['sides']['R'])
    return dict(sections=sections,representation='sparse_stack_v2',axis_fit=dict(origin_m=origin.tolist(),direction=axis.tolist(),max_centre_residual_m=float(offset.max()),status='SCREEN_ONLY'),notes=['13 independent analytic rings, one loop duplicate. CAD circle/plane fit residuals retained; BOR screening is not a full fit. Outlet and skinning require native V&V.'])

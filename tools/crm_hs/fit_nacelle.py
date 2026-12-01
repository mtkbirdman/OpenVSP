"""Sparse planar analytic ring design from CAD isocurves (no old ring input)."""
import numpy as np
from scipy.spatial.transform import Rotation
from copy import deepcopy


def circle_fit(points):
    mat=np.column_stack((2*points,np.ones(len(points))))
    u,v,_=np.linalg.lstsq(mat,np.sum(points**2,axis=1),rcond=None)[0]
    c=np.array([u,v]);r=np.linalg.norm(points-c,axis=1)
    return c,float(r.mean()),float(np.sqrt(np.mean((r-r.mean())**2)))


def continuous_angles(values, reference):
    """Lift angles onto a common 360-degree branch for native periodic spline.

    Select a physically appropriate common branch; reject ambiguous wrap.
    OpenVSP 3.50.5 Angle/Slew Parm limits are +/-360 degrees.
    """
    a=reference+(np.asarray(values)-reference+180)%360-180
    if np.ptp(a)>=180 or np.any(abs(a)>360):
        raise ValueError('Cannot represent continuous periodic angle branch')
    return a


def native_controls(tangent, frame, gap, scale):
    """Invert source rotation sequence in each cardinal basis.

    Top/Right/Bottom/Left order; bottom and left Slew sign is flipped
    by SkinXSec::GetRib. Tangents are m per unit physical ring-path length.
    """
    local=frame.inv().apply(tangent)
    axial=local[:,0]; radial=np.array([local[0,2],local[1,1],-local[2,2],-local[3,1]])
    cross=np.array([local[0,1],-local[1,2],-local[2,1],local[3,2]])
    sign=1 if np.mean(axial)>=0 else -1
    angle=continuous_angles(np.degrees(np.arctan2(radial,sign*np.hypot(axial,cross))),0 if sign>0 else 180)
    slew=continuous_angles(np.degrees(np.arctan2(sign*cross,sign*axial)),0)*[1,1,-1,-1]
    return dict(angle=angle.tolist(),slew=slew.tolist(),strength=(np.linalg.norm(local,axis=1)*gap/max(scale,1e-4)).tolist())


def ring_points(s):
    frame=Rotation.from_euler('XYZ',s['rotation_deg'],degrees=True)
    return np.array(s['centre_m'])+s['radius_m']*frame.apply([[0,0,1],[0,1,0],[0,0,-1],[0,-1,0]])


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
        return dict(region=region,path_t=float(t),source_faces=ids,source_u=list(map(float,u)),centre_m=centre.tolist(),station_m=float(centre[0]),rotation_deg=Rotation.from_matrix(frame).as_euler('XYZ',degrees=True).tolist(),radius_m=r,width_m=2*r,height_m=2*r,type='CIRCLE',circle_rms_m=rms,plane_max_m=float(abs(local[:,0]).max()),provenance='reconstructed',exposure='flowpath' if region=='inner' else 'exposed')
    outer=[ring('outer',t) for t in [0,.12,.38,.7,1]];inner=[ring('inner',t) for t in [0,.16,.42,.72,1]];lip=[ring('lip',t) for t in [.25,.5,.75]]
    sections=outer+inner[::-1]+lip+[dict(outer[0])]
    # Axis-fit screening (necessary but not sufficient for BOR). Retain STACK.
    centres=np.array([s['centre_m'] for s in sections[:-1]]); origin=centres.mean(0);_,_,vh=np.linalg.svd(centres-origin);axis=vh[0]*np.sign(vh[0,0]);offset=np.linalg.norm(np.cross(centres-origin,axis),axis=1)
    # Local CAD isocurve ring derivatives include centre, radius AND attitude.
    # Endpoint scaling uses the actual nonperiodic StackXSec::GetScale adjacency.
    sections[-1]=deepcopy(sections[0])
    xyz=np.array([s['centre_m'] for s in sections]);rad=np.array([s['radius_m'] for s in sections]);gaps=np.sqrt(np.sum(np.diff(xyz,axis=0)**2,axis=1)+np.diff(rad)**2)
    def derivative(region,t):
        h=.001; a=ring(region,max(0,t-h)); b=ring(region,min(1,t+h))
        dl=np.linalg.norm(np.r_[np.array(b['centre_m'])-a['centre_m'],b['radius_m']-a['radius_m']])
        if dl<1e-9: raise ValueError('Degenerate local ring derivative')
        return (ring_points(b)-ring_points(a))/dl*(-1 if region=='inner' else 1)
    for i,s in enumerate(sections):
        spec=dict(continuity=0,symmetry='NONE',sides={},curvature=None)
        if i in (len(outer)-1,len(outer)):
            s['skinning']=spec;continue  # deliberately free outlet trim
        l=gaps[max(0,i-1)];rr=gaps[min(i,len(gaps)-1)];scale=min(l,rr)
        frame=Rotation.from_euler('XYZ',s['rotation_deg'],degrees=True)
        d=derivative(s['region'],s['path_t'])
        if i==0:
            # GetRib uses L on the first physical end. Only forward interval exists.
            spec['sides']['L']=native_controls(d,frame,rr,rr)
            spec['sides']['R']=deepcopy(spec['sides']['L']);scale=rr
        elif i==len(sections)-1:
            d=derivative('lip',1.)
            spec['sides']['L']=native_controls(d,frame,l,l)
            spec['sides']['R']=deepcopy(spec['sides']['L']);scale=l
        else:
            spec['sides']['L']=native_controls(d,frame,l,scale)
            dr=derivative('lip',0.) if s['region']=='inner' and s['path_t']==0 else d
            spec['sides']['R']=native_controls(dr,frame,rr,scale)
        s['skinning']=spec;s['native_scale_m']=float(scale);s['derivative_source']='local CAD isocurve circle/frame fit'
    return dict(sections=sections,representation='sparse_stack_v3',axis_fit=dict(origin_m=origin.tolist(),direction=axis.tolist(),max_centre_residual_m=float(offset.max()),status='SCREEN_ONLY'),notes=['13 independent analytic rings, one duplicate. Local isocurve derivatives include frame rotation; continuous angle branch and physical endpoint scale. Outlet and periodic seam require native derivative V&V.'])

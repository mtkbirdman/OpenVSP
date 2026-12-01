"""Sparse FUSELAGE design from actual CAD sections, not the legacy XSec list.
GeneralFuseXSec::UpdateCurve defines two cubic Beziers per half section.
The fitted shape and derivative estimates are seeds, not native V&V results.
"""
import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from scipy.interpolate import PchipInterpolator


def general_fuse(width, height, params, n=101):
    """OpenVSP GeneralFuse half-section, top to bottom, local Y/Z (metres)."""
    loc, top, bot, up, low = params
    a=np.array([0.,height/2]); b=np.array([width/2,loc*height/2]); c=np.array([0.,-height/2])
    t=np.linspace(0,1,n)[:,None]; q=1-t
    def bez(p): return q**3*p[0]+3*q*q*t*p[1]+3*q*t*t*p[2]+t**3*p[3]
    return np.vstack((bez([a,a+[top*width/3,0],b+[0,up*height/3],b]),
                      bez([b,b-[0,low*height/3],c+[bot*width/3,0],c])[1:]))


def half_section(points):
    """Retain observed half outline; interpolate gaps in Cartesian coordinates.
    The recorded gap is not proof that the interpolated part is hidden.
    """
    p=np.asarray(points,float); p=p[p[:,0]>=-1e-6]; p[:,0]=np.maximum(p[:,0],0)
    lo,hi=p[:,1].min(),p[:,1].max(); zc=(lo+hi)/2
    p=p-[0,zc]; angle=np.arctan2(p[:,1],p[:,0]); order=np.argsort(angle)
    angle,p=angle[order],p[order]; angle,idx=np.unique(np.round(angle,9),return_index=True); p=p[idx]
    if len(p)<4: raise ValueError('Insufficient body outline')
    # Explicit centreline completion at the ends; do not extrapolate radius.
    angles=np.r_[-np.pi/2,angle,np.pi/2]; pts=np.vstack(([0,lo-zc],p,[0,hi-zc])); angles,ix=np.unique(angles,return_index=True);pts=pts[ix]
    target=np.linspace(-np.pi/2,np.pi/2,81)
    half=np.column_stack([np.interp(target,angles,pts[:,j]) for j in range(2)])
    half[0]=[0,lo-zc];half[-1]=[0,hi-zc]
    return zc,half,float(np.degrees(np.diff(angles).max()))


def fit_section(points, station, faces):
    zc,half,gap=half_section(points); width=2*half[:,0].max();height=np.ptp(half[:,1]);
    target=half
    # Fit cubic control lengths and maximum-width height with fixed vertical tangents.
    # Symmetric point-to-polyline proxy uses dense samples, not native distance.
    def residual(p):
        curve=general_fuse(width,height,p,151)
        return np.r_[cKDTree(curve).query(target)[0],cKDTree(target).query(curve[::4])[0]*.3]
    loc=2*half[np.argmax(half[:,0]),1]/height
    opt=least_squares(residual,[np.clip(loc,-.8,.8),.83,.83,.83,.83],bounds=([-0.95,.05,.05,.05,.05],[.95,2,2,2,2]),max_nfev=80,diff_step=.002)
    gf=general_fuse(width,height,opt.x,501); err=cKDTree(gf).query(target)[0]
    # Circle and ellipse use the same measured centre and dimensions.
    a=np.linspace(-np.pi/2,np.pi/2,1001); ellipse=np.c_[width/2*np.cos(a),height/2*np.sin(a)]
    ee=cKDTree(ellipse).query(target)[0]
    kind='GENERAL_FUSE'; parms=dict(zip(['MaxWidthLoc','TopStr','BotStr','UpStr','LowStr'],map(float,opt.x)))
    parms.update(TopTanAngle=90.,BotTanAngle=90.,CornerRad=0.)
    if ee.max()<.004:
        kind='CIRCLE' if abs(width-height)<.002 else 'ELLIPSE';parms={}
        if kind=='CIRCLE': width=height=(width+height)/2
    elif err.max()>.008:
        # Local exception: a compact measured outline rather than adding axial stations.
        kind='FILE_FUSE';parms={}
    # FileFuse convention starts at +Y, then clockwise (toward -Z).
    ring=np.vstack((half[40::-1],half[1:]*[-1,1],half[-2:40:-1]))
    # Remove the duplicate closure point, if present.
    if np.linalg.norm(ring[0]-ring[-1])<1e-9: ring=ring[:-1]
    # Arc-length resampling preserves Cartesian gap closure; 64 points only.
    closed=np.vstack((ring,ring[0])); dist=np.r_[0,np.cumsum(np.linalg.norm(np.diff(closed,axis=0),axis=1))]
    t=np.linspace(0,dist[-1],64,endpoint=False);ring=np.column_stack([np.interp(t,dist,closed[:,j]) for j in range(2)])
    # Anchor cardinal features exactly for derivative initialization.
    anchors=np.array([[0,height/2],[half[:,0].max(),half[np.argmax(half[:,0]),1]],[0,-height/2]])
    return dict(station_m=float(station),centre_2d_m=[0.,float(zc)],width_m=float(width),height_m=float(height),type=kind,shape_parms=parms,
                points_2d_m=ring.tolist() if kind=='FILE_FUSE' else [],anchors_yz_m=(anchors+[0,zc]).tolist(),source_faces=faces,
                max_angular_gap_deg=gap,section_proxy_max_m=float(min(ee.max(),err.max())),provenance='reconstructed' if gap>8 else 'cad',exposure='unknown')


def skinning(sections):
    """PCHIP derivatives of cardinal meridians; one-sided strength accounts for
    the unit U interval. Sign convention: positive Angle toward radial outward.
    Native derivative checks are required before accepting the seed.
    """
    x=np.array([s['station_m'] for s in sections]); anchor=np.array([s['anchors_yz_m'] for s in sections]); d=PchipInterpolator(x,anchor,axis=0).derivative()(x)
    centre=np.array([[s['station_m'],*s['centre_2d_m']] for s in sections]); wh=np.array([[s['width_m'],s['height_m']] for s in sections]); scales=np.sqrt(np.sum(np.diff(centre,axis=0)**2,axis=1)+np.max(np.diff(wh,axis=0)**2,axis=1)/4)
    for i,s in enumerate(sections):
        scale=max(1e-4,min(scales[max(0,i-1):min(len(scales),i+1)])); radial=np.array([d[i,0,1],d[i,1,0],-d[i,2,1]])
        cross=np.array([0.,-d[i,1,1],0.]); angles=np.degrees(np.arctan2(radial,np.hypot(1,cross))); slews=np.degrees(np.arctan(cross))
        # C0 with equal directions but different derivative lengths across unequal intervals (G1 seed).
        sides={}
        for side,dx in [('L',x[i]-x[i-1] if i else x[1]-x[0]),('R',x[i+1]-x[i] if i<len(x)-1 else x[-1]-x[-2])]:
            sides[side]=dict(angle=angles.tolist(),slew=slews.tolist(),strength=(dx*np.sqrt(1+radial**2+cross**2)/scale).tolist())
        # Exact barrel has zero slope and zero curvature; keep both segment speeds.
        if 12.573-1e-5<=x[i]<=19.78866+1e-5:
            for side in sides.values():
                side['angle']=[0.]*3;side['slew']=[0.]*3;side['strength']=[side['strength'][0]]*3;side['curvature']=[0.]*3
            symmetry='ALL'
        else: symmetry='RL'
        s['skinning']=dict(continuity=0,symmetry=symmetry,sides=sides,curvature=None)
        if s['type']=='POINT':
            # Tangent at smooth nose/tail lies in the cross-section plane. Seed only.
            sign=1 if i==0 else -1
            for side in sides.values(): side['angle']=[90.*sign]*3;side['slew']=[0.]*3;side['strength']=[1.]*3
    return sections


def fit_fuselage(faces,bounds):
    from extract_geometry import GROUPS, section_curves, base_face
    ids=GROUPS['fuselage']; xmin=min(bounds[i-1,0] for i in ids);xmax=max(bounds[i-1,3] for i in ids)
    working={i:(base_face(faces[i-1]) if i==29 else faces[i-1]) for i in ids}
    stations=[xmin,3.429,4.979,6.147,12.573,19.78866,23.093,31.5,40.918,43.525,53.,61.8,xmax]
    sections=[]
    for j,x in enumerate(stations):
        print(f'  sparse body station {j+1}/{len(stations)} x={x:.4f}',flush=True)
        cut=np.clip(x,xmin+.0005,xmax-.0005)
        use=[i for i in ids if bounds[i-1,0]-.0002<=cut<=bounds[i-1,3]+.0002]
        if 12.573-1e-5<=x<=19.78866+1e-5:
            r=3.0988;zc=5.616956; s=dict(station_m=x,centre_2d_m=[0,zc],width_m=2*r,height_m=2*r,type='CIRCLE',shape_parms={},points_2d_m=[],anchors_yz_m=[[0,zc+r],[r,zc],[0,zc-r]],source_faces=[30],provenance='cad',exposure='exposed')
        else:
            curves=section_curves([working[i] for i in use],[cut,0,0],[1,0,0],201)
            if not curves: raise RuntimeError(f'No body cut at {cut}')
            s=fit_section(np.concatenate(curves)[:,1:],x,use)
            if j in (0,len(stations)-1):
                z=s['centre_2d_m'][1];s.update(type='POINT',width_m=0.,height_m=0.,points_2d_m=[],shape_parms={},anchors_yz_m=[[0,z]]*3,provenance='reconstructed')
        sections.append(s)
    return dict(sections=skinning(sections),representation='sparse_fuselage_v2',notes=['13 representative CAD cuts; Face 29 underlying surface used for hidden continuation; seal remains independent reference. End closure and gap interpolation provisional.'])

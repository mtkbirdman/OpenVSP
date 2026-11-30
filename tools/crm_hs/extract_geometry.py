"""Extract the fixed NASA CRM v04 data (OCP, NumPy, SciPy). No OpenVSP import.

The CAD contains trimmed surfaces, not independent watertight parts. The output
is a candidate reconstruction dataset, with explicit labels for missing regions.
All stored lengths are metres, except normalized airfoil coordinates.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

COMPONENTS = ('wing', 'horizontal_tail', 'fuselage', 'nacelle', 'pylon')
STEP_HASH = 'e9fa944f0161587088d025a90d28b346467a44c667176e53ceee58e1c260ab3d'
IGES_HASH = 'cd99b1184429d2002858cd2d9d98380d475824470ab9ebab88daf2480441f27b'
NASA_URL = 'https://www.nasa.gov/common_research_model/high-speed-crm/geometry/'
# Face IDs in the verified STEP reader order. Bounding-box fingerprints in
# face_signatures.json make the classification independent of reader ordering.
GROUPS = {'wing': [2,8,12,15,18,19,43,46,48,51],
          'horizontal_tail': [3,22,28,42,45,57,59],
          'nacelle': [6,24,31,36,54,56],
          'pylon': [1,4,9,26,27,32,34,35,37,39,40,44,47,49,50,58,60],
          'seal': [33]}
GROUPS['fuselage'] = [i for i in range(1,62) if not any(i in v for v in GROUPS.values())]
WING_ETA = np.array([0,.10,.15,.20,.25,.30,.35,.37,.40,.45,.50,.55,.60,.65,.70,.75,.80,.85,.90,.95,1.])
# Table 2, AIAA 2008-6919, first two defining sections (inch, degree).
ROOT = [(0.,904.294,174.126,536.181,6.7166,.1542,.0003,.0010),
        (.10,989.505,175.722,468.511,4.4402,.1380,.0012,.0011)]
NAMES = dict(zip(COMPONENTS, ('Main Wing','Horizontal Tail','Fuselage','Nacelle','Pylon')))


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+'\n', encoding='utf-8')


def sha256(path):
    with path.open('rb') as stream:
        digest=hashlib.sha256()
        for block in iter(lambda:stream.read(1024*1024),b''):
            digest.update(block)
        return digest.hexdigest()


def read_cad(path):
    from OCP.STEPControl import STEPControl_Reader
    from OCP.IGESControl import IGESControl_Reader
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopoDS import TopoDS
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    reader = STEPControl_Reader() if path.suffix.lower() in ('.stp','.step') else IGESControl_Reader()
    if reader.ReadFile(str(path)) != IFSelect_RetDone or not reader.TransferRoots():
        raise RuntimeError(f'CAD import failed: {path}')
    shape = reader.OneShape()
    faces, bounds, types = [], [], []
    ex = TopExp_Explorer(shape, TopAbs_FACE)
    while ex.More():
        face = TopoDS.Face_s(ex.Current())
        box = Bnd_Box()
        BRepBndLib.AddOptimal_s(face, box, False, False)
        faces.append(face)
        bounds.append(np.array(box.Get()) / 1000.)  # OCCT mm -> m
        types.append(str(BRepAdaptor_Surface(face).GetType()).split('.')[-1])
        ex.Next()
    return faces, np.array(bounds), types


def match_faces(bounds, expected, tolerance=.0002):
    """Match six-coordinate geometric fingerprints; reject ambiguous/missing faces."""
    if bounds.shape != expected.shape:
        raise ValueError('Unexpected CAD face count')
    cost = np.max(np.abs(expected[:,None,:]-bounds[None,:,:]), axis=2)
    row, col = linear_sum_assignment(cost)
    if np.max(cost[row,col]) > tolerance:
        raise ValueError(f'CAD face signature mismatch: {np.max(cost[row,col]):.6g} m')
    if np.any(np.sum(cost <= tolerance, axis=1) != 1):
        raise ValueError('Ambiguous CAD face signatures; inspect mapping manually')
    return col


def base_face(face):
    from OCP.BRep import BRep_Tool
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    surface = BRep_Tool.Surface_s(face)
    return BRepBuilderAPI_MakeFace(surface, *surface.Bounds(), 1e-7).Face()


def section_curves(faces, origin, normal, count=201):
    """Sample individual CAD plane-section edges, retaining their endpoints."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
    from OCP.gp import gp_Pln, gp_Pnt, gp_Dir
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    plane = gp_Pln(gp_Pnt(*(np.array(origin)*1000)), gp_Dir(*normal))
    curves = []
    for face in faces:
        op = BRepAlgoAPI_Section(face, plane, False)
        op.Build()
        if not op.IsDone():
            raise RuntimeError('CAD plane section failed')
        ex = TopExp_Explorer(op.Shape(), TopAbs_EDGE)
        while ex.More():
            curve = BRepAdaptor_Curve(TopoDS.Edge_s(ex.Current()))
            a, b = curve.FirstParameter(), curve.LastParameter()
            # Cluster at both endpoints (LE/TE and patch boundaries).
            t = a + (b-a)*(.5-.5*np.cos(np.linspace(0,np.pi,count)))
            pts = np.array([curve.Value(float(u)).Coord() for u in t])/1000.
            if np.linalg.norm(np.ptp(pts,axis=0)) > 1e-7:
                curves.append(pts)
            ex.Next()
    return curves


def normalize_airfoil(upper, lower):
    """LE and TE are the boundary endpoints, not min/max of all sampled X."""
    upper = np.asarray(upper, float)
    lower = np.asarray(lower, float)
    upper = upper if upper[0,0] < upper[-1,0] else upper[::-1]
    lower = lower if lower[0,0] < lower[-1,0] else lower[::-1]
    le = (upper[0]+lower[0])/2
    te = (upper[-1]+lower[-1])/2
    chord = np.linalg.norm(te-le)
    if chord <= 0 or np.linalg.norm(upper[0]-lower[0]) > .002:
        raise ValueError('Invalid airfoil leading-edge closure')
    ec = (te-le)/chord
    en = np.array([-ec[2],0.,ec[0]])
    uv = [np.column_stack(((p-le)@ec/chord,(p-le)@en/chord)) for p in (upper,lower)]
    if np.mean(uv[0][:,1]) < np.mean(uv[1][:,1]):
        uv.reverse(); upper,lower = lower,upper
    return dict(station_m=float(le[1]), le_m=le.tolist(), te_m=te.tolist(), chord_m=float(chord),
                twist_deg=float(-np.degrees(np.arctan2(ec[2],ec[0]))),
                upper=uv[0].tolist(), lower=uv[1].tolist(),
                te_upper_m=upper[-1].tolist(), te_lower_m=lower[-1].tolist(),
                te_thickness_m=float(np.linalg.norm(upper[-1]-lower[-1])),
                chord_axis=ec.tolist(), normal_axis=en.tolist())


def wing_section(faces, ids, y, bounds, nominal_y=None):
    curves = [section_curves([faces[i-1]], [0.,y,0.], [0.,1.,0.]) for i in ids]
    if any(not c for c in curves):
        raise RuntimeError(f'Missing airfoil boundary at Y={y:.6f}, faces={ids}')
    # Some CAD plane intersections split the chordwise curve. Connect all
    # pieces by matching endpoints; do not silently drop the leading edge.
    points = []
    for pieces in curves:
        pieces = [p if p[0,0]<p[-1,0] else p[::-1] for p in pieces]
        pieces.sort(key=lambda p:p[0,0])
        chain = pieces[0]
        for piece in pieces[1:]:
            gap = np.linalg.norm(chain[-1]-piece[0])
            if gap > .002:
                raise ValueError(f'Airfoil curve gap {gap:.6g} m at y={y:.6g}')
            chain = np.vstack((chain,piece[1:]))
        points.append(chain)
    if nominal_y is not None:
        for p in points: p[:,1] = nominal_y
    s = normalize_airfoil(*points)
    s.update(provenance='cad' if nominal_y is None else 'reconstructed', exposure='exposed',
             source_faces=list(ids), sample_y_m=float(y))
    return s


def reconstructed_root(section, row):
    """Hidden root: nearby section thickness/camber adjusted to Table 2.

    Not claimed to reproduce the original missing airfoil. Preserve the finite
    trailing edge and match the root planform and twist separately.
    """
    eta,x,z,cplan,twist,thick,camber,te_ratio = row
    c = cplan*.0254/np.cos(np.radians(twist))
    t = np.linspace(0,np.pi,201); xq = .5-.5*np.cos(t)
    up,lo = [np.asarray(section[k]) for k in ('upper','lower')]
    uz,lz = [np.interp(xq, p[np.argsort(p[:,0]),0], p[np.argsort(p[:,0]),1]) for p in (up,lo)]
    mean = (uz+lz)/2; half = (uz-lz)/2
    mean *= camber/max(np.max(np.abs(mean)),1e-10)
    half *= thick/max(2*np.max(half),1e-10)
    half += (te_ratio/2-half[-1])*xq**8
    le = np.array([x,eta*1156.75,z])*.0254
    ec = np.array([np.cos(np.radians(twist)),0.,-np.sin(np.radians(twist))])
    en = np.array([-ec[2],0.,ec[0]])
    upper = le + c*(xq[:,None]*ec+(mean+half)[:,None]*en)
    lower = le + c*(xq[:,None]*ec+(mean-half)[:,None]*en)
    s = normalize_airfoil(upper,lower)
    s.update(provenance='reconstructed', exposure='internal' if eta==0 else 'unknown',
             source_faces=section['source_faces'], reason='Table 2 planform/twist; nearby CAD thickness/camber scaled; original hidden airfoil unavailable')
    return s


def extract_wing(faces,bounds,tail=False):
    if tail:
        ids=[42,57]; base = {i:base_face(faces[i-1]) for i in ids}
        working = list(faces)
        for i,f in base.items(): working[i-1]=f
        span=420*.0254; stations=np.linspace(0,span,11)
        sections=[]
        for y in stations:
            ycut = np.clip(y, .00001, span-.00001)
            sections.append(wing_section(working,ids,ycut,bounds,float(y) if y!=ycut else None))
        return dict(sections=sections, nominal_semispan_m=span, cap_extension_m=.053985,
                    notes=['Untrimmed tail surfaces; root and tip boundary evaluated just inside domain; seal is separate unresolved face.'])
    working = list(faces)
    for i in [2,8,12,15]: working[i-1]=base_face(faces[i-1])
    span=1156.75*.0254; sections=[]
    # The inner and outer wing patches meet at Y=427.999 in (rounding in Table 2).
    kink=427.999*.0254
    stations=sorted(set([float(e*span) for e in WING_ETA[2:]]+[3.07,3.2,3.4,3.6,3.8, kink]))
    # Avoid a virtually duplicate 37% station (about 0.04 mm apart).
    stations=[y for y in stations if not (abs(y-kink)<.001 and y!=kink)]
    for y in stations:
        ids=[8,15] if y <= kink else [2,12]
        ycut = min(y,kink-.0005) if y<=kink else min(y,span-.00001)
        sections.append(wing_section(working,ids,ycut,bounds,float(y) if y!=ycut else None))
    near=min(sections,key=lambda s:abs(s['station_m']-.15*span))
    sections=[reconstructed_root(near,row) for row in ROOT]+sections
    return dict(sections=sections, nominal_semispan_m=span, cap_extension_m=.078705,
                notes=['Root at 0% and 10% reconstructed; additional root-adjacent CAD stations; cap trial required.'])


def radial_ring(points, centre=None, half=False, count=160):
    """Resample a star-shaped section in the local 2-D plane.

    The closure/interpolation of missing angular sectors is explicit in metadata.
    Start at +u and proceed clockwise, the FileFuse convention.
    """
    points=np.asarray(points,float)
    if half:
        points=np.concatenate((points,points*[-1,1]))
    if centre is None:
        centre=(points.max(0)+points.min(0))/2
    p=points-centre
    angle=np.arctan2(p[:,1],p[:,0]); radius=np.linalg.norm(p,axis=1)
    order=np.argsort(angle); angle,radius=angle[order],radius[order]
    unique, ix=np.unique(np.round(angle,9),return_index=True)
    angle,radius=angle[ix],radius[ix]
    max_gap=float(np.degrees(np.max(np.diff(np.r_[angle,angle[0]+2*np.pi]))))
    target=-np.linspace(0,2*np.pi,count,endpoint=False)
    r=np.interp(target,angle,radius,period=2*np.pi)
    ring=np.column_stack((r*np.cos(target),r*np.sin(target)))
    # FileFuse requires data centered at bounding-box midpoint.
    offset=(ring.max(0)+ring.min(0))/2
    ring-=offset; centre=np.asarray(centre)+offset
    return dict(centre_2d_m=centre.tolist(),points_2d_m=ring.tolist(),
                width_m=float(np.ptp(ring[:,0])),height_m=float(np.ptp(ring[:,1])),
                max_angular_gap_deg=max_gap,
                provenance='reconstructed' if max_gap>8 else 'cad')


def extract_fuselage(faces,bounds):
    ids=GROUPS['fuselage']+GROUPS['seal']
    xmin=min(bounds[i-1,0] for i in ids); xmax=max(bounds[i-1,3] for i in ids)
    # Dense near nose and tail; sample each patch boundary slightly to either side.
    stations=np.unique(np.r_[np.linspace(xmin+.001,xmax-.001,65),
        xmin+np.geomspace(.001,3.,15), xmax-np.geomspace(.001,3.,15)])
    sections=[]
    for x in stations:
        use=[i for i in ids if bounds[i-1,0]-.0001<=x<=bounds[i-1,3]+.0001]
        curves=section_curves([faces[i-1] for i in use],[x,0.,0.],[1.,0.,0.],101)
        if not curves: continue
        points=np.concatenate(curves)[:,1:]
        s=radial_ring(points,centre=np.array([0.,(points[:,1].max()+points[:,1].min())/2]),half=True)
        s.update(station_m=float(x),source_faces=use,exposure='unknown' if s['provenance']=='reconstructed' else 'exposed')
        sections.append(s)
    if len(sections)<30: raise RuntimeError('Too few fuselage sections')
    # Point closure is a candidate; compare the actual CAD end geometry in V&V.
    for x,s in [(xmin,sections[0]),(xmax,sections[-1])]:
        s0=dict(station_m=float(x),centre_2d_m=s['centre_2d_m'],points_2d_m=[],width_m=0.,height_m=0.,
                source_faces=s['source_faces'],provenance='reconstructed',exposure='unknown',reason='end closure extrapolated from nearest CAD section')
        sections.append(s0)
    return dict(sections=sorted(sections,key=lambda s:s['station_m']), notes=['Half-section mirrored; radial closure across missing sectors is provisional; includes seal candidate.'])


def circle_fit(points):
    points=np.asarray(points,float)
    mat=np.column_stack((2*points,np.ones(len(points))))
    u,v,k=np.linalg.lstsq(mat,np.sum(points**2,axis=1),rcond=None)[0]
    centre=np.array([u,v]); r=np.linalg.norm(points-centre,axis=1)
    return centre,float(r.mean()),float(np.sqrt(np.mean((r-r.mean())**2)))


def extract_nacelle(faces,bounds):
    """Extract full CAD isoparametric rings in fitted local planes.

    Global-X cuts near a tilted lip/outlet can yield only arcs. The two half
    patches share a circumferential coordinate and their streamwise parameters
    are oriented oppositely for the lip and inner duct. Retain the full loop,
    including the actual inlet-lip surface, with measured plane residuals.
    """
    from OCP.BRep import BRep_Tool
    from OCP.BRepTools import BRepTools
    from scipy.spatial.transform import Rotation
    outer=[24,36]; inner=[54,56]; lip=[6,31]
    ids=outer+inner+lip
    surfaces={i:BRep_Tool.Surface_s(faces[i-1]) for i in ids}
    xmin=min(bounds[i-1,0] for i in ids); xmax=max(bounds[i-1,3] for i in ids)
    def ring(group,parameters,region):
        points=np.concatenate([np.array([surfaces[i].Value(float(u),float(v)).Coord() for v in np.linspace(0,1,241)])/1000. for i,u in zip(group,parameters)])
        # Planar least-squares section; X-positive normal. Frame orientation
        # is deterministic and close to the aircraft axes.
        mean=points.mean(0); _,_,vh=np.linalg.svd(points-mean,full_matrices=False)
        normal=vh[-1]; normal*=np.sign(normal[0]); ey=np.array([0.,1.,0.]); ey-=normal*np.dot(ey,normal); ey/=np.linalg.norm(ey); ez=np.cross(normal,ey)
        frame=np.column_stack((normal,ey,ez))
        local=(points-mean)@frame
        centre,r,rms=circle_fit(local[:,1:]); s=radial_ring(local[:,1:],centre=centre)
        centre3=mean+frame[:,1:]@np.array(s['centre_2d_m'])
        s.update(station_m=float(centre3[0]),centre_m=centre3.tolist(),rotation_deg=Rotation.from_matrix(frame).as_euler('XYZ',degrees=True).tolist(),
                 plane_normal=normal.tolist(),plane_rms_m=float(np.sqrt(np.mean(local[:,0]**2))),plane_max_m=float(np.max(np.abs(local[:,0]))),
                 source_faces=group,source_u=list(parameters),exposure='flowpath' if region=='inner' else 'exposed',region=region,
                 radius_m=r,circle_rms_m=rms)
        if s['plane_max_m']>.001:
            s['provenance']='reconstructed';s['reason']='CAD ring projected into fitted planar section; residual recorded'
        return s
    rings={}
    # Outer patch parameters both run from inlet to exit.
    t=.5-.5*np.cos(np.linspace(0,np.pi,41))
    rings['outer']=[ring(outer,[u,u],'outer') for u in t]
    # Use trimmed limits of inner patch, avoiding the untrimmed extension.
    # Face 54 runs aft-to-forward; face 56 runs forward-to-aft.
    u54=BRepTools.UVBounds_s(faces[53])[0]; u56=BRepTools.UVBounds_s(faces[55])[1]
    rings['inner']=[ring(inner,[1-(1-u54)*u,u56*u],'inner') for u in t]
    # Lip runs from inner inlet back to outer inlet (6: 0->1; 31: 1->0).
    rings['lip']=[ring(lip,[u,1-u],'lip') for u in .5-.5*np.cos(np.linspace(0,np.pi,25))]
    all_rings=rings['outer']+rings['inner']+rings['lip']
    centres=np.array([s['centre_m'] for s in all_rings]); origin=centres.mean(0)
    _,_,vh=np.linalg.svd(centres-origin,full_matrices=False); axis=vh[0]; axis*=np.sign(axis[0])
    offsets=np.linalg.norm(np.cross(centres-origin,axis),axis=1)
    # These residuals alone cannot certify a common-axis BOR, especially at
    # lip and end trim. Preserve the measured non-axisymmetric STACK rings.
    return dict(**rings,xmin_m=float(xmin),xmax_m=float(xmax),axis_fit=dict(origin_m=origin.tolist(),direction=axis.tolist(),max_centre_residual_m=float(offsets.max()),status='NOT_VERIFIED'),
        notes=['Full CAD iso-rings including lip; each ring fitted to a plane. Outlet trim/closure and BOR alternative remain unverified.'])

def extract_pylon(faces,bounds):
    ids=GROUPS['pylon']; zmin=min(bounds[i-1,2] for i in ids); zmax=max(bounds[i-1,5] for i in ids)
    sections=[]
    for z in np.linspace(zmin+.005,zmax-.005,27):
        use=[i for i in ids if bounds[i-1,2]-.0001<=z<=bounds[i-1,5]+.0001]
        curves=section_curves([faces[i-1] for i in use],[0.,0.,z],[0.,0.,1.],101)
        if not curves: continue
        p=np.concatenate(curves)[:,:2]
        if len(p)<3 or np.linalg.matrix_rank(p-p.mean(0))<2: continue
        # Keep observed concavity when a radial representation is possible;
        # close angular gaps provisionally rather than applying a convex hull.
        s=radial_ring(p); s.update(station_m=float(z),source_faces=use,provenance='reconstructed',exposure='unknown',reason='angular interpolation across trimmed pylon intersections; multi-valued or missing sectors require review')
        sections.append(s)
    if len(sections)<10: raise RuntimeError('Too few pylon sections')
    return dict(sections=sections,notes=['Provisional radial closure; wing/nacelle intersections and exposed concavity require refinement.'])


def reference_samples(faces, bounds, output):
    """Area-weighted independent points from trimmed CAD triangulations.

    Sample exact surface at interpolated UV (when supplied by OCCT), rather than
    nearest vertices. The triangulation deflection is recorded as a setting, not
    a certified global error bound. Internal exposure remains unresolved.
    """
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.BRep import BRep_Tool
    from OCP.TopLoc import TopLoc_Location
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    rng=np.random.default_rng(302)
    data={}
    for key in COMPONENTS:
        ids=GROUPS[key]+(GROUPS['seal'] if key=='fuselage' else [])
        # The wing's root closure is not OML; other faces still need exposure review.
        if key=='wing': ids=[i for i in ids if i!=51]
        pts=[]; weights=[]; labels=[]
        for i in ids:
            f=faces[i-1]; BRepMesh_IncrementalMesh(f,2.0,False,.15,True)
            loc=TopLoc_Location(); tri=BRep_Tool.Triangulation_s(f,loc)
            if tri is None or not tri.NbTriangles(): raise RuntimeError(f'Face {i} could not be meshed')
            nodes=np.array([tri.Node(j).Transformed(loc.Transformation()).Coord() for j in range(1,tri.NbNodes()+1)])/1000.
            triangles=np.array([tri.Triangle(j).Get() for j in range(1,tri.NbTriangles()+1)])-1
            p=nodes[triangles]; area=np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)/2
            total=float(area.sum()); n=max(16,int(np.ceil(total*10)))
            idx=rng.choice(len(p),size=n,p=area/total)
            a=rng.random((n,2)); a[a.sum(1)>1]=1-a[a.sum(1)>1]; w=np.column_stack((1-a.sum(1),a))
            if tri.HasUVNodes():
                uv=np.array([tri.UVNode(j).Coord() for j in range(1,tri.NbNodes()+1)])
                uvq=np.einsum('ij,ijk->ik',w,uv[triangles[idx]])
                surf=BRepAdaptor_Surface(f)
                q=np.array([surf.Value(float(u),float(v)).Coord() for u,v in uvq])/1000.
            else:
                q=np.einsum('ij,ijk->ik',w,p[idx])
            pts.extend(q); weights.extend(np.full(n,total/n)); labels.extend([i]*n)
        data[key+'_points']=np.array(pts); data[key+'_weights']=np.array(weights); data[key+'_faces']=np.array(labels)
    np.savez_compressed(output/'reference_samples.npz',**data)
    return {key:len(data[key+'_points']) for key in COMPONENTS}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--step',type=Path,required=True); parser.add_argument('--iges',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    step,iges=args.step.resolve(),args.iges.resolve(); output=args.output.resolve()
    if sha256(step)!=STEP_HASH or sha256(iges)!=IGES_HASH:
        raise ValueError('Inputs do not match the fixed v04 files in the specification')
    output.mkdir(parents=True,exist_ok=False)
    print('Reading STEP/IGES',flush=True)
    faces,bounds,types=read_cad(step); ig_faces,ig_bounds,ig_types=read_cad(iges)
    fingerprints=np.array(json.loads(Path(__file__).with_name('face_signatures.json').read_text())['bbox_m'])
    order=match_faces(bounds,fingerprints)
    faces=[faces[i] for i in order]; bounds=bounds[order]; types=[types[i] for i in order]
    ig_order=match_faces(ig_bounds,bounds,tolerance=.0002)
    bbox=np.r_[bounds[:,:3].min(0),bounds[:,3:].max(0)]
    aircraft=dict(schema_version=1,units='m',coordinates='NASA X aft, Y starboard, Z up',configuration='WBNPH',ih_deg=0.,
        reference=dict(Sref=594720*.0254**2,bref=2313.5*.0254,cref=275.8*.0254,Xcg=1325.9*.0254,Ycg=0.,Zcg=177.95*.0254,original_Yref_m=468.75*.0254,mach=.85,cl=.5,re=4e7),
        bbox_m=bbox.tolist(), names=NAMES, tolerances_m={k:([.010,.030,.060] if k=='fuselage' else [.005,.015,.030]) for k in COMPONENTS},
        dimension_tolerances=dict(length=.0001,span=.0001,height=.0005,tail_span=.0005,barrel_diameter=.0005),
        local_tolerances=dict(chord_relative=.0005,airfoil_rms_relative=.0005,twist_deg=.05,thickness_ratio=.0005,te_relative=.05,te_absolute_m=.001,flow_area_relative=.005,symmetry_m=.0001,wet_area_relative=.005),
        barrel_diameter_m=244*.0254,tail_span_m=float(2*max(bounds[i-1,4] for i in GROUPS['horizontal_tail'])))
    write_json(output/'aircraft.json',aircraft)
    import OCP
    manifest=dict(schema_version=1,status='PARTIAL',source_url=NASA_URL,source_units='inch (OCCT imports mm)',output_units='m',
        inputs=[dict(role='primary',name=step.name,sha256=STEP_HASH),dict(role='crosscheck',name=iges.name,sha256=IGES_HASH)],
        ocp_version=getattr(OCP,'__version__','unknown'),face_count=len(faces),iges_face_count=len(ig_faces),
        bbox_crosscheck_max_m=float(np.abs(ig_bounds[ig_order]-bounds).max()),
        faces=[dict(id=i+1,bbox_m=bounds[i].tolist(),type=types[i],component=next(k for k,v in GROUPS.items() if i+1 in v),exposure='internal' if i+1==51 else 'unknown') for i in range(len(faces))],
        unresolved=['Exposure classification and exact STEP/IGES surface-distance comparison','Original assembly/root airfoil','Pylon closure/concavity','Nacelle outlet trim, plane approximation and BOR decision','Fuselage end closure/seal','Official wetted-area baseline'])
    write_json(output/'manifest.json',manifest)
    for key,fn in [('wing',lambda:extract_wing(faces,bounds)),('horizontal_tail',lambda:extract_wing(faces,bounds,True)),
                   ('fuselage',lambda:extract_fuselage(faces,bounds)),('nacelle',lambda:extract_nacelle(faces,bounds)),('pylon',lambda:extract_pylon(faces,bounds))]:
        print('Extracting '+key,flush=True); data=fn(); data['component']=key; data['schema_version']=1; write_json(output/(key+'.json'),data)
    print('Sampling independent CAD reference points',flush=True)
    manifest['reference_sample_counts']=reference_samples(faces,bounds,output)
    manifest['reference_sampling']='OCCT 2 mm linear deflection, 0.15 rad angular; area-weighted UV samples; not certified surface error'
    manifest['status']='PARTIAL'; manifest['extraction_completed']=True
    write_json(output/'manifest.json',manifest)
    print('Extraction finished; candidate dataset, not a validated model.',flush=True)

if __name__=='__main__': main()

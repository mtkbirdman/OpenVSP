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

COMPONENTS = ('wing', 'horizontal_tail', 'fuselage', 'nacelle', 'pylon', 'fairing')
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
GROUPS['fairing'] = [10,21]
GROUPS['fuselage'] = [i for i in GROUPS['fuselage'] if i not in GROUPS['fairing']]
WING_ETA = np.array([0,.10,.15,.20,.25,.30,.35,.37,.40,.45,.50,.55,.60,.65,.70,.75,.80,.85,.90,.95,1.])
# Table 2, AIAA 2008-6919, first two defining sections (inch, degree).
ROOT = [(0.,904.294,174.126,536.181,6.7166,.1542,.0003,.0010),
        (.10,989.505,175.722,468.511,4.4402,.1380,.0012,.0011)]
NAMES = dict(zip(COMPONENTS, ('Main Wing','Horizontal Tail','Fuselage','Nacelle','Pylon','Wing-Body Fairing')))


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


def reference_samples(faces, bounds, output, *, seed=302, density=10, filename="reference_samples.npz", keys=COMPONENTS):
    """Area-weighted independent points from trimmed CAD triangulations.

    Sample exact surface at interpolated UV (when supplied by OCCT), rather than
    nearest vertices. The triangulation deflection is recorded as a setting, not
    a certified global error bound. Internal exposure remains unresolved.
    """
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.BRep import BRep_Tool
    from OCP.TopLoc import TopLoc_Location
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    rng=np.random.default_rng(seed)
    data={}
    for key in keys:
        if key=='fairing': continue
        ids=(sorted(GROUPS[key]+GROUPS['fairing']) if key=='fuselage' else GROUPS[key])+(GROUPS['seal'] if key=='fuselage' else [])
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
            total=float(area.sum()); n=max(16,int(np.ceil(total*density)))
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
    if 'fuselage' in keys:
        mask=np.isin(data['fuselage_faces'],GROUPS['fairing'])
        for suffix in ('points','weights','faces'):
            a=data['fuselage_'+suffix];data['fairing_'+suffix]=a[mask];data['fuselage_'+suffix]=a[~mask]
    np.savez_compressed(output/filename,**data)
    return {key:len(data[key+'_points']) for key in keys}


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
        bbox_m=bbox.tolist(), names=NAMES, logical_groups={'body':['fuselage','fairing']}, tolerances_m={k:([.010,.030,.060] if k in ('fuselage','fairing') else [.005,.015,.030]) for k in COMPONENTS},
        dimension_tolerances=dict(length=.0001,span=.0001,height=.0005,tail_span=.0005,barrel_diameter=.0005),
        local_tolerances=dict(chord_relative=.0005,airfoil_rms_relative=.0005,twist_deg=.05,thickness_ratio=.0005,te_relative=.05,te_absolute_m=.001,flow_area_relative=.005,symmetry_m=.0001,wet_area_relative=.005),
        barrel_diameter_m=244*.0254,tail_span_m=float(2*max(bounds[i-1,4] for i in GROUPS['horizontal_tail'])))
    write_json(output/'aircraft.json',aircraft)
    import OCP
    manifest=dict(schema_version=3,design_version='initial_cad_fit',status='PARTIAL',source_url=NASA_URL,source_units='inch (OCCT imports mm)',output_units='m',
        inputs=[dict(role='primary',name=step.name,sha256=STEP_HASH),dict(role='crosscheck',name=iges.name,sha256=IGES_HASH)],
        ocp_version=getattr(OCP,'__version__','unknown'),face_count=len(faces),iges_face_count=len(ig_faces),
        bbox_crosscheck_max_m=float(np.abs(ig_bounds[ig_order]-bounds).max()),
        faces=[dict(id=i+1,bbox_m=bounds[i].tolist(),type=types[i],component=next(k for k,v in GROUPS.items() if i+1 in v),exposure='internal' if i+1==51 else 'unknown') for i in range(len(faces))],
        unresolved=['Exposure classification and exact STEP/IGES surface-distance comparison','Original assembly/root airfoil','Pylon closure/concavity','Nacelle outlet trim, plane approximation and BOR decision','Fuselage end closure/seal','Official wetted-area baseline'])
    write_json(output/'manifest.json',manifest)
    from fit_fuselage import fit_fuselage
    from fit_nacelle import fit_nacelle
    from fit_pylon import fit_pylon
    from fit_fairing import fit_fairing
    for key,fn in [('wing',lambda:extract_wing(faces,bounds)),('horizontal_tail',lambda:extract_wing(faces,bounds,True)),
                   ('fuselage',lambda:fit_fuselage(faces,bounds)),('nacelle',lambda:fit_nacelle(faces,bounds)),('pylon',lambda:fit_pylon(faces,bounds)),('fairing',lambda:fit_fairing(faces,bounds))]:
        print('Extracting '+key,flush=True); data=fn(); data['component']=key; data['schema_version']=3 if key in ('fuselage','nacelle','pylon','fairing') else 1; write_json(output/(key+'.json'),data)
    print('Sampling independent CAD reference points',flush=True)
    manifest['reference_sample_counts']=reference_samples(faces,bounds,output)
    manifest['fit_sample_counts']=reference_samples(faces,bounds,output,seed=1201,density=2,filename='fit_samples.npz',keys=('fuselage','nacelle','pylon','fairing'))
    manifest['design_status']='PROVISIONAL'
    manifest['fit_sampling']='Independent seed 1201, not the held-out reference points (seed 302)'
    manifest['reference_partition']='Face 10/21 separated into fairing; draw order retains original body and seal sampling.'
    manifest['reference_sampling']='OCCT 2 mm linear deflection, 0.15 rad angular; area-weighted UV samples; not certified surface error'
    manifest['status']='PARTIAL'; manifest['extraction_completed']=True
    write_json(output/'manifest.json',manifest)
    print('Extraction finished; candidate dataset, not a validated model.',flush=True)

if __name__=='__main__': main()

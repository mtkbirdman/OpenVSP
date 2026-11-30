"""Build a native OpenVSP 3.50.5 CRM candidate; never replace the legacy model.

Run in the existing OpenVSP environment. No OCP import. Geometry creation and
sampling use the actual native API, and a failure is not reported as validation.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import csv
import time
from contextlib import contextmanager

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
from openvsppy.core.util import import_openvsp, find_one_geom, find_vspaero_settings_container, find_container_parm

from run_pipeline import COMPONENTS, input_fingerprint, sha256


@contextmanager
def timed(operation, section=None):
    """Flush START before entering a native call; retain it even on a kill."""
    label = f"{operation} section={section}" if section is not None else operation
    start = time.perf_counter()
    print(f"[START] {label}", flush=True)
    status = 'FAILED'
    try:
        yield
        status = 'COMPLETED'
    finally:
        elapsed = time.perf_counter() - start
        print(f"[END] {label} {status} {elapsed:.3f}s", flush=True)
        if TIMINGS is not None:
            TIMINGS.writerow([operation, section, round(elapsed, 6), status])
            TIMING_FILE.flush()


TIMINGS = None
TIMING_FILE = None


def check_parms(vsp, assignments):
    for pid, value in assignments:
        actual = vsp.GetParmVal(pid)
        if not np.isclose(actual, value, rtol=1e-7, atol=1e-8):
            raise RuntimeError(f'Parm {vsp.GetParmName(pid)}: requested {value}, got {actual}')


def assign_parms(vsp, assignments):
    for pid, value in assignments:
        if not pid or not vsp.ValidParm(pid):
            raise RuntimeError(f'Missing OpenVSP parameter (requested value {value})')
        vsp.SetParmVal(pid, float(value))


def set_checked(vsp, assignments, gid=None):
    assign_parms(vsp, assignments)
    if gid is None:
        vsp.Update()
    else:
        vsp.UpdateGeom(gid)
    check_parms(vsp, assignments)


def largest_interval(positions, first=0):
    gaps = np.diff(positions)
    if not np.all(gaps > 0):
        raise RuntimeError('Invalid temporary section order: duplicate or reversed stations')
    return first + int(np.argmax(gaps[first:]))


def allocate_sections(vsp, gid, shapes, kind):
    """Allocate a valid temporary section sequence before assigning CAD data.

    Fuselage InsertXSec bisects a gap and copies the preceding section. Do not
    copy the nose POINT into a temporary ellipse; split the largest eligible
    gap instead. STACK defaults to relative positive XDelta: copy an interior
    ellipse, which extends the chain instead of bisecting the final gap.
    """
    surf = vsp.GetXSecSurf(gid, 0)
    while vsp.GetNumXSec(surf) < len(shapes):
        old = vsp.GetNumXSec(surf)
        with timed(f'{kind}.allocate', f'{old+1}/{len(shapes)}'):
            if kind == 'wing':
                spans = [vsp.GetParmVal(vsp.GetXSecParm(vsp.GetXSec(surf,i),'Span')) for i in range(1,old)]
                vsp.SplitWingXSec(gid,1+int(np.argmax(spans)))
                vsp.Update()  # preserve the tested wing driver behaviour
            elif kind == 'fuselage':
                positions = [vsp.GetParmVal(vsp.GetXSecParm(vsp.GetXSec(surf,i),'XLocPercent')) for i in range(old)]
                index = largest_interval(positions, first=1)
                vsp.InsertXSec(gid,index,vsp.XS_ELLIPSE)
                actual = [vsp.GetParmVal(vsp.GetXSecParm(vsp.GetXSec(surf,i),'XLocPercent')) for i in range(old+1)]
                largest_interval(actual)
            else:
                # The default STACK_FREE chain uses REL and positive XDelta.
                # Copy its first non-point station, not a possibly closed end.
                xid = vsp.GetXSec(surf,1)
                if vsp.GetParmVal(vsp.GetXSecParm(xid,'XSAbsRelFlag')) != vsp.REL or vsp.GetParmVal(vsp.GetXSecParm(xid,'XDelta')) <= 0:
                    raise RuntimeError('Invalid temporary STACK relative station')
                vsp.InsertXSec(gid,1,vsp.XS_ELLIPSE)
                positions = [vsp.GetParmVal(vsp.GetXSecParm(vsp.GetXSec(surf,i),'XAbs')) for i in range(old+1)]
                largest_interval(positions)
            if vsp.GetNumXSec(surf) != old+1:
                raise RuntimeError('InsertXSec did not add exactly one section')
    while vsp.GetNumXSec(surf) > len(shapes):
        old = vsp.GetNumXSec(surf)
        vsp.CutXSec(gid,old-2)
        if vsp.GetNumXSec(surf) != old-1:
            raise RuntimeError('CutXSec failed')
    # Do not change body/stack types until final positions have been assigned.
    if kind == 'wing':
        for i,shape in enumerate(shapes):
            with timed('wing.shape', i):
                vsp.ChangeXSecShape(surf,i,shape)
        vsp.Update()
    return surf


def build_wing(vsp, data, name):
    sections=data['sections']; gid=vsp.AddGeom('WING','')
    vsp.SetGeomName(gid,name)
    surf=allocate_sections(vsp,gid,[vsp.XS_FILE_AIRFOIL]*len(sections),kind='wing')
    values=[('RelativeTwistFlag',0),('RelativeDihedralFlag',0),('RotateAirfoilMatchDideralFlag',0),
            ('CorrectAirfoilthicknessFlag',0),('TwistAllInXZPlaneFlag',1)]
    set_checked(vsp,[(vsp.GetParm(gid,k,'WingGeom'),v) for k,v in values])
    # Use aircraft-global symmetry plane, not the rotated/translated local plane.
    root=sections[0]['le_m']
    set_checked(vsp,[(vsp.GetParm(gid,f'{a}_Rel_Location','XForm'),v) for a,v in zip('XYZ',root)]+
                [(vsp.GetParm(gid,'Sym_Ancestor','Sym'),0),(vsp.GetParm(gid,'Sym_Planar_Flag','Sym'),vsp.SYM_XZ)])
    for i in range(1,len(sections)):
        vsp.SetDriverGroup(gid,i,vsp.SPAN_WSECT_DRIVER,vsp.ROOTC_WSECT_DRIVER,vsp.TIPC_WSECT_DRIVER)
    vsp.Update()
    # Chord-linked adjacent sections: update once per station, then recheck all.
    expected=[]
    for i,s in enumerate(sections):
        xid=vsp.GetXSec(surf,i)
        # Both arrays in LE->TE order, as FileAirfoil::MakeCurve requires.
        upper=[vsp.vec3d(float(x),float(z),0.) for x,z in s['upper']]
        lower=[vsp.vec3d(float(x),float(z),0.) for x,z in s['lower']]
        with timed("wing.airfoil", i):
            vsp.SetAirfoilPnts(xid,upper,lower)
        target=[('Twist',s['twist_deg']),('Twist_Location',0.),('RotateMatchDideralFlag',0),
                ('TE_Close_Type',vsp.CLOSE_NONE)]
        if i:
            prev=sections[i-1]; dx,dy,dz=np.array(s['le_m'])-prev['le_m']; span=np.hypot(dy,dz)
            target += [('Span',span),('Root_Chord',prev['chord_m']),('Tip_Chord',s['chord_m']),
                       ('Sweep_Location',0.),('Sweep',np.degrees(np.arctan2(dx,span))),
                       ('Dihedral',np.degrees(np.arctan2(dz,dy)))]
        ids=[(vsp.GetXSecParm(xid,k),v) for k,v in target]
        with timed("wing.parameters_update", i):
            set_checked(vsp,ids)
        expected.extend(ids)
    for pid,val in expected:
        if not np.isclose(vsp.GetParmVal(pid),val,rtol=1e-7,atol=1e-8):
            raise RuntimeError(f'Wing coupling changed {vsp.GetParmName(pid)}')
    # Start with standard round cap. The scale is a trial, not a claim of exact
    # tip reproduction. Native sampled bbox and local surface errors decide.
    tip=sections[-1]; thick=tip['chord_m']*float(np.ptp(np.r_[np.array(tip['upper'])[:,1],np.array(tip['lower'])[:,1]]))
    cap_length=data['cap_extension_m']/max(.5*thick,1e-5)
    set_checked(vsp,[(vsp.GetParm(gid,'CapUMaxOption','EndCap'),vsp.ROUND_END_CAP),
                     (vsp.GetParm(gid,'CapUMaxLength','EndCap'),cap_length),
                     (vsp.GetParm(gid,'Tess_W','Shape'),161)])
    return gid


def build_fuselage(vsp,data,name):
    sections=data['sections']; gid=vsp.AddGeom('FUSELAGE',''); vsp.SetGeomName(gid,name)
    x0=sections[0]['station_m']; length=sections[-1]['station_m']-x0
    # Only the exact CAD barrel region gets analytic circle sections.
    shapes=[vsp.XS_POINT if not s['points_2d_m'] else
            (vsp.XS_CIRCLE if 12.573<=s['station_m']<=19.78866 else vsp.XS_FILE_FUSE) for s in sections]
    surf=allocate_sections(vsp,gid,shapes,kind='fuselage')
    with timed('fuselage.free_order'):
        set_checked(vsp,[(vsp.GetParm(gid,'Length','Design'),length),
                         (vsp.GetParm(gid,'OrderPolicy','Design'),2),
                         (vsp.GetParm(gid,'X_Rel_Location','XForm'),x0),
                         (vsp.GetParm(gid,'Sym_Planar_Flag','Sym'),0)],gid)
    expected=[]
    for i,s in enumerate(sections):
        xid=vsp.GetXSec(surf,i); cy,cz=s['centre_2d_m']
        expected.extend([(vsp.GetXSecParm(xid,'XLocPercent'),(s['station_m']-x0)/length),
                         (vsp.GetXSecParm(xid,'YLocPercent'),cy/length),
                         (vsp.GetXSecParm(xid,'ZLocPercent'),cz/length)])
    with timed('fuselage.assign_positions'):
        set_checked(vsp,expected,gid)
    for i,(s,shape) in enumerate(zip(sections,shapes)):
        with timed('fuselage.shape',i):
            vsp.ChangeXSecShape(surf,i,shape)
        xid=vsp.GetXSec(surf,i)
        with timed('fuselage.points',i):
            if shape==vsp.XS_FILE_FUSE:
                vsp.SetXSecPnts(xid,[vsp.vec3d(float(y),float(z),0.) for y,z in s['points_2d_m']])
            elif shape==vsp.XS_CIRCLE:
                # Preserve native circle driver handling; only seven stations.
                vsp.SetXSecWidthHeight(xid,6.1976,6.1976)
    with timed('fuselage.final_update'):
        set_checked(vsp,[(vsp.GetParm(gid,'OrderPolicy','Design'),0),
                         (vsp.GetParm(gid,'Tess_W','Shape'),161)],gid)
        # Shape changes can replace curve IDs, so re-read the section IDs.
        for i,s in enumerate(sections):
            xid=vsp.GetXSec(surf,i); cy,cz=s['centre_2d_m']
            check_parms(vsp,[(vsp.GetXSecParm(xid,'XLocPercent'),(s['station_m']-x0)/length),
                             (vsp.GetXSecParm(xid,'YLocPercent'),cy/length),
                             (vsp.GetXSecParm(xid,'ZLocPercent'),cz/length)])
            if shapes[i]==vsp.XS_CIRCLE and not np.isclose(vsp.GetXSecWidth(xid),6.1976,atol=1e-7):
                raise RuntimeError('Circle diameter changed')
    return gid


def build_stack(vsp,sections,name,loop=False,pylon=False):
    """Common STACK setup for closed-section sequences in absolute local frames.

    Pylon: local X points up, local Y right, local Z forward. Nacelle: local
    X/Y/Z equal NASA axes. Using absolute section locations avoids accumulation
    of small relative transform errors. Loop endpoints are the same ring.
    """
    from scipy.spatial.transform import Rotation
    gid=vsp.AddGeom('STACK',''); vsp.SetGeomName(gid,name)
    surf=allocate_sections(vsp,gid,[vsp.XS_FILE_FUSE]*len(sections),kind='stack')
    # StackGeom::EnforceOrder pins the first XSec's translation/rotation to 0.
    # Place the Geom at that station, and express all later frames relative to it.
    if pylon:
        first=sections[0]; origin=np.array([*first['centre_2d_m'],first['station_m']])
        geom_rot=Rotation.from_euler('XYZ',[0.,-90.,0.],degrees=True)
    else:
        origin=np.array(sections[0]['centre_m']); geom_rot=Rotation.from_euler('XYZ',sections[0]['rotation_deg'],degrees=True)
    xform=[(vsp.GetParm(gid,f'{a}_Rel_Location','XForm'),v) for a,v in zip('XYZ',origin)]
    xform += [(vsp.GetParm(gid,f'{a}_Rel_Rotation','XForm'),v) for a,v in zip('XYZ',[0.,-90.,0.] if pylon else sections[0]['rotation_deg'])]
    set_checked(vsp,xform+[(vsp.GetParm(gid,'Sym_Ancestor','Sym'),0),
                     (vsp.GetParm(gid,'Sym_Planar_Flag','Sym'),vsp.SYM_XZ),
                     (vsp.GetParm(gid,'OrderPolicy','Design'),0)],gid)
    expected=[]
    point_arrays=[]
    for i,s in enumerate(sections):
        xid=vsp.GetXSec(surf,i)
        p=np.asarray(s['points_2d_m'])
        if pylon:
            centre=np.array([*s['centre_2d_m'],s['station_m']]); section_rot=geom_rot
            # (global X,Y) -> (local Y,-global X), preserve clockwise ordering.
            p=np.column_stack((p[:,1],-p[:,0])); p=np.roll(p,-3*len(p)//4,axis=0)
        else:
            centre=np.asarray(s['centre_m']); section_rot=Rotation.from_euler('XYZ',s['rotation_deg'],degrees=True)
        local=geom_rot.inv().apply(centre-origin)
        rotation=(geom_rot.inv()*section_rot).as_euler('XYZ',degrees=True)
        point_arrays.append(p)
        assignments=[(vsp.GetXSecParm(xid,'XSAbsRelFlag'),vsp.ABS)]
        assignments += [(vsp.GetXSecParm(xid,f'{a}Abs'),v) for a,v in zip('XYZ',local)]
        assignments += [(vsp.GetXSecParm(xid,f'{a}RotateAbs'),v) for a,v in zip('XYZ',rotation)]
        expected.extend(assignments)
    # Adjacent ring centres may approach each other at a lip, but must not
    # coincide. The first and final ring of a loop intentionally coincide.
    centres=np.array([s['centre_m'] if not pylon else [*s['centre_2d_m'],s['station_m']] for s in sections])
    if np.any(np.linalg.norm(np.diff(centres,axis=0),axis=1)<=1e-8):
        raise RuntimeError('Coincident adjacent STACK ring centres')
    with timed('stack.assign_positions'):
        set_checked(vsp,expected,gid)
    for i,p in enumerate(point_arrays):
        with timed('stack.shape',i):
            vsp.ChangeXSecShape(surf,i,vsp.XS_FILE_FUSE)
        xid=vsp.GetXSec(surf,i)
        with timed('stack.points',i):
            vsp.SetXSecPnts(xid,[vsp.vec3d(float(u),float(v),0.) for u,v in p])
    # StackGeom.h: STACK_FREE=0, STACK_LOOP=1 (internal enum not in public API).
    with timed('stack.final_update'):
        set_checked(vsp,[(vsp.GetParm(gid,'OrderPolicy','Design'),1 if loop else 0),
                    (vsp.GetParm(gid,'CapUMinOption','EndCap'),vsp.NO_END_CAP if loop else vsp.FLAT_END_CAP),
                    (vsp.GetParm(gid,'CapUMaxOption','EndCap'),vsp.NO_END_CAP if loop else vsp.FLAT_END_CAP),
                    (vsp.GetParm(gid,'Tess_W','Shape'),161)],gid)
    for pid,val in expected:
        if not np.isclose(vsp.GetParmVal(pid),val,rtol=1e-7,atol=1e-8):
            raise RuntimeError(f'Stack loop changed {vsp.GetParmName(pid)}')
    return gid


def build_nacelle(vsp,data,name):
    # Outer path downstream, inner path upstream, return to initial ring.
    # The supplied data includes CAD lip rings where available, otherwise the
    # two turnarounds are explicitly provisional (not an accepted flowpath).
    outer,inner,lip=data['outer'],data['inner'],data['lip']
    sections=outer+list(reversed(inner))+lip[1:-1]+[outer[0]]
    return build_stack(vsp,sections,name,loop=True)


def measure(vsp, ids, reference, output, grid):
    """Evaluate the saved and reloaded native surfaces, not input section points."""
    arrays={}; meta={}
    uv=np.linspace(0.,1.,grid); uw=np.linspace(0.,1.,2*grid+1)
    uu,ww=np.meshgrid(uv,uw,indexing='ij'); u,w=uu.ravel().tolist(),ww.ravel().tolist()
    # Independent midpoint samples for reverse projection, with local area weights.
    cu,cw=np.meshgrid((uv[1:]+uv[:-1])/2,(uw[1:]+uw[:-1])/2,indexing='ij')
    for key,gid in ids.items():
        print('Measuring saved '+key,flush=True)
        n=int(vsp.GetTotalNumSurfs(gid)); main=int(vsp.GetNumMainSurfs(gid))
        samples=[]; weights=[]; nodes=[]
        for i in range(n):
            with timed(f'{key}.sample_surface',i):
                p=np.array([(v.x(),v.y(),v.z()) for v in vsp.CompVecPnt01(gid,i,u,w)]).reshape(grid,2*grid+1,3)
                q=np.array([(v.x(),v.y(),v.z()) for v in vsp.CompVecPnt01(gid,i,cu.ravel().tolist(),cw.ravel().tolist())])
            a=p[1:,:-1]-p[:-1,:-1]; b=p[:-1,1:]-p[:-1,:-1]; c=p[1:,1:]-p[1:,:-1]; d=p[1:,1:]-p[:-1,1:]
            area=(np.linalg.norm(np.cross(a,b),axis=2)+np.linalg.norm(np.cross(c,d),axis=2))/2
            nodes.append(p.reshape(-1,3)); samples.append(q); weights.append(area.ravel())
        arrays[key+'_grid']=np.array(nodes); arrays[key+'_points']=np.concatenate(samples); arrays[key+'_weights']=np.concatenate(weights)
        # CAD -> VSP nearest point on corresponding native surface(s).
        points=reference[key+'_points']; vec=[vsp.vec3d(*map(float,p)) for p in points]
        distances=[]
        for i in range(n):
            with timed(f"{key}.project_reference",i):
                _,_,dist=vsp.ProjVecPnt01(gid,i,vec)
            distances.append(np.asarray(dist,float))
        distances=np.asarray(distances)
        if not np.all(np.isfinite(distances)) or np.any(distances<0): raise RuntimeError(f'Invalid native projection: {key}')
        arrays[key+'_forward_m']=distances.min(axis=0)
        p=np.concatenate(nodes); bbox=np.r_[p.min(0),p.max(0)]
        # Compare corresponding mirrored points only if the native indexing
        # yields two congruent surface arrays. Otherwise remain NOT_VERIFIED.
        sym=None
        if n==2*main:
            right=np.concatenate(nodes[:main]); left=np.concatenate(nodes[main:]); mirror=right*[1,-1,1]
            # Parameterization can reverse under symmetry; nearest vertices are
            # adequate for checking an exact mirror of the same grid, not OML.
            from scipy.spatial import cKDTree
            sym=float(max(cKDTree(left).query(mirror)[0].max(),cKDTree(mirror).query(left)[0].max()))
        meta[key]=dict(geom_id=gid,main_surfs=main,total_surfs=n,bbox_sampled_m=bbox.tolist(),mirror_grid_max_m=sym)
    np.savez_compressed(output/'candidate_samples.npz',**arrays)
    return meta


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,required=True); parser.add_argument('--component',choices=(*COMPONENTS,'all'),default='wing')
    parser.add_argument('--parts',type=Path,help='Directory of saved component candidates; required with --component all')
    parser.add_argument('--output',type=Path,required=True); parser.add_argument('--grid',type=int,default=65)
    args=parser.parse_args(); data=args.data.resolve(); output=args.output.resolve()
    if args.grid<17: parser.error('--grid must be at least 17')
    aircraft=json.loads((data/'aircraft.json').read_text()); manifest=json.loads((data/'manifest.json').read_text())
    if aircraft['units']!='m' or aircraft['schema_version']!=1 or not manifest.get('extraction_completed'):
        raise ValueError('Input must be a completed CRM extraction dataset in metres')
    if (args.component=='all') != (args.parts is not None):
        parser.error('--component all requires --parts from independent builds; use run_pipeline.py')
    fingerprint=input_fingerprint(data)
    vsp=import_openvsp()
    version=str(vsp.GetVSPVersion())
    if '3.50.5' not in version: raise RuntimeError(f'OpenVSP 3.50.5 required; found {version}')
    output.mkdir(parents=True,exist_ok=False)
    global TIMINGS, TIMING_FILE
    TIMING_FILE=(output/'timings.csv').open('w',newline='',encoding='utf-8')
    TIMINGS=csv.writer(TIMING_FILE); TIMINGS.writerow(['operation','section','elapsed_seconds','status']); TIMING_FILE.flush()
    vsp.ClearVSPModel(); ids={}
    keys=COMPONENTS if args.component=='all' else (args.component,)
    for key in keys:
        print('Building '+key,flush=True)
        name=aircraft['names'][key]
        with timed(key+'.build'):
            if args.parts is not None:
                folder=args.parts/key
                saved=json.loads((folder/'candidate.json').read_text())
                model=folder/saved['model']
                if (saved['component']!=key or saved['grid']!=args.grid or not saved['reloaded'] or
                    saved.get('input_fingerprint')!=fingerprint or
                    saved['model_sha256']!=sha256(model) or saved.get('samples_sha256')!=sha256(folder/'candidate_samples.npz')):
                    raise RuntimeError(f'Incompatible component candidate: {key}')
                vsp.InsertVSPFile(str(model),'')
                vsp.Update()
                gid=find_one_geom(vsp,name)
            else:
                part=json.loads((data/(key+'.json')).read_text())
                if key in ('wing','horizontal_tail'): gid=build_wing(vsp,part,name)
                elif key=='fuselage': gid=build_fuselage(vsp,part,name)
                elif key=='nacelle': gid=build_nacelle(vsp,part,name)
                else: gid=build_stack(vsp,part['sections'],name,pylon=True)
        ids[key]=gid
    sets={'WB':('wing','fuselage'),'WBT':('wing','fuselage','horizontal_tail'),
          'WBNP':('wing','fuselage','nacelle','pylon'),'WBNPH':COMPONENTS,
          **{k.upper():(k,) for k in COMPONENTS}}
    for index,(name,keys_in_set) in enumerate(sets.items(),start=3):
        vsp.SetSetName(index,name)
        for key,gid in ids.items(): vsp.SetSetFlag(gid,index,key in keys_in_set)
    settings=find_vspaero_settings_container(vsp); ref=aircraft['reference']
    assignments=[(find_container_parm(vsp,settings,'RefFlag'),vsp.MANUAL_REF)]
    assignments += [(find_container_parm(vsp,settings,k),ref[k]) for k in ('Sref','bref','cref','Xcg','Ycg','Zcg')]
    assignments += [(find_container_parm(vsp,settings,k),val) for k,val in [('MachStart',ref['mach']),('MachEnd',ref['mach']),('MachNpts',1),('ReCref',ref['re']),('ReCrefEnd',ref['re']),('ReCrefNpts',1)]]
    set_checked(vsp,assignments)
    candidate=output/'CRM-HS-candidate.vsp3'
    with timed('save'):
        vsp.WriteVSPFile(str(candidate),vsp.SET_ALL)
    if not candidate.is_file() or not candidate.stat().st_size: raise RuntimeError('VSP3 save failed')
    with timed('reload'):
        vsp.ClearVSPModel(); vsp.ReadVSPFile(str(candidate)); vsp.Update()
    ids={key:find_one_geom(vsp,aircraft['names'][key]) for key in ids}
    if set(vsp.FindGeoms())!=set(ids.values()): raise RuntimeError('Unexpected saved Geom set')
    settings=find_vspaero_settings_container(vsp)
    for k in ('Sref','bref','cref','Xcg','Ycg','Zcg'):
        if not np.isclose(vsp.GetParmVal(find_container_parm(vsp,settings,k)),ref[k],atol=1e-8,rtol=1e-7):
            raise RuntimeError(f'Reload changed reference {k}')
    with np.load(data/'reference_samples.npz') as reference:
        meta=measure(vsp,ids,reference,output,args.grid)
    if args.parts is not None:
        with np.load(output/'candidate_samples.npz') as integrated:
            for key in keys:
                with np.load(args.parts/key/'candidate_samples.npz') as single:
                    # Same grid and native surface ordering must retain geometry.
                    a,b=integrated[key+'_grid'],single[key+'_grid']
                    if a.shape!=b.shape:
                        raise RuntimeError(f'Integrated {key} changed surface count/grid')
                    delta=np.linalg.norm(a-b,axis=-1).max()
                    if not np.isfinite(delta) or delta>0.0001:
                        raise RuntimeError(f'Integrated {key} changed geometry: {delta} m')
                    meta[key]['integration_grid_max_m']=float(delta)
    report=dict(input_fingerprint=fingerprint,samples_sha256=sha256(output/'candidate_samples.npz'),status='NOT_VERIFIED' ,model_sha256=sha256(candidate),data_manifest_sha256=sha256(data/'manifest.json'),native_version=version,component=args.component,model=candidate.name,
                reloaded=True,components=meta,grid=args.grid,reference=ref,inputs=manifest['inputs'],reference_samples_sha256=sha256(data/'reference_samples.npz'),
                outstanding=['CAD reverse distance and exposure classification','Local features, intersections and flowpath','CompGeom, CFD Mesh, VSPAERO and visual review'])
    (output/'candidate.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    TIMING_FILE.close()
    print('Candidate saved and sampled; not approved for formal publication.',flush=True)

if __name__=='__main__': main()

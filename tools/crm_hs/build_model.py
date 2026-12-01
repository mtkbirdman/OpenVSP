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


def build_wing(vsp, data, name, pylon=False):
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
    if pylon:
        set_checked(vsp,[(vsp.GetParm(gid,'CapUMinOption','EndCap'),vsp.FLAT_END_CAP),
                         (vsp.GetParm(gid,'CapUMaxOption','EndCap'),vsp.FLAT_END_CAP),
                         (vsp.GetParm(gid,'Tess_W','Shape'),81)])
        return gid
    set_checked(vsp,[(vsp.GetParm(gid,'CapUMaxOption','EndCap'),vsp.ROUND_END_CAP),
                     (vsp.GetParm(gid,'CapUMaxLength','EndCap'),cap_length),
                     (vsp.GetParm(gid,'Tess_W','Shape'),161)])
    return gid


def apply_skinning(vsp, gid, surf, sections):
    """Apply explicit derivative constraints after all stations and dimensions.

    SkinXSec::GetRib uses L for both physical end stations. At unequal station
    distances we retain G1 seeds with independent derivative magnitudes (C0).
    C1/C2 can be selected explicitly in the design, with equal side values.
    """
    assignments=[]
    for i,s in enumerate(sections):
        xid=vsp.GetXSec(surf,i); spec=s['skinning']; sides=spec['sides']
        vsp.ResetXSecSkinParms(xid)
        vsp.SetXSecContinuity(xid,spec['continuity'])
        for side,api_side in [('L',vsp.XSEC_LEFT_SIDE),('R',vsp.XSEC_RIGHT_SIDE)]:
            if side not in sides: continue
            v=sides[side]
            def four(key):
                a=list(v[key]); return a if len(a)==4 else a+[a[1]]
            vsp.SetXSecTanAngles(xid,api_side,*four('angle'))
            vsp.SetXSecTanSlews(xid,api_side,*four('slew'))
            vsp.SetXSecTanStrengths(xid,api_side,*four('strength'))
            if v.get('curvature') is not None:
                vsp.SetXSecCurvatures(xid,api_side,*four('curvature'))
        # Setters clear symmetry. Eq must not overwrite independent strengths.
        sym=spec['symmetry']; values=[('AllSym',sym=='ALL'),('TBSym',False),('RLSym',sym=='RL')]
        if sides:
            for j,cardinal in enumerate(('Top','Right','Bottom','Left')):
                k=j if len(sides['L']['angle'])==4 or j<3 else 1
                for field,key in [('Angle','angle'),('Slew','slew'),('Strength','strength'),('Curve','curvature')]:
                    l=sides.get('L',{}).get(key);r=sides.get('R',{}).get(key)
                    equal=l is not None and r is not None and abs(l[k]-r[k])<1e-9
                    values.append((cardinal+'LR'+field+'Eq',equal))
        assignments.extend((vsp.GetXSecParm(xid,k),v) for k,v in values)
    with timed('skinning.update'):
        assign_parms(vsp,assignments)
        vsp.UpdateGeom(gid)
    # Eq and Sym are normalized by ValidateParms; verify active values below.
    # Check only active constraints, since the native library fills unset values.
    for i,s in enumerate(sections):
        xid=vsp.GetXSec(surf,i);spec=s['skinning']
        for flag,expected in [('AllSym',spec['symmetry']=='ALL'),('TBSym',False),('RLSym',spec['symmetry']=='RL')]:
            check_parms(vsp,[(vsp.GetXSecParm(xid,flag),expected)])
        for side,params in spec['sides'].items():
            if side=='R' and i in (0,len(sections)-1): continue
            for j,card in enumerate(('Top','Right','Bottom','Left')):
                for field,key in [('Angle','angle'),('Slew','slew'),('Strength','strength'),('Curve','curvature')]:
                    values=params.get(key)
                    if values is not None:
                        k=j if len(values)==4 or j<3 else 1
                        check_parms(vsp,[(vsp.GetXSecParm(xid,card+side+field),values[k])])


def build_fuselage(vsp,data,name):
    sections=data['sections'];gid=vsp.AddGeom('FUSELAGE','');vsp.SetGeomName(gid,name)
    x0=sections[0]['station_m'];length=sections[-1]['station_m']-x0
    shapes=[getattr(vsp,'XS_'+s['type']) for s in sections]
    surf=allocate_sections(vsp,gid,shapes,kind='fuselage')
    set_checked(vsp,[(vsp.GetParm(gid,'Length','Design'),length),(vsp.GetParm(gid,'OrderPolicy','Design'),2),
                     (vsp.GetParm(gid,'X_Rel_Location','XForm'),x0),(vsp.GetParm(gid,'Sym_Planar_Flag','Sym'),0)],gid)
    expected=[]
    for i,s in enumerate(sections):
        xid=vsp.GetXSec(surf,i);cy,cz=s['centre_2d_m']
        expected.extend([(vsp.GetXSecParm(xid,'XLocPercent'),(s['station_m']-x0)/length),
                         (vsp.GetXSecParm(xid,'YLocPercent'),cy/length),(vsp.GetXSecParm(xid,'ZLocPercent'),cz/length)])
    set_checked(vsp,expected,gid)
    for i,(s,shape) in enumerate(zip(sections,shapes)):
        with timed('fuselage.shape',i):
            vsp.ChangeXSecShape(surf,i,shape);xid=vsp.GetXSec(surf,i)
            if s['type']=='FILE_FUSE':
                vsp.SetXSecPnts(xid,[vsp.vec3d(float(y),float(z),0.) for y,z in s['points_2d_m']])
            elif s['type']!='POINT':
                vsp.SetXSecWidthHeight(xid,s['width_m'],s['height_m'])
                assign_parms(vsp,[(vsp.GetXSecParm(xid,k),v) for k,v in s['shape_parms'].items()])
    apply_skinning(vsp,gid,surf,sections)
    with timed('fuselage.final_update'):
        set_checked(vsp,[(vsp.GetParm(gid,'OrderPolicy','Design'),0),(vsp.GetParm(gid,'Tess_W','Shape'),81),
                         (vsp.GetParm(gid,'CapUMaxOption','EndCap'),vsp.FLAT_END_CAP if data.get('end_cap')=='FLAT' else vsp.NO_END_CAP)],gid)
        check_parms(vsp,expected)
    return gid


def build_nacelle(vsp,data,name):
    """Analytic circle STACK_LOOP with independent absolute ring frames."""
    from scipy.spatial.transform import Rotation
    sections=data['sections'];gid=vsp.AddGeom('STACK','');vsp.SetGeomName(gid,name)
    surf=allocate_sections(vsp,gid,[vsp.XS_CIRCLE]*len(sections),kind='stack')
    origin=np.array(sections[0]['centre_m']);rot=Rotation.from_euler('XYZ',sections[0]['rotation_deg'],degrees=True)
    xform=[(vsp.GetParm(gid,f'{a}_Rel_Location','XForm'),v) for a,v in zip('XYZ',origin)]
    xform += [(vsp.GetParm(gid,f'{a}_Rel_Rotation','XForm'),v) for a,v in zip('XYZ',sections[0]['rotation_deg'])]
    set_checked(vsp,xform+[(vsp.GetParm(gid,'Sym_Ancestor','Sym'),0),(vsp.GetParm(gid,'Sym_Planar_Flag','Sym'),vsp.SYM_XZ),(vsp.GetParm(gid,'OrderPolicy','Design'),0)],gid)
    expected=[]
    for i,s in enumerate(sections):
        xid=vsp.GetXSec(surf,i);local=rot.inv().apply(np.array(s['centre_m'])-origin)
        angles=(rot.inv()*Rotation.from_euler('XYZ',s['rotation_deg'],degrees=True)).as_euler('XYZ',degrees=True)
        expected.append((vsp.GetXSecParm(xid,'XSAbsRelFlag'),vsp.ABS))
        expected.extend((vsp.GetXSecParm(xid,f'{a}Abs'),v) for a,v in zip('XYZ',local))
        expected.extend((vsp.GetXSecParm(xid,f'{a}RotateAbs'),v) for a,v in zip('XYZ',angles))
    set_checked(vsp,expected,gid)
    for i,s in enumerate(sections):
        with timed('nacelle.circle',i):
            vsp.ChangeXSecShape(surf,i,vsp.XS_CIRCLE);xid=vsp.GetXSec(surf,i)
            vsp.SetXSecWidthHeight(xid,2*s['radius_m'],2*s['radius_m'])
    apply_skinning(vsp,gid,surf,sections)
    with timed('nacelle.loop'):
        set_checked(vsp,[(vsp.GetParm(gid,'OrderPolicy','Design'),1),(vsp.GetParm(gid,'CapUMinOption','EndCap'),vsp.NO_END_CAP),
                         (vsp.GetParm(gid,'CapUMaxOption','EndCap'),vsp.NO_END_CAP),(vsp.GetParm(gid,'Tess_W','Shape'),81)],gid)
        check_parms(vsp,expected)
    return gid


def build_pylon(vsp,data,name,blend=False):
    # Build in a wing frame, then rotate +90deg about X: local Y -> global Z,
    # local Z -> -global Y. Set symmetry in the aircraft-global frame.
    gid=build_wing(vsp,data,name,pylon=True)
    x,y,z=data['sections'][0]['le_m']
    set_checked(vsp,[(vsp.GetParm(gid,'X_Rel_Location','XForm'),x),
                     (vsp.GetParm(gid,'Y_Rel_Location','XForm'),-z),
                     (vsp.GetParm(gid,'Z_Rel_Location','XForm'),y),
                     (vsp.GetParm(gid,'X_Rel_Rotation','XForm'),90),
                     (vsp.GetParm(gid,'Sym_Ancestor','Sym'),0),
                     (vsp.GetParm(gid,'Sym_Planar_Flag','Sym'),vsp.SYM_XZ)],gid)
    if blend:
        # Optional pylon-only edge-blend experiment. A slope seed from the CAD
        # station planform is not a validated native tangent; retain baseline.
        surf=vsp.GetXSecSurf(gid,0);assignments=[]
        for i,section in enumerate(data['sections']):
            xid=vsp.GetXSec(surf,i)
            for prefix,active in [('In',i>0),('Out',i<len(data['sections'])-1)]:
                if not active:continue
                for edge in ('LE','TE'):
                    seed=section['blend_seed'][edge];stem=prefix+edge
                    for parm,value in [('Mode',vsp.BLEND_ANGLES),('Sweep',seed['sweep_deg']),('Dihedral',0.),('Strength',seed['strength'])]:
                        assignments.append((vsp.GetXSecParm(xid,stem+parm),value))
        with timed('pylon.blending_update'):
            set_checked(vsp,assignments,gid)
    return gid


def refine_skinning(vsp,gid,data,key,fit_points,output,max_evals,fit_faces=None):
    """Bounded native coordinate trials, using only the separate CAD fit set.

    No hidden-point exclusion or formal acceptance here. The full validation
    set remains unused until measure(). Keep every trial and restore the best
    skinning, even when the budget is exhausted. Native failures are isolated
    by run_pipeline.py. This is an optional local refinement, not a global fit.
    """
    from copy import deepcopy
    surf=vsp.GetXSecSurf(gid,0);sections=deepcopy(data['sections'])
    # Fixed subsample keeps iteration cost bounded and reproducible.
    rng=np.random.default_rng(61201)
    if fit_faces is None:
        ix=rng.choice(len(fit_points),min(240,len(fit_points)),replace=False)
    else:
        # Guarantee representation of small CAD patches before filling the
        # remaining budget; independent reference samples remain untouched.
        faces=np.asarray(fit_faces);unique=np.unique(faces);quota=max(1,120//len(unique));chosen=[]
        for face in unique:
            group=np.flatnonzero(faces==face);chosen.extend(rng.choice(group,min(quota,len(group)),replace=False))
        remaining=np.setdiff1d(np.arange(len(fit_points)),chosen)
        ix=np.r_[np.asarray(chosen,int),rng.choice(remaining,min(max(0,240-len(chosen)),len(remaining)),replace=False)]
    points=np.asarray(fit_points)[ix];vec=[vsp.vec3d(*map(float,p)) for p in points]
    def evaluate():
        _,_,d=vsp.ProjVecPnt01(gid,0,vec);d=np.asarray(d,float)
        if np.any(~np.isfinite(d)) or np.any(d<0): raise RuntimeError('Invalid fitting projection')
        # Penalize both overall and worst mismatch; do not hide any fit points.
        return float(np.sqrt(np.mean(d*d))+.2*np.quantile(d,.95)),d
    score,d=evaluate();history=[dict(eval=0,score_m=score,accepted=True,operation='seed')]
    best=deepcopy(sections)
    centres=np.array([[s['station_m'],*s['centre_2d_m']] if key in ('fuselage','fairing') else s['centre_m'] for s in sections])
    # Focus on stations near large residuals, but do not adjust exact barrel or
    # loop duplicate independently. Use small deterministic one-variable moves.
    candidates=[i for i,s in enumerate(best) if s['skinning']['sides'] and s['type']!='POINT' and s['skinning']['symmetry']!='ALL' and (key!='nacelle' or i not in (0,len(best)-1))]
    if not candidates: return dict(status='NOT_RUN',reason='No active parameters')
    for j in range(max_evals):
        distances=np.linalg.norm(points[:,None,:]-centres[None,candidates,:],axis=2);nearest=np.argmin(distances,axis=1)
        priority=np.array([np.sum(d[nearest==i]**2) for i in range(len(candidates))]);rank=np.argsort(-priority);i=candidates[rank[(j//8)%len(rank)]]
        trial=deepcopy(best);sk=trial[i]['skinning'];sides=sk['sides'];n=len(sides['L']['angle']);card=(j//2)%n
        fields=('angle','strength','slew','curvature') if all(v.get('curvature') is not None for v in sides.values()) else ('angle','strength','slew');stage=(j//(2*n))%len(fields);field=fields[stage];sign=1 if j%2==0 else -1
        for side in sides.values():
            if field=='angle': side[field][card]=float(np.clip(side[field][card]+sign*3,-360,360))
            elif field=='slew': side[field][card]=float(np.clip(side[field][card]+sign*2,-360,360))
            elif field=='strength': side[field][card]=float(np.clip(side[field][card]*(1+sign*.15),.02,20))
            else:
                side['curvature'][card]=float(np.clip(side['curvature'][card]+sign*.15,-5,5))
        with timed('fit.trial',j+1):
            apply_skinning(vsp,gid,surf,trial)
            value,errors=evaluate()
        accepted=value<score-1e-8
        history.append(dict(eval=j+1,score_m=value,accepted=accepted,section=i,operation=field,cardinal=card,sign=sign))
        if accepted:best,score,d=trial,value,errors
    apply_skinning(vsp,gid,surf,best)
    report=dict(status='TRIAL_ONLY',evaluations=max_evals,fit_count=len(points),initial_score_m=history[0]['score_m'],final_score_m=score,history=history)
    (output/'fit_history.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    (output/'fitted_design.json').write_text(json.dumps(dict(data,sections=best),indent=2)+'\n',encoding='utf-8')
    return report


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
        distances=[]; feet=[]
        for i in range(n):
            with timed(f"{key}.project_reference",i):
                pu,pw,dist=vsp.ProjVecPnt01(gid,i,vec)
                foot=np.array([(v.x(),v.y(),v.z()) for v in vsp.CompVecPnt01(gid,i,list(pu),list(pw))])
            distances.append(np.asarray(dist,float));feet.append(foot)
        distances=np.asarray(distances)
        if not np.all(np.isfinite(distances)) or np.any(distances<0): raise RuntimeError(f'Invalid native projection: {key}')
        arrays[key+'_forward_m']=distances.min(axis=0)
        best=np.argmin(distances,axis=0);arrays[key+'_forward_foot']=np.asarray(feet)[best,np.arange(len(points))]
        if not np.isfinite(arrays[key+'_forward_foot']).all():raise RuntimeError(f'Invalid projected foot: {key}')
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
    parser.add_argument('--fit-evals',type=int,default=0,help='Optional bounded native skinning trials for body/fairing/nacelle')
    parser.add_argument('--pylon-blend',action='store_true',help='Experimental explicit pylon edge blending (off by default)')
    args=parser.parse_args(); data=args.data.resolve(); output=args.output.resolve()
    if args.fit_evals<0: parser.error('--fit-evals must be nonnegative')
    if args.grid<17: parser.error('--grid must be at least 17')
    aircraft=json.loads((data/'aircraft.json').read_text()); manifest=json.loads((data/'manifest.json').read_text())
    if manifest.get('schema_version')!=3:
        raise ValueError('Split CRM design schema 3 required; use bundled new data or re-extract CAD')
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
    vsp.ClearVSPModel(); ids={};fit_report=None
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
                    saved.get('input_fingerprint')!=fingerprint or saved.get('fit_evals',0)!=args.fit_evals or saved.get('pylon_blend',False)!=args.pylon_blend or
                    saved['model_sha256']!=sha256(model) or saved.get('samples_sha256')!=sha256(folder/'candidate_samples.npz')):
                    raise RuntimeError(f'Incompatible component candidate: {key}')
                vsp.InsertVSPFile(str(model),'')
                vsp.Update()
                gid=find_one_geom(vsp,name)
            else:
                part=json.loads((data/(key+'.json')).read_text())
                if key in ('fuselage','nacelle','pylon','fairing') and part.get('schema_version')!=3:
                    raise ValueError(f'Old dense design is not supported: {key}')
                if key in ('wing','horizontal_tail'): gid=build_wing(vsp,part,name)
                elif key in ('fuselage','fairing'): gid=build_fuselage(vsp,part,name)
                elif key=='nacelle': gid=build_nacelle(vsp,part,name)
                else: gid=build_pylon(vsp,part,name,args.pylon_blend)
                if args.fit_evals and key in ('fuselage','nacelle','fairing'):
                    with np.load(data/'fit_samples.npz') as fitting:
                        fit_report=refine_skinning(vsp,gid,part,key,fitting[key+'_points'],output,args.fit_evals,fitting[key+'_faces'])
        ids[key]=gid
    sets={'WB':('wing','fuselage','fairing'),'WBT':('wing','fuselage','fairing','horizontal_tail'),
          'WBNP':('wing','fuselage','fairing','nacelle','pylon'),'WBNPH':COMPONENTS,
          **{k.upper():(k,) for k in COMPONENTS}, 'BODY':('fuselage','fairing')}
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
    for key,gid in ids.items():
        part=json.loads((data/(key+'.json')).read_text()); count=vsp.GetNumXSec(vsp.GetXSecSurf(gid,0))
        if count!=len(part['sections']): raise RuntimeError(f'Reload changed section count: {key}')
        meta[key]['xsec_count']=int(count)
        meta[key]['representation']=part.get('representation','wing')
        meta[key]['design_section_types']=[s.get('type','FILE_AIRFOIL') for s in part['sections']]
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
    report=dict(pylon_blend=args.pylon_blend,fit_evals=args.fit_evals,fit_report=fit_report, input_fingerprint=fingerprint,samples_sha256=sha256(output/'candidate_samples.npz'),status='NOT_VERIFIED' ,model_sha256=sha256(candidate),data_manifest_sha256=sha256(data/'manifest.json'),native_version=version,component=args.component,model=candidate.name,
                reloaded=True,components=meta,grid=args.grid,reference=ref,inputs=manifest['inputs'],reference_samples_sha256=sha256(data/'reference_samples.npz'),
                outstanding=['CAD reverse distance and exposure classification','Local features, intersections and flowpath','CompGeom, CFD Mesh, VSPAERO and visual review'])
    (output/'candidate.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    TIMING_FILE.close()
    print('Candidate saved and sampled; not approved for formal publication.',flush=True)

if __name__=='__main__': main()

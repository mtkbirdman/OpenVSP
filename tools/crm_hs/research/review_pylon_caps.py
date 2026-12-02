"""Replay the reviewed pylon FLAT caps and sampled material contacts.

Side/cap reconstruction is restricted to the current FILE_AIRFOIL, blend OFF
case. Closed triangle meshes are not certified solids. Optional STEP distances
are to trimmed faces, not a Boolean exterior. No native model or optimizer.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import zipfile

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

import offline_skinning as o
from review_c0 import eval_data
from review_wing import compile_airfoil, flat_cap, linear_skin, ribs
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from extract_geometry import GROUPS, STEP_HASH, read_cad, match_faces
from validate_geometry import exact_distances


def read(path):
    return json.loads(Path(path).read_text())


def full_grid(data, exe, n=120, nw=521):
    rib,_=ribs(data,np.linspace(0,4,nw),exe)
    side=linear_skin(rib,np.linspace(0,len(rib)-1,(len(rib)-1)*n+1))
    return np.concatenate([flat_cap(rib[0],np.linspace(0,1,17))[:-1],side,
                           flat_cap(rib[-1],np.linspace(0,1,17),False)[1:]]),rib


def shell(grid):
    locator=o.mesh(grid)
    clean=vtk.vtkCleanPolyData();clean.SetInputData(locator.GetDataSet());clean.SetToleranceIsAbsolute(1);clean.SetAbsoluteTolerance(1e-7);clean.Update()
    tri=vtk.vtkTriangleFilter();tri.SetInputConnection(clean.GetOutputPort());tri.PassLinesOff();tri.PassVertsOff();tri.Update()
    poly=tri.GetOutput()
    edges=vtk.vtkFeatureEdges();edges.SetInputData(poly);edges.BoundaryEdgesOn();edges.NonManifoldEdgesOn();edges.FeatureEdgesOff();edges.ManifoldEdgesOff();edges.Update()
    if edges.GetOutput().GetNumberOfCells()!=0:
        raise ValueError('Open/nonmanifold sampled shell; no material classification')
    return poly,locator


def signed(points, sh):
    """Signed triangle distance using enclosed-point test on a welded shell."""
    poly,locator=sh
    pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(points),deep=True))
    cloud=vtk.vtkPolyData();cloud.SetPoints(pts)
    sel=vtk.vtkSelectEnclosedPoints();sel.SetInputData(cloud);sel.SetSurfaceData(poly);sel.SetTolerance(1e-9);sel.Update()
    inside=vtk_to_numpy(sel.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool)
    distance,_=o.distance(locator,points)
    return np.where(inside,-distance,distance)


def summary(d):
    return dict(min_mm=float(d.min()*1000),max_mm=float(d.max()*1000),inside=int((d<-.005).sum()),near=int((abs(d)<=.005).sum()),outside=int((d>.005).sum()))


def triangles(g):
    a=g[:-1,:-1].reshape(-1,3);b=g[1:,:-1].reshape(-1,3);c=g[1:,1:].reshape(-1,3);d=g[:-1,1:].reshape(-1,3)
    tri=np.concatenate([np.stack([a,b,c],1),np.stack([a,c,d],1)])
    area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)/2
    return tri,area


def reverse_sample(g,ns,ws,faces,bounds):
    tri,area=triangles(g);rng=np.random.default_rng(704)
    ix=rng.choice(len(area),500,p=area/area.sum());v=rng.random((500,2));v[v.sum(1)>1]=1-v[v.sum(1)>1]
    points=tri[ix,0]+v[:,0,None]*(tri[ix,1]-tri[ix,0])+v[:,1,None]*(tri[ix,2]-tri[ix,0])
    dn=signed(points,ns);dw=signed(points,ws);sd=np.minimum(dn,dw);keep=sd>=-.005
    p=points[keep]
    ids=np.array(GROUPS['pylon'])-1;adj=np.array(GROUPS['nacelle']+GROUPS['wing'])-1
    a=exact_distances(p,[faces[j] for j in ids],bounds[ids]);b=exact_distances(p,[faces[j] for j in adj],bounds[adj])
    return dict(n=500,kept=int(keep.sum()),classification=summary(sd),pylon_only_mm=o.stats(a,np.ones(len(a))),adjacent_union_proxy_mm=o.stats(np.minimum(a,b),np.ones(len(a))),side_area_plus_caps_m2=float(area.sum()))


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--openvsp-source',type=Path,required=True);ap.add_argument('--baseline-zip',type=Path,required=True);ap.add_argument('--step',type=Path);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--compiler',default='g++');a=ap.parse_args()
    a.output.mkdir(parents=True,exist_ok=False);o.ARCHIVE=a.baseline_zip.resolve()
    ev=o.ROOT/'validation/offline_skinning_v20261202.7';result={'status':'NOT_VERIFIED','native_baseline':{},'cases':{}}
    with zipfile.ZipFile(o.ARCHIVE) as z:
        for key in ('pylon','wing','nacelle'):
            name=next(n for n in z.namelist() if n.replace('\\','/').endswith(f'pipeline/components/{key}/candidate.json'))
            report=json.loads(z.read(name));assert report['native_version']=='OpenVSP 3.50.5' and not report['pylon_blend']
            for file,field in [('candidate_samples.npz','samples_sha256'),('CRM-HS-candidate.vsp3','model_sha256')]:
                assert hashlib.sha256(z.read(name.replace('candidate.json',file))).hexdigest()==report[field]
    fresh=np.load(o.ROOT/'validation/offline_skinning_v20261202.5/fresh_reference.npz')
    cuts=np.concatenate([np.array(q) for z in [3.1585,3.16,3.165] for _,q in read(ev/'cad_sections'/f'pylon_cut_{z}.json')['trimmed']])
    if a.step:
        if o.sha256(a.step)!=STEP_HASH:raise ValueError('Unexpected STEP hash')
        faces,bounds,_=read_cad(a.step);expected=np.array([f['bbox_m'] for f in read(o.ROOT/'data/manifest.json')['faces']]);order=match_faces(bounds,expected);faces=[faces[i] for i in order];bounds=bounds[order]
    with tempfile.TemporaryDirectory(prefix='crm_caps_') as tmp:
        work=Path(tmp);o.SECTION_EXE=o.compile_section(a.openvsp_source,work,a.compiler);exe=compile_airfoil(work,a.compiler)
        w=np.linspace(0,4,131);rib,_=ribs(o.read('pylon'),w,exe);u=np.linspace(0,7,65);g=o.grid('pylon');q=np.empty_like(g);lo=u<1;hi=u>6;side=~(lo|hi)
        q[lo]=flat_cap(rib[0],u[lo]);q[hi]=flat_cap(rib[-1],u[hi]-6,False);q[side]=linear_skin(rib,u[side]-1)
        err=np.linalg.norm(q-g,axis=-1);assert err.max()<1e-9
        for key,mask in [('lower',lo),('upper',hi),('side',side)]:result['native_baseline'][key]=dict(n=int(err[mask].size),max_m=float(err[mask].max()))
        # N2 uses current validated C0 data; the wing is the exact saved native grid.
        n2=read(o.ROOT/'design_intent/nacelle.json');ns=shell(eval_data(n2,np.linspace(0,13,261),np.linspace(0,4,521)));ws=shell(o.grid('wing'))
        for name in ('P14','P20'):
            data=read(ev/'candidates'/f'{name}.json');g,rib=full_grid(data,exe);ps=shell(g);loc=ps[1];row={}
            for tag,ref in [('original',o.ref),('fresh',fresh)]:
                d,_=o.distance(loc,ref['pylon_points']);row[tag]=o.stats(d,ref['pylon_weights'])
            d,_=o.distance(loc,cuts);row['lower_cut_unweighted_mm']=o.stats(d,np.ones(len(d)))
            for key,i,sh in [('lower',0,ns),('upper',-1,ws)]:
                cap=flat_cap(rib[i],np.linspace(0,1,17),i==0);row[key]=summary(signed(cap.reshape(-1,3),sh));_,area=triangles(cap);row[key]['area_m2']=float(area.sum())
            # Material witness points on sampled chord-interior strips.
            r,_=ribs(data,np.linspace(0,4,129),exe);s=linear_skin(r,np.linspace(0,len(r)-1,4*(len(r)-1)+1));x=s[:,:65];y=s[:,::-1][:,:65];pts=np.concatenate([(x*(1-t)+y*t).reshape(-1,3) for t in [.25,.5,.75]])
            dp=signed(pts,ps);row['overlap_witness']={}
            for key,sh in [('nacelle',ns),('wing',ws)]:
                sd=signed(pts,sh);j=np.argmax(np.minimum(-dp,-sd));row['overlap_witness'][key]=dict(n=int(((dp<-.005)&(sd<-.005)).sum()),point_m=pts[j].tolist(),pylon_signed_m=float(dp[j]),other_signed_m=float(sd[j]))
            if a.step:row['reverse']=reverse_sample(g,ns,ws,faces,bounds)
            result['cases'][name]=row;print(name,row,flush=True)
            del g,ps,loc
        assert read(o.ROOT/'validation/offline_skinning_v20261202.8/previous_intent/pylon.json')['sections']==read(ev/'candidates/P20.json')['sections']
    (a.output/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()

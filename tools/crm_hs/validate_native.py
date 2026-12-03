"""Optional native evaluation of additional CAD points and local surface coordinates."""
import argparse
import json
from pathlib import Path
import numpy as np
from finalize_model import load_model, read, write, sha256
from build_model import DEFAULT_DATA, ROOT

EVIDENCE=ROOT/'examples/models/CRM-HS/validation/geometry'

def holdout(data, model, out):
    """Native forward comparison on CAD samples not used for design selection."""
    vsp,ids,_=load_model(data,model)
    from validate_geometry import statistics
    aircraft=read(data/'aircraft.json')
    refpath=EVIDENCE/'holdout_reference.npz'
    rows={};arrays={}
    with np.load(refpath) as ref:
        for k,gid in ids.items():
            print('[START] holdout', k, flush=True)
            p=ref[k+'_points'];w=ref[k+'_weights'];vec=[vsp.vec3d(*map(float,x)) for x in p];ds=[];feet=[]
            for i in range(int(vsp.GetTotalNumSurfs(gid))):
                u,v,d=vsp.ProjVecPnt01(gid,i,vec);ds.append(np.asarray(d,float));feet.append(np.array([(q.x(),q.y(),q.z()) for q in vsp.CompVecPnt01(gid,i,list(u),list(v))]))
            ds=np.asarray(ds);feet=np.asarray(feet);assert np.isfinite(ds).all() and np.isfinite(feet).all() and np.all(ds>=0)
            ix=np.argmin(ds,axis=0);d=ds[ix,np.arange(len(p))];foot=feet[ix,np.arange(len(p))]
            stats=statistics(d,w);limits=aircraft['tolerances_m'][k];row={'statistics_m':stats,'tolerances_m':limits,'threshold_status':'PASS' if all(stats[x]<=limit for x,limit in zip(('rms','p95','max'),limits)) else 'FAIL','max_point_m':p[d.argmax()].tolist(),'max_face':int(ref[k+'_faces'][d.argmax()])}
            rows[k]=row;arrays[k+'_points']=p;arrays[k+'_weights']=w;arrays[k+'_faces']=ref[k+'_faces'];arrays[k+'_distance_m']=d;arrays[k+'_foot']=foot;print(k,row,flush=True)
    # Native feature points are deliberately not area-weighted. Explicit local
    # physical station ranges and patch boundaries are sampled after reload.
    feature={}
    for key,gid in [('wing',ids['wing']),('pylon',ids['pylon'])]:
        stations=np.array([s['station_m'] for s in read(data/(key+'.json'))['sections']]);total=len(stations)+1
        intervals={'wing_root':(3.01,3.10),'wing_tip':(29.38145,stations[-1])} if key=='wing' else {'pylon_lower':(3.23,3.40),'pylon_upper':(4.15,4.38)}
        for name,(lo,hi) in intervals.items():
            z=np.unique(np.r_[np.linspace(lo,hi,33),stations[(stations>=lo)&(stations<=hi)]])
            u=(np.interp(z,stations,np.arange(len(stations)))+1)/total
            if name=='wing_tip':u=np.unique(np.r_[u,np.linspace(len(stations)/total,1,33)])
            w=np.linspace(0,1,49,endpoint=False);uu,ww=np.meshgrid(u,w,indexing='ij');q=np.array([(v.x(),v.y(),v.z()) for v in vsp.CompVecPnt01(gid,0,uu.ravel().tolist(),ww.ravel().tolist())]);assert np.isfinite(q).all()
            feature[name+'_points']=q;feature[name+'_uv']=np.c_[uu.ravel(),ww.ravel()]
    np.savez_compressed(out/'native_features.npz',**feature)
    np.savez_compressed(out/'holdout_forward.npz',**arrays)
    write(out/'holdout_forward.json',{'model_sha256':sha256(model),'reference_sha256':sha256(refpath),'feature_samples_sha256':sha256(out/'native_features.npz'),'scope':'Assigned native Geom, independent CAD points; forward exposure not certified. Threshold status is separate from execution status.','components':rows,'formal_acceptance':'NOT_VERIFIED'})


def new_pylon_holdout(data, model, out):
    """Additional research CAD points: include the three known lower exceedances."""
    vsp,ids,_=load_model(data,model)
    from validate_geometry import statistics
    refpath=EVIDENCE/'pylon_reference.npz'
    limits=read(data/'aircraft.json')['tolerances_m']['pylon']
    with np.load(refpath) as f:
        p=f['pylon_points'];w=f['pylon_weights'];faces=f['pylon_faces']
    assert len(p)==3119
    gid=ids['pylon'];vec=[vsp.vec3d(*map(float,x)) for x in p];ds=[];feet=[]
    for i in range(int(vsp.GetTotalNumSurfs(gid))):
        print('[START] pylon holdout surface', i, flush=True)
        u,v,d=vsp.ProjVecPnt01(gid,i,vec)
        ds.append(np.asarray(d,float));feet.append(np.array([(q.x(),q.y(),q.z()) for q in vsp.CompVecPnt01(gid,i,list(u),list(v))]))
    ds=np.asarray(ds);feet=np.asarray(feet);assert np.isfinite(ds).all() and np.isfinite(feet).all() and np.all(ds>=0)
    ix=np.argmin(ds,axis=0);d=ds[ix,np.arange(len(p))];foot=feet[ix,np.arange(len(p))]
    def region(mask):
        stats=statistics(d[mask],w[mask]);idx=np.flatnonzero(mask & (d>limits[2]))
        return {'statistics_m':stats,'threshold_status':'PASS' if all(stats[x]<=v for x,v in zip(('rms','p95','max'),limits)) else 'FAIL',
                'over_max_count':len(idx),'over_max_points':[{'point_m':p[j].tolist(),'face':int(faces[j]),'distance_m':float(d[j])} for j in idx]}
    upper=p[:,2]>=4.15
    rows={'all':region(np.ones(len(p),bool)),'upper':region(upper),'lower':region(~upper)}
    np.savez_compressed(out/'new_pylon_holdout.npz',points=p,weights=w,faces=faces,distance_m=d,foot=foot)
    write(out/'new_pylon_holdout.json',{'model_sha256':sha256(model),'reference_sha256':sha256(refpath),'tolerances_m':limits,'regions':rows,'formal_acceptance':'NOT_VERIFIED','scope':'Assigned native pylon; additional research CAD points, three lower exceedances observed offline. Upper selection verified separately. Not an exact exterior union.'})
    print(json.dumps(rows,indent=2),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('holdout','pylon'))
    p.add_argument('--data',type=Path,default=DEFAULT_DATA)
    p.add_argument('--model',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    (holdout if a.mode=='holdout' else new_pylon_holdout)(a.data.resolve(),a.model.resolve(),a.out.resolve())


if __name__=='__main__':main()

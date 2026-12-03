import csv, json, sys
from pathlib import Path
import numpy as np

def stats(x):
    a = np.asarray(x, float)
    a = a[np.isfinite(a)]
    if not a.size:
        return None
    return dict(count=int(a.size), rms=float(np.sqrt(np.mean(a*a))),
                p95=float(np.quantile(a,.95)), max=float(a.max()))


def angles(a,b,unoriented=False):
    denom=np.linalg.norm(a,axis=-1)*np.linalg.norm(b,axis=-1)
    out=np.full(denom.shape,np.nan)
    valid=denom>1e-12
    dot=np.sum(a*b,axis=-1)[valid]/denom[valid]
    out[valid]=np.degrees(np.arccos(np.clip(abs(dot) if unoriented else dot,-1,1)))
    return out


def triangles(g):
    a,b,c,d=g[:-1,:-1],g[1:,:-1],g[1:,1:],g[:-1,1:]
    return np.concatenate([np.stack([a,b,c],axis=-2).reshape(-1,3,3),np.stack([a,c,d],axis=-2).reshape(-1,3,3)])


def cut(tri,x):
    # Skip coplanar/degenerate cases. Use stations away from mesh vertex x values.
    d=tri[:,:,0]-x
    mask=(d.min(1)<0)&(d.max(1)>0)
    tri,d=tri[mask],d[mask]
    segments=[];normals=[]
    for t,s in zip(tri,d):
        p=[]
        for i,j in ((0,1),(1,2),(2,0)):
            if s[i]*s[j]<0:
                p.append(t[i]+s[i]/(s[i]-s[j])*(t[j]-t[i]))
        if len(p)!=2:continue
        n=np.cross(t[1]-t[0],t[2]-t[0]);length=np.linalg.norm(n)
        if length>1e-14:
            segments.append(np.asarray(p)[:,1:]);normals.append(n/length)
    return np.asarray(segments).reshape(-1,2,2),np.asarray(normals).reshape(-1,3)


def cross2(a,b):return a[...,0]*b[...,1]-a[...,1]*b[...,0]


def intersections(a,na,b,nb):
    if not len(a) or not len(b): return []
    p=a[:,0,None,:];q=b[None,:,0,:];r=(a[:,1]-a[:,0])[:,None,:];s=(b[:,1]-b[:,0])[None,:,:]
    den=cross2(r,s);valid=abs(den)>1e-14;safe=np.where(valid,den,1.)
    t=cross2(q-p,s)/safe;u=cross2(q-p,r)/safe
    i,j=np.where(valid&(t>=-1e-9)&(t<=1+1e-9)&(u>=-1e-9)&(u<=1+1e-9))
    yz=a[i,0]+t[i,j,None]*(a[i,1]-a[i,0]);ang=angles(na[i],nb[j],True)
    return [(float(y),float(z),float(v)) for (y,z),v in zip(yz,ang) if np.isfinite(v)]


def local_diagnostics(folder):
    report=json.loads((folder/'candidate.json').read_text())
    n=report['grid'];result={'status':'NOT_VERIFIED','grid':n,'model_sha256':report['model_sha256']}
    with np.load(folder/'candidate_samples.npz') as f:
        if 'fuselage_grid' in f and 'fairing_grid' in f:
            body=f['fuselage_grid'][0].reshape(n,2*n+1,3);fair=f['fairing_grid'][0].reshape(n,2*n+1,3)
            ta,tb=triangles(body),triangles(fair);lo=max(body[:,:,0].min(),fair[:,:,0].min());hi=min(body[:,:,0].max(),fair[:,:,0].max())
            rows=[];stations=[]
            if hi>lo:
                for x in lo+(np.arange(81)+.5)/81*(hi-lo):
                    a,na=cut(ta,x);b,nb=cut(tb,x);hits=intersections(a,na,b,nb)
                    stations.append({'x_m':float(x),'crossings':len(hits)})
                    rows.extend((float(x),*h) for h in hits)
            result['fairing_body_cross_sections']={'stations':stations,'stations_with_crossings':sum(r['crossings']>0 for r in stations),'normal_plane_angle_deg':stats([r[-1] for r in rows]),'status':'NOT_VERIFIED'}
            with (folder/'fairing_body_intersections.csv').open('w',newline='') as out:
                w=csv.writer(out);w.writerow(['x_m','y_m','z_m','acute_normal_plane_angle_deg']);w.writerows(rows)
    result['limitations']='Sampled triangle intersections only. Fairing intersections include potentially buried parts; tangential contacts may be missed; no crossing is not proof of a gap. Acute plane angles ignore normal orientation. No CAD seam accuracy, exact G1/G2, self-intersection or flow-through proof.'
    (folder/'local_continuity.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    return result



if __name__=='__main__':
    folder=Path(sys.argv[1])
    print(json.dumps(local_diagnostics(folder),indent=2,allow_nan=False))

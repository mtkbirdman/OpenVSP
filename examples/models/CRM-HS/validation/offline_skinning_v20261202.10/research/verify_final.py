from setup import *
from review_pylon_caps import summary
from shapely.geometry import Polygon
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRep import BRep_Tool
from OCP.TopLoc import TopLoc_Location
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from review_pylon_caps import triangles
import hashlib
# matched data lineage
rr=load(run/'pipeline/integrated/candidate.json');assert sha256(run/'pipeline/integrated'/rr['model'])==rr['model_sha256'];assert sha256(run/'pipeline/integrated/candidate_samples.npz')==rr['samples_sha256'];assert load(run/'data/pylon.json')['sections']==base['sections'];
print('verified source hashes',rr['model_sha256'],rr['samples_sha256'],flush=True)
# CAD mesh only for dense screening; exact OCCT on selected points
unionids=ids+[i for i in GROUPS['wing']+GROUPS['nacelle'] if i!=51];ps=[];ts=[];n=0
for i in unionids:
 f=faces[i-1];BRepMesh_IncrementalMesh(f,0.5,False,.08,True);l=TopLoc_Location();t=BRep_Tool.Triangulation_s(f,l);p=np.array([t.Node(j).Transformed(l.Transformation()).Coord() for j in range(1,t.NbNodes()+1)])/1000;tr=np.array([t.Triangle(j).Get() for j in range(1,t.NbTriangles()+1)])-1;ps.append(p);ts.append(tr+n);n+=len(p)
p=np.concatenate(ps);tr=np.concatenate(ts);vp=vtk.vtkPoints();vp.SetData(numpy_to_vtk(p,deep=True));vc=vtk.vtkCellArray();vc.SetData(numpy_to_vtkIdTypeArray(np.arange(0,3*len(tr)+1,3,dtype=np.int64),deep=True),numpy_to_vtkIdTypeArray(tr.ravel().astype(np.int64),deep=True));poly=vtk.vtkPolyData();poly.SetPoints(vp);poly.SetPolys(vc);cl=vtk.vtkStaticCellLocator();cl.SetDataSet(poly);cl.BuildLocator()
ws=shell(np.load('/tmp/p27work/wing_dense.npy'));ns=shell(np.load('/tmp/p27work/nacelle_dense.npy'));g=np.load(run/'pipeline/integrated/candidate_samples.npz');ws0=shell(g['wing_grid'][0].reshape(65,131,3));ns0=shell(g['nacelle_grid'][0].reshape(65,131,3))
refs={'original':np.load(run/'data/reference_samples.npz'),'native_holdout':np.load(run/'native_health/holdout/holdout_forward.npz'),'v9_holdout':np.load(o.ROOT/'validation/offline_skinning_v20261202.9/pylon_holdout.npz'),'new_holdout':np.load('/tmp/p27work/new_reference.npz')}
# Dense physical grid across upper region, independent spacing from screening. include native physical stations
z0=np.unique(feat['pylon_upper_points'][:,2].round(10));w0=np.unique(feat['pylon_upper_uv'][:,1])*4;z=np.unique(np.r_[np.linspace(4.15,4.38,117),np.linspace(4.30,4.37,141),z0]);w=np.unique(np.r_[np.linspace(0,4,97),np.linspace(1.4,2.6,241)]); print('dense grid',len(z),len(w),flush=True)
res={}
for name in sys.argv[1:]:
 d=load(Path('/tmp/p27work/candidates')/(name+'.json'));st=np.array([s['station_m'] for s in d['sections']]);row={'xsec':len(st),'stations':st.tolist()};r,_=ribs(d,w0,exe);q=linear_skin(r,np.interp(z0,st,np.arange(len(st)))).reshape(-1,3);sd0=np.minimum(signed(q,ws0),signed(q,ns0));sd=np.minimum(signed(q,ws),signed(q,ns));keep=sd>=-.005;k0=sd0>=-.005;dd,_=o.distance(cl,q[keep]);ix0=np.argsort(dd)[-32:];de0,ff=distance(q[keep][ix0],unionids,True);da=dd;row['native_physical_grid']={'n':len(q),'kept':int(keep.sum()),'coarse_kept':int(k0.sum()),'classification_changed':int(np.sum(keep!=k0)),'mesh_proxy':o.stats(dd,np.ones(len(dd))),'max_point':q[keep][dd.argmax()].tolist(),'mesh_over30':int((dd>.03).sum()),'exact_top32_max_mm':float(de0.max()*1000),'exact_top32_max_face':int(ff[de0.argmax()])};print(name,'matched',row['native_physical_grid'],flush=True)
 # Dense approximate reference over all upper region. Exact re-evaluation of 200 largest + 300 uniform unique points.
 r,_=ribs(d,w,exe);qq=linear_skin(r,np.interp(z,st,np.arange(len(st))));p=qq.reshape(-1,3);# use narrow screening bbox to avoid many irrelevant hidden rear points? retain all upper
 s=np.minimum(signed(p,ws0),signed(p,ns0));p=p[s>=-.005];dm,_=o.distance(cl,p);ix=np.unique(np.r_[np.argsort(dm)[-40:],np.random.default_rng(1003).choice(len(p),40,replace=False)]);sd1=np.minimum(signed(p[ix],ws),signed(p[ix],ns));ix=ix[sd1>=-.005];de,ff=distance(p[ix],unionids,True);row['dense']={'n':int(qq.shape[0]*qq.shape[1]),'kept':len(p),'mesh_proxy':o.stats(dm,np.ones(len(dm))),'mesh_max_point':p[dm.argmax()].tolist(),'exact_subset_n':len(ix),'exact_subset_max':float(de.max()*1000),'exact_subset_max_point':p[ix][de.argmax()].tolist(),'exact_subset_face':int(ff[de.argmax()]),'exact_subset_over30':int((de>.03).sum()),'mesh_exact_max_diff_mm':float(np.max(abs(dm[ix]-de))*1000)};print(name,'dense',row['dense'],flush=True)
 # candidate full mesh forward, convergence 60x521 -> 100x801 (store max change)
 for n,nw in [(45,401),(80,641)]:
  gg,rib=full_grid(d,exe,n=n,nw=nw);loc=o.mesh(gg);fwd={};arrays={}
  for tag,rf in refs.items():
   a,_=o.distance(loc,rf['pylon_points']);fwd[tag]=o.stats(a,rf['pylon_weights']);arrays[tag]=a
  row[f'forward_{n}_{nw}']=fwd
  if n==45:
   low=arrays;sh=shell(gg);row['closed_sampled']=True;row['upper_cap']=summary(signed(flat_cap(rib[-1],np.linspace(0,1,17),False).reshape(-1,3),ws));
   # local cross sections closed simple check, count invalid incl baseline
   zz=np.unique(np.r_[np.linspace(4.15,4.38,231),st[st>=4.15]]);q=linear_skin(rib,np.interp(zz,st,np.arange(len(st))));bad=[float(z) for z,xy in zip(zz,q) if not Polygon(xy[:,:2]).is_valid];row['section_polygon_invalid_z']=bad
   # sample chord interior witness only upper zone, and check wing overlap
   w2=np.linspace(0,4,129);r2,_=ribs(d,w2,exe);q2=linear_skin(r2,np.interp(np.linspace(4.2,4.49,60),st,np.arange(len(st))));p2=((q2[:,:65]+q2[:,::-1][:,:65])/2).reshape(-1,3);dp=signed(p2,sh);dw=signed(p2,ws);i=np.argmax(np.minimum(-dp,-dw));row['overlap_witness']={'pylon_signed_mm':float(dp[i]*1000),'wing_signed_mm':float(dw[i]*1000),'point':p2[i].tolist()};del sh
  else:row['forward_resolution_max_delta_mm']={tag:float(np.max(abs(a-low[tag]))*1000) for tag,a in arrays.items()}
  del gg,loc
 print(name,'forward',row['forward_80_641'],'topology',row['section_polygon_invalid_z'],flush=True)
 res[name]=row;Path('/tmp/p27work/verify_final_results.json').write_text(json.dumps(res,indent=2));

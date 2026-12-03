from setup import *
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRep import BRep_Tool
from OCP.TopLoc import TopLoc_Location
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
# CAD triangle locator, coarse screening only
ps=[];ts=[];n=0
for i in ids+GROUPS['wing']+GROUPS['nacelle']:
 if i==51:continue
 f=faces[i-1];BRepMesh_IncrementalMesh(f,0.5,False,.08,True);l=TopLoc_Location();t=BRep_Tool.Triangulation_s(f,l);p=np.array([t.Node(j).Transformed(l.Transformation()).Coord() for j in range(1,t.NbNodes()+1)])/1000;tr=np.array([t.Triangle(j).Get() for j in range(1,t.NbTriangles()+1)])-1;ps.append(p);ts.append(tr+n);n+=len(p)
p=np.concatenate(ps);tr=np.concatenate(ts);vp=vtk.vtkPoints();vp.SetData(numpy_to_vtk(p,deep=True));vc=vtk.vtkCellArray();vc.SetData(numpy_to_vtkIdTypeArray(np.arange(0,3*len(tr)+1,3,dtype=np.int64),deep=True),numpy_to_vtkIdTypeArray(tr.ravel().astype(np.int64),deep=True));poly=vtk.vtkPolyData();poly.SetPoints(vp);poly.SetPolys(vc);cl=vtk.vtkStaticCellLocator();cl.SetDataSet(poly);cl.BuildLocator()
# Saved native wing grid (same classification resolution as native feature review)
g=np.load(run/'pipeline/integrated/candidate_samples.npz');ws=shell(g['wing_grid'][0].reshape(65,131,3));ns=shell(g['nacelle_grid'][0].reshape(65,131,3));
refs=[np.load(run/'data/reference_samples.npz'),np.load(run/'native_health/holdout/holdout_forward.npz'),np.load(o.ROOT/'validation/offline_skinning_v20261202.9/pylon_holdout.npz')];
# same physical stations and W as native feature samples, plus denser upper grid
z=np.unique(np.r_[feat['pylon_upper_points'][:,2].round(10),np.linspace(4.30,4.37,71)]);w=np.unique(np.r_[np.linspace(0,4,49),np.linspace(1.45,2.55,111)]);w=np.sort(w);print('grid',len(z),len(w),flush=True)
# Local forward sample on trimmed cuts, excluding candidates' own stations for final later
cutfiles=sorted(Path('/tmp/p27work/cuts').glob('*.json'));cuts={float(f.stem):load(f) for f in cutfiles};
candidates={'P27':base}
def make(name,move=None,add=None):
 d=deepcopy(base)
 if move:
  for a,b in move:
   if b not in cuts or 'section' not in cuts[b]:return
   j=next(i for i,s in enumerate(d['sections']) if s['station_m']==a);d['sections'][j]=deepcopy(cuts[b]['section'])
 if add:
  for a in add:
   if a not in cuts or 'section' not in cuts[a]:return
   d['sections'].append(deepcopy(cuts[a]['section']))
 d['sections'].sort(key=lambda s:s['station_m']);candidates[name]=d
for b in [4.343,4.344,4.345]:
 make(f'add_4.32_move335_4.338_move360_{b}',[(4.335,4.338),(4.36,b)],add=[4.32])
 make(f'move300_4.31_move335_4.338_move360_{b}',[(4.3,4.31),(4.335,4.338),(4.36,b)])
make('add_4.32_4.345_move335_4.338',[(4.335,4.338)],add=[4.32,4.345])
make('add_4.32_4.343_move335_4.3375',[(4.335,4.3375)],add=[4.32,4.343])
make('add_4.32_move335_4.3375_move360_4.343',[(4.335,4.3375),(4.36,4.343)],add=[4.32])
# focus on exposed near front: classify only where wing/nacelle close; mesh candidate global for fwd
out=Path('/tmp/p27work/candidates');out.mkdir(exist_ok=True);results={}
for name,d in candidates.items():
 r,_=ribs(d,w,exe);pts=linear_skin(r,np.interp(z,[s['station_m'] for s in d['sections']],np.arange(len(r)))).reshape(-1,3);# only evaluate forward X<32, z>=4.30; all original point set separately later
 sel=(pts[:,0]<32)&(pts[:,2]>=4.30);p=pts[sel];sd=np.minimum(signed(p,ws),signed(p,ns));p=p[sd>=-.005];dist,_=o.distance(cl,p);row={'n':len(p),'local_mesh_reverse':o.stats(dist,np.ones(len(dist))),'max_point':p[dist.argmax()].tolist()}
 gg,_=full_grid(d,exe,n=35,nw=301);loc=o.mesh(gg)
 for j,rf in enumerate(refs):
  dd,_=o.distance(loc,rf['pylon_points']);row['fwd'+str(j)]=o.stats(dd,rf['pylon_weights'])
 results[name]=row;print(name,json.dumps(row),flush=True);(out/(name+'.json')).write_text(json.dumps(d));Path('/tmp/p27work/screen5_results.json').write_text(json.dumps(results,indent=2));del gg,loc

# reuse tested research definitions without executing the trials
exec(open('/tmp/crm/wing_combined_201.py').read().split('from review_c0 import eval_data')[0])
from review_c0 import eval_data
from review_pylon_caps import shell,signed,triangles
from review_wing import flat_cap
from validate_geometry import exact_distances
from extract_geometry import GROUPS
from pathlib import Path
o.SECTION_EXE=Path('/tmp/crm/work/section_curve');step=next(Path('/mnt/data').glob('*.stp'));assert sha256(step)==STEP_HASH
faces,bounds,_=read_cad(step);order=match_faces(bounds,np.array(json.loads((o.HERE.parent/'face_signatures.json').read_text())['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order]
sh=[]
for k in ['fuselage','fairing']:
 d=json.loads((o.ROOT/'design_intent'/f'{k}.json').read_text());num=len(d['sections'])-1;grid=eval_data(d,np.linspace(0,num,num*60+1),np.linspace(0,4,321));grid=np.concatenate([flat_cap(grid[0],np.linspace(0,1,9))[:-1],grid,flat_cap(grid[-1],np.linspace(0,1,9),False)[1:]]) if k=='fairing' else np.concatenate([grid,flat_cap(grid[-1],np.linspace(0,1,9),False)[1:]]);sh.append(shell(grid))
for tag,d in [('W26',load('wing')),('W28',json.loads(Path('/tmp/crm/research9/candidates/wing_W28_research.json').read_text()))]:
 w=np.linspace(0,4,521);rr=ribs(d,w);num=len(rr)-1;side=linear_skin(rr,np.linspace(0,num,num*60+1));s=d['sections'][-1];L=d['cap_extension_m']/max(.5*s['chord_m']*np.ptp(np.r_[np.array(s['upper'])[:,1],np.array(s['lower'])[:,1]]),1e-5);end=cap(d,np.linspace(0,1,101),w,L);grid=np.concatenate([flat_cap(rr[0],np.linspace(0,1,9))[:-1],side,end[1:]]);tri,area=triangles(grid);rng=np.random.default_rng(9345);ix=rng.choice(len(area),800,p=area/area.sum());v=rng.random((800,2));v[v.sum(1)>1]=1-v[v.sum(1)>1];pts=tri[ix,0]+v[:,0,None]*(tri[ix,1]-tri[ix,0])+v[:,1,None]*(tri[ix,2]-tri[ix,0]);sd=np.minimum(signed(pts,sh[0]),signed(pts,sh[1]));keep=sd>=-.005; ids=[i for i in GROUPS['wing'] if i!=51];idx=np.array(ids)-1;dd,ff=exact_distances(pts[keep],[faces[i] for i in idx],bounds[idx],True);row=dict(n=800,kept=int(keep.sum()),assigned_mm=o.stats(dd,np.ones(len(dd))),max_point=pts[keep][np.argmax(dd)].tolist(),max_face=int(np.array(ids)[ff[np.argmax(dd)]]));print(tag,json.dumps(row),flush=True);Path('/tmp/crm/v9_'+tag+'_global.json').write_text(json.dumps(row,indent=2))

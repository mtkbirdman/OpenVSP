# setup from the actual previous research helper, without executing trials
exec(open('/tmp/crm/pylon_global.py').read().split('reference_samples(faces')[0])
# New CAD set held out until this comparison; also repeat the sampled material diagnostics.
sys.path.insert(0,"/tmp/crm/v9/OpenVSP-main/tools/crm_hs/research")
from wing_round import evaluate

wdata=load(Path('/tmp/crm/research9/candidates/wing_W28_research.json'));ww=np.linspace(0,4,521);wn=len(wdata['sections'])+1;wg=evaluate(wdata,np.linspace(0,wn,wn*60+1),ww,exe,Path('/tmp/crm/work/wing_cap'));ws=shell(wg);ns=shell(eval_data(load(o.ROOT/'design_intent/nacelle.json'),np.linspace(0,13,261),ww));
reference_samples(faces,bounds,Path('/tmp/crm'),seed=9297,density=100,filename='v9_pylon_holdout.npz',keys=('pylon',));rf=np.load('/tmp/crm/v9_pylon_holdout.npz');result={}
for tag,path in [('P27','/tmp/crm/research9/candidates/pylon_P27_research.json'),('P28_trial','/tmp/crm/v9_study/add_3.26_move_3.285.json')]:
 d=load(Path(path));grid,rib=full_grid(d,exe);ps=shell(grid);row={};dd,_=o.distance(ps[1],rf['pylon_points']);row['holdout_n']=len(dd);row['holdout_forward']=o.stats(dd,rf['pylon_weights']);row['holdout_max_point']=rf['pylon_points'][np.argmax(dd)].tolist()
 # Area-weighted independent triangle draw; local matched physical stations at lower joint.
 tri,area=triangles(grid);rng=np.random.default_rng(2027);ix=rng.choice(len(area),800,p=area/area.sum());v=rng.random((800,2));v[v.sum(1)>1]=1-v[v.sum(1)>1];pts=tri[ix,0]+v[:,0,None]*(tri[ix,1]-tri[ix,0])+v[:,1,None]*(tri[ix,2]-tri[ix,0]);
 z=np.linspace(3.23,3.34,23);w=np.linspace(0,4,41,endpoint=False);rr,_=ribs(d,w,exe);local=linear_skin(rr,np.interp(z,[s['station_m'] for s in d['sections']],np.arange(len(rr)))).reshape(-1,3)
 for k,pts in [('global_reverse',pts),('local_reverse',local)]:
  sd=np.minimum(signed(pts,ns),signed(pts,ws));keep=sd>=-.005;a,f=dist(pts[keep],GROUPS['pylon']);b,bf=dist(pts[keep],[i for i in GROUPS['wing']+GROUPS['nacelle'] if i!=51]);proxy=np.minimum(a,b);row[k]={'n':len(pts),'kept':int(keep.sum()),'assigned':o.stats(a,np.ones(len(a))),'proxy':o.stats(proxy,np.ones(len(a))),'proxy_max_point':pts[keep][np.argmax(proxy)].tolist(),'assigned_max_signed_mm':float(sd[keep][np.argmax(a)]*1000)}
 # ensure terminal cap retained with final W28
 cap=flat_cap(rib[-1],np.linspace(0,1,17),False);row['upper_cap']=summary(signed(cap.reshape(-1,3),ws))
 for key,sh in [('nacelle',ns),('wing',ws)]:
  z=np.linspace(3.16,4.49,134);r,_=ribs(d,np.linspace(0,4,65),exe);qq=linear_skin(r,np.interp(z,[s['station_m'] for s in d['sections']],np.arange(len(r))));pts=(qq[:,:32]+qq[:,::-1][:,:32])/2;pts=pts.reshape(-1,3);dp=signed(pts,ps);do=signed(pts,sh);k=int(np.argmax(np.minimum(-dp,-do)));row[key+'_overlap_witness']={'pylon_signed_m':float(dp[k]),'other_signed_m':float(do[k]),'point_m':pts[k].tolist()}
 print(tag,json.dumps(row),flush=True);result[tag]=row;Path('/tmp/crm/v9_pylon_final_results.json').write_text(json.dumps(result,indent=2));del grid,ps

from setup import *
out=Path('/tmp/p27work/cuts');out.mkdir(exist_ok=True)
for z in [4.3,4.31,4.32,4.3225,4.325,4.33,4.335,4.34,4.345,4.35,4.35125,4.355,4.36,4.365,4.37,4.38]:
 t,e=cut(z);p={'trimmed':[(i,c.tolist()) for i,c in t],'underlying':[(i,c.tolist()) for i,c in e]}
 try:
  s=chordwise_section(t,e,z);s['blend_seed']=deepcopy(base['sections'][16]['blend_seed']);p['section']=s; print(z,'chord',s['chord_m'],'LE',s['le_m'],'coverage',s['two_side_coverage'],flush=True)
 except ValueError as err:print(z,err,flush=True)
 (out/f'{z}.json').write_text(json.dumps(p))

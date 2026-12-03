from setup import *
out=Path('/tmp/p27work/cuts');out.mkdir(exist_ok=True)
for z in [4.25,4.26,4.265,4.27,4.275,4.28,4.285,4.29,4.295]:
 t,e=cut(z);p={'trimmed':[(i,c.tolist()) for i,c in t],'underlying':[(i,c.tolist()) for i,c in e]}
 try:
  s=chordwise_section(t,e,z);s['blend_seed']=deepcopy(base['sections'][16]['blend_seed']);p['section']=s; print(z,'chord',s['chord_m'],'LE',s['le_m'],'coverage',s['two_side_coverage'],flush=True)
 except ValueError as err:print(z,err,flush=True)
 (out/f'{z}.json').write_text(json.dumps(p))

"""Reviewed CRM C0 reconstruction: position-only, one/two tangents, zero curvature.
No end caps, general C1/C2 or nonzero curvature. Not OpenVSP runtime.
"""
from pathlib import Path
import argparse,json,tempfile
import numpy as np
import offline_skinning as o

def eval_data(data,u,w,only=None):
 assert all(s['skinning']['continuity']==0 for s in data['sections']), 'Only reviewed C0 intervals are supported'
 ss=data['sections'];pm,p,sc=o.prepare(data,w);out=np.full((len(u),len(w),3),np.nan)
 for i in range(len(ss)-1):
  if only is not None and i not in only:continue
  terms=[(0,0,p[i]),(1,0,p[i+1])]
  for end,j,side in [(0,i,'L' if i==0 else 'R'),(1,i+1,'L')]:
   v=ss[j]['skinning']['sides'].get(side)
   if v is None:continue
   terms.append((end,1,o.derivative(ss[j],side,pm[j],w,sc[j])))
   if v.get('curvature') is not None:
    assert np.max(np.abs(v['curvature']))==0
    terms.append((end,2,np.zeros_like(p[j])))
  from math import factorial
  n=len(terms);a=np.array([[factorial(k)/factorial(k-d)*t**(k-d) if k>=d else 0 for k in range(n)] for t,d,_ in terms]);c=np.linalg.solve(a,np.array([p for _,_,p in terms]).reshape(n,-1)).reshape(n,len(w),3)
  sel=(u>=i-1e-12)&(u<=i+1+1e-12);t=u[sel]-i;out[sel]=np.einsum('ik,kwd->iwd',t[:,None]**np.arange(n)[None,:],c)
 return out

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--openvsp-source',type=Path,required=True);ap.add_argument('--baseline-zip',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--compiler',default='g++');a=ap.parse_args()
 o.ARCHIVE=a.baseline_zip.resolve();out={'status':'NOT_VERIFIED','baseline_checks':{},'candidates':{}}
 a.output.mkdir(parents=True,exist_ok=False)
 with tempfile.TemporaryDirectory(prefix='crm_c0_') as work:
  o.SECTION_EXE=o.compile_section(a.openvsp_source,Path(work),a.compiler)
  for key,total in [('fuselage',9),('fairing',4),('nacelle',13)]:
   data=o.read(key);u=np.linspace(0,total,65);p=eval_data(data,u,np.linspace(0,4,131));g=o.grid(key);err=np.linalg.norm(g-p,axis=-1);finite=err[np.isfinite(err)];out['baseline_checks'][key]={'max_m':float(finite.max()),'n':len(finite)};assert finite.max()<1e-9
  ev=o.ROOT/'validation/offline_skinning_v20261202.4/candidates'
  for key,names in [('fuselage',['B0','B1_corrected','B2_corrected','B3_rear57']),('fairing',['F5','F6_lobe45','F7_lobe_consistent']),('nacelle',['N0','N1','N2_midpoint','N3_inlet_ring'])]:
   for name in names:
    data=json.loads((ev/(name+'.json')).read_text());n=len(data['sections'])-1;g=eval_data(data,np.linspace(0,n,n*120+1),np.linspace(0,4,521));dist,_=o.distance(o.mesh(g),o.ref[key+'_points']);out['candidates'][name]=o.stats(dist,o.ref[key+'_weights']);print(key,name,out['candidates'][name],flush=True)
  for key in ('fuselage','fairing','nacelle'):
   data=json.loads((o.ROOT/'validation/offline_skinning_v20261202.4/intent_snapshot'/f'{key}.json').read_text());n=len(data['sections'])-1;g=eval_data(data,np.linspace(0,n,n*240+1),np.linspace(0,4,1041));dist,_=o.distance(o.mesh(g),o.ref[key+'_points']);out['candidates'][key+'_intent_fine']=o.stats(dist,o.ref[key+'_weights'])
 (a.output/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()

"""C0 reconstruction with optional zero second derivatives."""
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


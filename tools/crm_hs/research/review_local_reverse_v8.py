"""Matched physical-station local reverse diagnostics for manual v8 trials.
Not an area-weighted global reverse test or a certified exterior union.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import offline_skinning as o
from review_c0 import eval_data
from review_wing import ribs,linear_skin
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from extract_geometry import read_cad,match_faces,GROUPS,STEP_HASH,sha256
from validate_geometry import mesh_shell,classify_exposure,exact_distances,statistics


def main(a):
    ev=a.output;run=a.run;report=json.loads((run/'pipeline/integrated/candidate.json').read_text());sample=run/'pipeline/integrated/candidate_samples.npz'
    if sha256(sample)!=report['samples_sha256'] or sha256(a.step)!=STEP_HASH:raise ValueError('Input hash mismatch')
    o.SECTION_EXE=a.work/'section_curve';exe=a.work/'file_airfoil';g=np.load(sample);keys=list(report['components']);n=report['grid'];shells={k:[mesh_shell(x.reshape(n,2*n+1,3)) for x in g[k+'_grid']] for k in keys}
    faces,bounds,_=read_cad(a.step);order=match_faces(bounds,np.array(json.loads((o.HERE.parent/'face_signatures.json').read_text())['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order]
    def cad(p,ids):return exact_distances(p,[faces[i-1] for i in ids],bounds[np.array(ids)-1])
    def stats(d):return statistics(d) if len(d) else None
    results={'status':'NOT_VERIFIED','scope':'paired physical stations and identical perimeter parameters, unweighted local samples; existing native adjacent grids, 5 mm junction margin; not global reverse or exact Boolean','model_sha256':report['model_sha256'],'cases':{}}
    for key,names in [('fuselage',['B8','B10_rear6345','B12_rear604_base']),('pylon',['P20','P26_upper434'])]:
        others=[(f'{k}:{i}',s) for k,ss in shells.items() if k!=key for i,s in enumerate(ss)]
        ids=GROUPS[key]+(GROUPS['seal'] if key=='fuselage' else [])
        adj=(GROUPS['horizontal_tail'] if key=='fuselage' else GROUPS['nacelle']+[i for i in GROUPS['wing'] if i!=51])
        for name in names:
            d=json.loads((ev/'candidates'/f'{name}.json').read_text());secs=d['sections'];stations=np.array([s['station_m'] for s in secs]);count=len(secs)-1
            if key=='fuselage':
                x=np.array([59.5,60.0,60.4,60.8,62.5,63.45,64.0,64.7]);w=np.r_[np.linspace(0,1,7,endpoint=False),np.linspace(3,4,7,endpoint=False)];gg=eval_data(d,np.linspace(0,count,120*count+1),w);p=np.empty((len(x),len(w),3));p[:,:,0]=x[:,None]
                if (np.diff(gg[:,:,0],axis=0)<-1e-8).any():raise ValueError('Nonmonotone sampled body')
                for j in range(len(w)):
                    for c in [1,2]:p[:,j,c]=np.interp(x,gg[:,j,0],gg[:,j,c])
            else:
                x=np.array([4.18,4.225,4.25,4.28,4.32,4.34,4.36]);w=np.linspace(0,4,16,endpoint=False);r,_=ribs(d,w,exe);p=linear_skin(r,np.interp(x,stations,np.arange(len(stations))))
            p=p.reshape(-1,3);labels,reasons=classify_exposure(p,others);dist=cad(p,ids);keep=np.isin(labels,['exposed','junction']);other=cad(p[keep],adj) if keep.any() else np.array([])
            row=dict(n=len(p),regions={t:int((labels==t).sum()) for t in ['exposed','junction','internal','unknown']},assigned_all=stats(dist),assigned_exposed_junction=stats(dist[keep]),assigned_exposed=stats(dist[labels=='exposed']),adjacent_proxy=stats(np.minimum(dist[keep],other)))
            results['cases'][name]=row;np.savez_compressed(ev/f'{name}_local_reverse.npz',points=p,distance_m=dist,classification=labels,reason=reasons,adjacent_proxy_m=np.minimum(dist[keep],other),kept=keep);print(name,row,flush=True);(ev/'local_reverse.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['step','run','work','output']:p.add_argument('--'+name,type=Path,required=True)
    main(p.parse_args())

"""Render reference projections from the saved native UV sampling, not a GUI screenshot."""
import argparse
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from build_model import ROOT

SAMPLE=ROOT/'examples/models/CRM-HS'
COLORS={'wing':'#9bb5cb','horizontal_tail':'#9bb5cb','fuselage':'#d4dce2','fairing':'#b7c4cc','nacelle':'#c3d3dd','pylon':'#96aab7'}


def render(candidate, out):
    out.mkdir(parents=True,exist_ok=True)
    report=json.loads((candidate/'candidate.json').read_text()); n=report['grid']
    with np.load(candidate/'candidate_samples.npz') as arrays:
        triangles=[];colors=[]
        for key,color in COLORS.items():
            for g in arrays[key+'_grid']:
                g=g.reshape(n,2*n+1,3)
                a,b,c,d=g[:-1,:-1],g[1:,:-1],g[1:,1:],g[:-1,1:]
                tri=np.concatenate([np.stack([a,b,c],axis=-2).reshape(-1,3,3),np.stack([a,c,d],axis=-2).reshape(-1,3,3)])
                normal=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]); area=np.linalg.norm(normal,axis=1); keep=area>1e-12
                tri=tri[keep];normal=normal[keep]/area[keep,None]
                import matplotlib.colors as mcolors
                light=np.array([-.3,-.4,.866]);shade=.68+.32*np.abs(normal@light)
                triangles.append(tri); colors.append(np.array(mcolors.to_rgb(color))[None,:]*shade[:,None])
        tri=np.concatenate(triangles);rgb=np.concatenate(colors)
    for name,axes,depth,title,labels in [('CRM-Top.png',(0,1),2,'Top view',('X [m]','Y [m]')),('CRM-Front.png',(1,2),0,'Front view',('Y [m]','Z [m]')),('CRM-Left.png',(0,2),1,'Side view',('X [m]','Z [m]'))]:
        order=np.argsort(tri[:,:,depth].mean(axis=1))
        if name!='CRM-Top.png':order=order[::-1]
        xy=tri[order][:,:,axes]; fig,ax=plt.subplots(figsize=(10,7 if name=='CRM-Top.png' else 3.2),layout='constrained')
        ax.add_collection(PolyCollection(xy,facecolors=rgb[order],edgecolors='face',linewidths=.08,antialiased=False))
        ax.autoscale(); ax.margins(.04);ax.set_aspect('equal');ax.set_xlabel(labels[0]);ax.set_ylabel(labels[1]);ax.set_title(f'CRM-HS | {title} | Native UV samples, v20261202.10');ax.grid(alpha=.15);ax.set_axisbelow(True)
        fig.savefig(out/name,dpi=160);plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--candidate',type=Path,default=SAMPLE/'validation/geometry');p.add_argument('--out',type=Path,required=True);a=p.parse_args();render(a.candidate,a.out)

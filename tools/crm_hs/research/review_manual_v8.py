"""Evaluate explicit local rear-body and upper-pylon candidates from the v7 native run.
No iterative optimizer. New measured section positions are prescribed by the design review.
"""
import argparse,copy,json,sys,tempfile
from pathlib import Path
import numpy as np
import offline_skinning as o
from review_c0 import eval_data
from review_wing import compile_airfoil, ribs,linear_skin,flat_cap
from review_pylon_caps import full_grid
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from extract_geometry import read_cad,match_faces,section_curves,base_face,GROUPS,STEP_HASH,sha256
from fit_fuselage import half_section
from fit_pylon import chordwise_section,RECOVER


def dump(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def load(p):return json.loads(p.read_text())

def rear_rib(cuts,x):
    zc,h,gap=half_section(cuts[:,1:]);k=len(h)//2
    def arc(p):
        d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];return np.column_stack([np.interp(np.linspace(0,d[-1],25),d,p[:,j]) for j in range(2)])
    rb=arc(h[k::-1]);tr=arc(h[:k-1:-1]);ring=np.vstack([rb[:-1],rb[::-1][:-1]*[-1,1],tr[::-1][:-1]*[-1,1],tr[:-1]])
    return dict(station_m=x,centre_2d_m=[0,zc],width_m=float(np.ptp(ring[:,0])),height_m=float(np.ptp(ring[:,1])),type='FILE_FUSE',shape_parms={},points_2d_m=ring.tolist(),anchors_yz_m=(np.array([h[-1],h[k],h[0]])+[0,zc]).tolist(),source_faces=[29],max_angular_gap_deg=gap,provenance='cad',exposure='unknown',reason='Measured rear section; fixed normalized height 0.5 right landmark.')


def make_rear(b,x,section):
    q=copy.deepcopy(b);ss=q['sections'];old_sc=o.prepare(b,np.linspace(0,4,5))[2];j=int(np.searchsorted([s['station_m'] for s in ss],x));ss.insert(j,section);section['skinning']=dict(continuity=0,symmetry='RL',sides={},curvature=None)
    new_sc=o.prepare(q,np.linspace(0,4,5))[2]
    # Preserve physical tangent of all unchanged intervals; reparameterize only split interval.
    for i,s in enumerate(ss):
        if i==j:continue
        old=i if i<j else i-1
        for v in s['skinning']['sides'].values():
            if v is not None:v['strength']=(np.array(v['strength'])*old_sc[old]/new_sc[i]).tolist()
    for i,side,dx in [(j-1,'R',x-ss[j-1]['station_m']), (j+1,'L',ss[j+1]['station_m']-x)]:
        v=ss[i]['skinning']['sides'][side];ang=np.radians(v['angle']);slew=np.radians(v['slew']);v['strength']=(dx/(new_sc[i]*np.cos(ang)*np.cos(slew))).tolist()
    d=np.asarray(section['local_derivative_yz']);rad=np.array([d[0,1],d[1,0],-d[2,1]]);cross=np.array([0,-d[1,1],0]);angle=np.degrees(np.arctan2(rad,np.hypot(1,cross)));slew=np.degrees(np.arctan(cross))
    for side,dx in [('L',x-ss[j-1]['station_m']),('R',ss[j+1]['station_m']-x)]:section['skinning']['sides'][side]=dict(angle=angle.tolist(),slew=slew.tolist(),strength=(dx*np.sqrt(1+rad**2+cross**2)/new_sc[j]).tolist())
    return q


def main(a):
    out=a.output;out.mkdir(parents=True,exist_ok=True);(out/'candidates').mkdir(exist_ok=True);(out/'cad_sections').mkdir(exist_ok=True)
    if sha256(a.step)!=STEP_HASH:raise ValueError('STEP hash mismatch')
    baseline=o.ROOT/'validation/offline_skinning_v20261202.8/previous_intent';b=load(baseline/'fuselage.json');p=load(baseline/'pylon.json')
    o.ARCHIVE=a.baseline_zip;o.SECTION_EXE=a.work/'section_curve';exe=a.work/'file_airfoil';a.work.mkdir(parents=True,exist_ok=True)
    if not o.SECTION_EXE.is_file() or not exe.is_file():o.SECTION_EXE=o.compile_section(a.openvsp_source,a.work,'g++');exe=compile_airfoil(a.work,'g++')
    # Compare the reconstructed coordinate arrays to the native arrays saved in the run.
    import zipfile,io
    with zipfile.ZipFile(a.baseline_zip) as arc:
        native_actual=np.load(io.BytesIO(arc.read(next(k for k in arc.namelist() if k.replace(chr(92),'/').endswith('/comparison/native_comparison.npz')))))
    native=np.load(a.reference_grid); replay={}
    for k,data in [('fuselage',b),('pylon',p)]:
        u=native[k+'_u'];w0=native[k+'_w']*4
        if k=='fuselage':
            # FUSELAGE side rows; upper FLAT cap excluded from reference.
            q=eval_data(b,u*len(b['sections']),w0)
        else:
            rib,_=ribs(data,w0,exe);t=u*(len(rib)+1);q=np.empty_like(native[k+'_xyz']);lo=t<1;hi=t>len(rib);mid=~(lo|hi);q[lo]=flat_cap(rib[0],t[lo]);q[hi]=flat_cap(rib[-1],t[hi]-len(rib),False);q[mid]=linear_skin(rib,t[mid]-1)
        ok=np.isfinite(q).all(axis=-1);err=np.linalg.norm(q[ok]-native_actual[k+'_native'][ok],axis=-1);assert ok.all() and err.max()<1e-9;replay[k]={'n':int(ok.sum()),'max_m':float(err.max())};print('replay',k,replay[k],flush=True)
    faces,bounds,_=read_cad(a.step);order=match_faces(bounds,np.array(load(o.HERE.parent/'face_signatures.json')['bbox_m']));faces=[faces[i] for i in order];bounds=bounds[order]
    cases={'B8':b,'P20':p};x=63.45
    rr=[]
    for station in [x-.05,x,x+.05]:
        cut=np.concatenate(section_curves([faces[28]],[station,0,0],[1,0,0],401));np.save(out/'cad_sections'/f'body_{station:.2f}.npy',cut);rr.append(rear_rib(cut,station))
    section=rr[1];section['local_derivative_yz']=((np.array(rr[2]['anchors_yz_m'])-np.array(rr[0]['anchors_yz_m']))/.1).tolist()
    cases['B10_rear6345']=make_rear(b,x,section)
    x=60.4;rr=[]
    for station in [x-.05,x,x+.05]:
        cut=np.concatenate(section_curves([faces[28]],[station,0,0],[1,0,0],401));np.save(out/'cad_sections'/f'body_{station:.2f}.npy',cut);rr.append(rear_rib(cut,station))
    section=rr[1];section['local_derivative_yz']=((np.array(rr[2]['anchors_yz_m'])-np.array(rr[0]['anchors_yz_m']))/.1).tolist()
    cases['B11_rear604']=make_rear(cases['B10_rear6345'],x,section)
    # Face 29 is trimmed at the tail seal; its underlying surface gives the
    # complete basic-body meridian. Keep seal distances in the evaluation.
    rr=[];underlying=base_face(faces[28])
    for station in [x-.05,x,x+.05]:
        cut=np.concatenate(section_curves([underlying],[station,0,0],[1,0,0],401));np.save(out/'cad_sections'/f'base29_{station:.2f}.npy',cut);rr.append(rear_rib(cut,station))
    section=rr[1];section['local_derivative_yz']=((np.array(rr[2]['anchors_yz_m'])-np.array(rr[0]['anchors_yz_m']))/.1).tolist();section['provenance']='reconstructed';section['reason']='Underlying Face 29 complete meridian through trimmed tail-seal region; Seal 33 retained in evaluation.'
    cases['B12_rear604_base']=make_rear(cases['B10_rear6345'],x,section)
    # Two distinct observed upper-lobe transitions, not a numerical search.
    ids=GROUPS['pylon'];bbox=np.r_[bounds[np.array(ids)-1,:3].min(0),bounds[np.array(ids)-1,3:].max(0)];base={i:base_face(faces[i-1]) for i in RECOVER}
    for z in [4.225,4.25,4.34]:
        trim=[];extended=[]
        for i in ids:
            if bounds[i-1,2]-.0002<=z<=bounds[i-1,5]+.0002:trim.extend((i,c) for c in section_curves([faces[i-1]],[0,0,z],[0,0,1],301))
            if i in base and bounds[i-1,2]-.15<=z<=bounds[i-1,5]+.15:
                for c in section_curves([base[i]],[0,0,z],[0,0,1],301):
                    if np.all(c[:,:2]>=bbox[:2]-.20) and np.all(c[:,:2]<=bbox[3:5]+.20):extended.append((i,c))
        cutpath=out/'cad_sections'/f'pylon_{z}.json';dump(cutpath,dict(z=z,trimmed=[(i,c.tolist()) for i,c in trim],underlying=[(i,c.tolist()) for i,c in extended]))
        try:s=chordwise_section(trim,extended,z)
        except ValueError as e:print('cut rejected',z,str(e),flush=True);continue
        s['reason']='CAD upper transition section; bounded underlying completion, visibility unresolved';s['blend_seed']=copy.deepcopy(p['sections'][11]['blend_seed']);q=copy.deepcopy(cases['P25_upper425'] if z==4.34 else p);j=int(np.searchsorted([s['station_m'] for s in q['sections']],z));q['sections'].insert(j,s);q['design_intent_source_cuts'].append('validation/offline_skinning_v20261202.8/cad_sections/'+cutpath.name);cases[{4.225:'P24_upper4225',4.25:'P25_upper425',4.34:'P26_upper434'}[z]]=q
    fresh=np.load(o.ROOT/'validation/offline_skinning_v20261202.5/fresh_reference.npz');result={'status':'NOT_VERIFIED','replay':replay,'candidates':{}}
    for name,data in cases.items():
        dump(out/'candidates'/f'{name}.json',data);key='fuselage' if name.startswith('B') else 'pylon';count=len(data['sections'])-1
        if key=='fuselage':g=eval_data(data,np.linspace(0,count,count*120+1),np.linspace(0,4,521))
        else:g,_=full_grid(data,exe)
        loc=o.mesh(g);row={}
        for label,ref in [('original',o.ref),('fresh',fresh)]:
            d,foot=o.distance(loc,ref[key+'_points']);row[label]=o.stats(d,ref[key+'_weights']);np.savez_compressed(out/f'{name}_{label}.npz',distance_m=d,foot=foot)
        if key=='pylon':
            le=np.array([s['le_m'] for s in data['sections']]);delta=np.diff(le,axis=0);row['max_LE_sweep_deg']=float(np.max(np.abs(np.degrees(np.arctan2(delta[:,0],np.hypot(delta[:,1],delta[:,2]))))))
        else:row['min_dx_sample_m']=float(np.diff(g[:,:,0],axis=0).min())
        result['candidates'][name]=row;print(name,row,flush=True);dump(out/'manual_results.json',result);del g,loc

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['step','baseline-zip','reference-grid','openvsp-source','work','output']:p.add_argument('--'+name,type=Path,required=True)
    main(p.parse_args())

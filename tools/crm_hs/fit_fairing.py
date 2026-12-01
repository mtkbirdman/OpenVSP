"""Separate belly fairing from trimmed CAD faces 10 and 21.

The hidden top and end closures are design hypotheses, not observed OML.
"""
import numpy as np
from fit_fuselage import fit_section, skinning, local_derivative


def fit_fairing(faces,bounds):
    from extract_geometry import section_curves
    ids=[10,21]
    def cut(x):
        curves=section_curves([faces[i-1] for i in ids],[x,0,0],[1,0,0],201)
        if not curves: raise ValueError(f'No fairing cut at {x}')
        p=np.concatenate(curves)[:,1:]
        # Complete only the unobserved upper side towards a point inside barrel.
        # Preserve observed side extremum and bottom. The CAD cut may be split
        # by the wing; the Cartesian gap is provisional, not certified hidden.
        return np.vstack((p,[0.,5.616956],[0.,p[:,1].min()]))
    sections=[]
    for i,x in enumerate([21.70,25.,31.5,38.,42.16]):
        print(f'  fairing station {i+1}/5 x={x}',flush=True)
        if i in (0,4):
            z=3.8
            s=dict(station_m=x,centre_2d_m=[0,z],type='POINT',width_m=0.,height_m=0.,points_2d_m=[],shape_parms={},anchors_yz_m=[[0,z]]*3,source_faces=ids,provenance='reconstructed',exposure='unknown')
        else:
            s=fit_section(cut(x),x,ids);d=local_derivative(cut,x)
            if d is not None:s['local_derivative_yz']=d
            s['derivative_source']='local CAD cuts' if d is not None else 'sparse PCHIP fallback'
            s['provenance']='reconstructed';s['exposure']='unknown'
        sections.append(s)
    return dict(sections=skinning(sections),representation='independent_fairing_v3',notes=['Five stations; hidden top/ends and wing-trim gaps are provisional. Check full external union, intersection lines and normals before acceptance.'])

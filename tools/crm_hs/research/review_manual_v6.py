"""Replay v20261202.6 manual candidates and two fixed CAD evaluation sets.
No native model generation, automated search or formal acceptance.
"""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import zipfile
import numpy as np
import offline_skinning as o
from review_c0 import eval_data
from review_wing import compile_airfoil, ribs, linear_skin, surface


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--openvsp-source', type=Path, required=True)
    ap.add_argument('--baseline-zip', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--compiler', default='g++')
    a=ap.parse_args()
    a.output.mkdir(parents=True,exist_ok=False)
    ev=o.ROOT/'validation/offline_skinning_v20261202.6'
    o.ARCHIVE=a.baseline_zip.resolve()
    result={'status':'NOT_VERIFIED','baseline_checks':{},'candidates':{}}
    with zipfile.ZipFile(o.ARCHIVE) as z:
        files={n.replace('\\','/'):n for n in z.namelist()}
        for key in ('fuselage','fairing','nacelle','pylon'):
            name=next(n for n in files if n.endswith(f'pipeline/components/{key}/candidate.json'))
            report=json.loads(z.read(files[name]))
            assert report['native_version']=='OpenVSP 3.50.5' and not report['pylon_blend']
            for filename,digest in [('candidate_samples.npz','samples_sha256'),('CRM-HS-candidate.vsp3','model_sha256')]:
                target=name.rsplit('/',1)[0]+'/'+filename
                assert hashlib.sha256(z.read(files[target])).hexdigest()==report[digest]
    with tempfile.TemporaryDirectory(prefix='crm_v6_') as tmp:
        work=Path(tmp)
        o.SECTION_EXE=o.compile_section(a.openvsp_source,work,a.compiler)
        exe=compile_airfoil(work,a.compiler)
        for key,total in [('fuselage',9),('fairing',4),('nacelle',13)]:
            g=eval_data(o.read(key),np.linspace(0,total,65),np.linspace(0,4,131))
            err=np.linalg.norm(g-o.grid(key),axis=-1);err=err[np.isfinite(err)]
            assert err.max()<1e-9
            result['baseline_checks'][key]={'n':len(err),'max_m':float(err.max())}
        r,tc=ribs(o.read('pylon'),np.linspace(0,4,131),exe)
        u=np.linspace(0,7,65)-1;sel=(u>=0)&(u<=5)
        err=np.linalg.norm(linear_skin(r,u[sel])-o.grid('pylon')[sel],axis=-1)
        assert err.max()<1e-9
        result['baseline_checks']['pylon']={'n':int(err.size),'max_m':float(err.max()),'rms_m':float(np.sqrt(np.mean(err**2))),'thickness_ratios':tc}
        fresh=np.load(o.ROOT/'validation/offline_skinning_v20261202.5/fresh_reference.npz')
        cases={'fuselage': ['B7', 'B8_cockpit405', 'B9_cockpit410'], 'fairing': ['F11', 'F12_front222', 'F13_rear409', 'F14_both'], 'pylon': ['P9', 'P10_lower_branch', 'P11_lower_transition', 'P12_upper_core', 'P13_core_lower_branch', 'P14_upper_transition'], 'nacelle': ['N2']}
        for key,names in cases.items():
            for name in names:
                data=json.loads((ev/'candidates'/f'{name}.json').read_text()) if name!='N2' else json.loads((o.ROOT/'design_intent/nacelle.json').read_text())
                n=len(data['sections'])-1
                g=surface(data,exe)[0] if key=='pylon' else eval_data(data,np.linspace(0,n,n*120+1),np.linspace(0,4,521))
                loc=o.mesh(g)
                row={}
                for tag,ref in [('original',o.ref),('fresh',fresh)]:
                    dist,_=o.distance(loc,ref[key+'_points']);row[tag]=o.stats(dist,ref[key+'_weights'])
                result['candidates'][name]=row;print(name,row,flush=True)
                del loc,g
        # Replay the frozen selected v6 candidates (current intent may have advanced).
        for key,name in [('fuselage', 'B8_cockpit405'), ('fairing', 'F14_both'), ('pylon', 'P14_upper_transition')]:
            data=json.loads((ev/'candidates'/f'{name}.json').read_text());n=len(data['sections'])-1
            g=surface(data,exe)[0] if key=='pylon' else eval_data(data,np.linspace(0,n,n*120+1),np.linspace(0,4,521))
            ds,_=o.distance(o.mesh(g),o.ref[key+'_points']);v=o.stats(ds,o.ref[key+'_weights']);np.testing.assert_allclose(v,result['candidates'][name]['original'],atol=1e-8)
            del g
    (a.output/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':main()

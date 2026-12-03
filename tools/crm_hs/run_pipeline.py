"""Generate or validate CRM-HS in separate, supervised native processes."""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time

COMPONENTS=('wing','horizontal_tail','fuselage','nacelle','pylon','fairing')
# Physical junction neighborhoods. These are not a complete CAD Boolean union.
ADJACENT={'wing':('fuselage','fairing','pylon'), 'horizontal_tail':('fuselage',),
          'fuselage':('wing','horizontal_tail','fairing'), 'fairing':('wing','fuselage'),
          'nacelle':('pylon',), 'pylon':('wing','nacelle')}
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def input_fingerprint(data, *, builder_sha256=None):
    # Bind every input, not just manifest metadata, and the builder implementation.
    names=['manifest.json','aircraft.json','reference_samples.npz',*[k+'.json' for k in COMPONENTS]]
    hashes={name:sha256(data/name) for name in names}
    if (data/'fit_samples.npz').is_file(): hashes['fit_samples.npz']=sha256(data/'fit_samples.npz')
    hashes['builder']=builder_sha256 or sha256(HERE/'build_model.py')
    hashes['junction_neighbors']=ADJACENT
    return hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest()


def replace_with_retry(temp, target):
    """Retain atomic replacement; tolerate temporary Windows file locks."""
    for attempt in range(8):
        try:
            temp.replace(target)
            return
        except PermissionError:
            if attempt==7: raise
            time.sleep(min(.1*2**attempt,2.))


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode',choices=('build','validate'))
    ap.add_argument('--data',type=Path,default=ROOT/'examples/models/CRM-HS/data')
    ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--model',type=Path,help='Existing full VSP3 for validation')
    ap.add_argument('--step',type=Path)
    ap.add_argument('--cad-python',type=Path)
    ap.add_argument('--cad-conda-env')
    ap.add_argument('--conda-exe',default='conda')
    ap.add_argument('--grid',type=int,default=65)
    ap.add_argument('--reverse-count',type=int,default=1000)
    ap.add_argument('--timeout',type=float,default=7200)
    ap.add_argument('--heartbeat',type=float,default=30)
    ap.add_argument('--extended',action='store_true',help='Additional CAD points, local features and 10 CompGeom cases')
    a=ap.parse_args(argv)
    if min(a.timeout,a.heartbeat)<=0 or a.grid<17 or a.reverse_count<100:
        ap.error('positive deadlines, grid>=17 and reverse-count>=100 required')
    if a.mode=='validate' and not all(p and p.is_file() for p in (a.model,a.step,a.cad_python)):
        ap.error('validate requires existing --model, --step and --cad-python')
    if a.extended and a.mode!='validate':ap.error('--extended requires validate')
    data=a.data.resolve(); out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    sys.path.insert(0,str(ROOT/'tools'))
    from run_native_pytest import execute_command
    env=os.environ.copy();env.update(PYTHONUNBUFFERED='1',MPLBACKEND='Agg',CONDA_REPORT_ERRORS='false')
    native=[sys.executable,'-u']; common=['--data',str(data)]
    stages=[]
    if a.mode=='build':
        stages.append(('build',native+[str(HERE/'build_model.py'),*common,'--output',str(out/'geometry')]))
        stages.append(('equalize',native+[str(HERE/'finalize_model.py'),'equalize',*common,'--model',str(out/'geometry/CRM-HS-candidate.vsp3'),'--out',str(out/'final')]))
        stages.append(('verify',native+[str(HERE/'finalize_model.py'),'verify',*common,'--model',str(out/'final/CRM-HS.vsp3'),'--out',str(out/'verification')]))
    else:
        cad=[str(a.cad_python.resolve())]
        if a.cad_conda_env:cad=[a.conda_exe,'run','--no-capture-output','-n',a.cad_conda_env,*cad]
        stages.append(('measure',native+[str(HERE/'build_model.py'),*common,'--measure-model',str(a.model.resolve()),'--output',str(out/'measured'),'--grid',str(a.grid)]))
        stages.append(('validate',cad+['-u',str(HERE/'validate_geometry.py'),*common,'--step',str(a.step.resolve()),'--candidate',str(out/'measured'),'--output',str(out/'cad'),'--reverse-count',str(a.reverse_count)]))
        if a.extended:
            stages.append(('intersections',native+[str(HERE/'local_diagnostics.py'),str(out/'measured')]))
            for mode in ('holdout','pylon'):
                stages.append((mode,native+[str(HERE/'validate_native.py'),mode,*common,'--model',str(a.model.resolve()),'--out',str(out/mode)]))
            stages.append(('features',cad+['-u',str(HERE/'validate_features.py'),'--candidate',str(out/'measured'),'--holdout',str(out/'holdout'),'--step',str(a.step.resolve()),'--out',str(out/'features')]))
            for case in (*COMPONENTS,'body','wing_pylon','nacelle_pylon','all'):
                stages.append(('compgeom_'+case,native+[str(HERE/'finalize_model.py'),'compgeom',*common,'--model',str(a.model.resolve()),'--out',str(out/'compgeom'/case),'--case',case]))
    records={name:{'status':'NOT_RUN'} for name,_ in stages}
    def save():
        tmp=out/'stage_status.tmp';tmp.write_text(json.dumps({'formal_acceptance':'NOT_VERIFIED','stages':records},indent=2),encoding='utf-8');replace_with_retry(tmp,out/'stage_status.json')
    save()
    for name,cmd in stages:
        log=out/(name+'.log');records[name]={'status':'RUNNING','log':str(log)};save()
        print('[START]',name,flush=True)
        status,elapsed,rc=execute_command(cmd,log,a.timeout,a.heartbeat,env=env,cwd=ROOT)
        records[name].update(status=status,seconds=elapsed,returncode=rc);save()
        print('[END]',name,status,elapsed,flush=True)
        if status!='PASSED':return 1
    return 0


if __name__=='__main__':sys.exit(main())

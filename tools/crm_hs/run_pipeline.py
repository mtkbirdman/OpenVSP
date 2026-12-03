"""Isolated CRM builds, diagnostics and integration. Never promote the legacy model."""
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


def legacy_v9_fingerprint(data):
    # Exact original v9 builder; standalone measurement path is unchanged.
    return input_fingerprint(data,builder_sha256='b0fad1b39061421ac998a380c52db7c3ead07e6f04bb091b1b213f2fa07e921e')


def reusable(folder, key, fingerprint, grid, pylon_blend=False):
    try:
        report=json.loads((folder/'candidate.json').read_text(encoding='utf-8'))
        return (report['component']==key and report['grid']==grid and report['reloaded'] is True
                and '3.50.5' in report['native_version'] and report['input_fingerprint']==fingerprint and report.get('pylon_blend',False)==pylon_blend
                and set(report['components'])==({key} if key!='all' else set(COMPONENTS))
                and report['model']=='CRM-HS-candidate.vsp3'
                and sha256(folder/report['model'])==report['model_sha256']
                and sha256(folder/'candidate_samples.npz')==report['samples_sha256'])
    except (OSError, ValueError, KeyError, TypeError):
        return False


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
    ap.add_argument('--data',type=Path,required=True)
    ap.add_argument('--step',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--components',nargs='+',choices=(*COMPONENTS,'all'),default=['all'])
    ap.add_argument('--cad-python',type=Path,required=True,help='Python in activated CAD environment or executable with DLL paths configured')
    ap.add_argument('--cad-conda-env',help='If supplied, invoke CAD Python via conda run -n ENV')
    ap.add_argument('--conda-exe',default='conda')
    ap.add_argument('--grid',type=int,default=65)
    ap.add_argument('--reverse-count',type=int,default=500)
    ap.add_argument('--heartbeat',type=float,default=30)
    ap.add_argument('--build-timeout',type=float,default=900)
    ap.add_argument('--validate-timeout',type=float,default=1800)
    ap.add_argument('--pylon-blend',action='store_true',help='Experimental pylon edge blending (off by default)')
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--integrated-only',action='store_true',help='Resume verified standalone v9/current artifacts and their existing diagnostics')
    args=ap.parse_args(argv)
    if args.integrated_only and (not args.resume or args.components!=['all']):
        ap.error('--integrated-only requires --resume --components all')
    if min(args.heartbeat,args.build_timeout,args.validate_timeout)<=0 or args.grid<17 or args.reverse_count<100:
        ap.error('positive deadlines, grid>=17, reverse-count>=100 required')
    data=args.data.resolve(); out=args.output.resolve(); step=args.step.resolve()
    fingerprint=input_fingerprint(data)
    if not step.is_file(): ap.error('STEP file missing')
    sys.path.insert(0,str(ROOT/'tools'))
    from run_native_pytest import execute_command
    out.mkdir(parents=True,exist_ok=args.resume)
    logs=out/'logs'; logs.mkdir(exist_ok=True)
    parts=out/'components'; parts.mkdir(exist_ok=True)
    val=out/'validation'; val.mkdir(exist_ok=True)
    keys=COMPONENTS if 'all' in args.components else tuple(dict.fromkeys(args.components))
    records={}
    env=os.environ.copy(); env.update(PYTHONUNBUFFERED='1',CONDA_REPORT_ERRORS='false',MPLBACKEND='Agg')
    cad=[str(args.cad_python.resolve())]
    if args.cad_conda_env:
        cad=[args.conda_exe,'run','--no-capture-output','-n',args.cad_conda_env,*cad]
    manifest=dict(input_fingerprint=fingerprint,step_sha256=sha256(step),grid=args.grid,pylon_blend=args.pylon_blend,reverse_count=args.reverse_count,components=list(keys),builder_python=sys.executable,cad_command=cad)
    prior_records={}
    if args.integrated_only:
        prior=json.loads((out/'run_manifest.json').read_text())
        old_status=json.loads((out/'run_status.json').read_text())
        for field in ('step_sha256','grid','pylon_blend','reverse_count','components'):
            if prior[field]!=manifest[field]: raise RuntimeError(f'Previous run differs: {field}')
        for key in COMPONENTS:
            folder=parts/key
            if not any(reusable(folder,key,fp,args.grid,args.pylon_blend) for fp in (fingerprint,legacy_v9_fingerprint(data))):
                raise RuntimeError(f'Invalid saved standalone: {key}')
            summary=json.loads((val/key/'summary.json').read_text())
            report=json.loads((folder/'candidate.json').read_text())
            record=old_status['stages']['validate_'+key]
            if (record['status'] not in ('PASSED','REUSED') or summary['model_sha256']!=report['model_sha256']
                or summary['reference_samples_sha256']!=report['reference_samples_sha256'] or set(summary['components'])!={key}
                or summary['components'][key]['reverse']['n']!=args.reverse_count):
                raise RuntimeError(f'Invalid prior standalone validation: {key}')
            prior_records['validate_'+key]=dict(record,status='REUSED')
    # Keep previous metadata when resuming, just as we keep previous logs.
    for filename in ('run_manifest.json','run_status.json'):
        old=out/filename
        if old.exists():
            i=1
            while (out/f'{filename}.previous{i}').exists(): i+=1
            old.rename(out/f'{filename}.previous{i}')
    (out/'run_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    pipeline_status='RUNNING'
    def save_status():
        status_file=out/'run_status.json'
        temp=status_file.with_suffix('.tmp')
        temp.write_text(json.dumps(dict(pipeline_status=pipeline_status,formal_acceptance='NOT_VERIFIED',stages=records),indent=2),encoding='utf-8')
        replace_with_retry(temp,status_file)
    def stage(label,command,timeout):
        print('[START] '+label,flush=True)
        # Never overwrite an earlier diagnostic log on resume.
        log=logs/(label+'.log'); i=1
        while log.exists():
            log=logs/f'{label}.{i}.log'; i+=1
        print(f'  log={log}',flush=True)
        records[label]=dict(status='RUNNING',log=str(log)); save_status()
        try:
            status,seconds,code=execute_command(command,log,timeout,args.heartbeat,env=env,cwd=ROOT)
        except KeyboardInterrupt:
            records[label]['status']='INTERRUPTED'; save_status(); raise
        except OSError as exc:
            status,seconds,code='LAUNCH_FAILED',0,None
            log.write_text(str(exc),encoding='utf-8')
        records[label]=dict(status=status,seconds=seconds,returncode=code,log=str(log));save_status()
        print(f'[END] {label}: {status} ({seconds:.1f}s) log={log}',flush=True)
        return status=='PASSED'
    def preserve(folder):
        if folder.exists():
            i=1
            while folder.with_name(folder.name+f'.previous{i}').exists(): i+=1
            folder.rename(folder.with_name(folder.name+f'.previous{i}'))
    def build(key,folder,extra=()):
        if args.resume and key!='all' and reusable(folder,key,fingerprint,args.grid,args.pylon_blend):
            records['build_'+key]=dict(status='REUSED');save_status();return True
        preserve(folder)
        label='build_'+key
        ok=stage(label,[sys.executable,'-u',str(HERE/'build_model.py'),'--data',str(data),'--component',key,'--output',str(folder),'--grid',str(args.grid),*(['--pylon-blend'] if args.pylon_blend else []),*extra],args.build_timeout)
        if ok and not reusable(folder,key,fingerprint,args.grid,args.pylon_blend):
            records[label].update(status='FAILED',reason='Missing or invalid candidate artifacts');save_status();return False
        return ok
    def validate(key,folder):
        target=val/key;preserve(target)
        label='validate_'+key
        ok=stage(label,[*cad,'-u',str(HERE/'validate_geometry.py'),'--data',str(data),'--step',str(step),'--candidate',str(folder),'--output',str(target),'--reverse-count',str(args.reverse_count)],args.validate_timeout*(len(COMPONENTS) if key=='all' else 1))
        if ok:
            try:
                summary=json.loads((target/'summary.json').read_text())
                records[label]['geometry_diagnostics']={k:v['diagnostic_threshold_status'] for k,v in summary['components'].items()}
                records[label]['external_diagnostics']={k:v['external_diagnostic_threshold_status'] for k,v in summary['components'].items()}
            except (OSError,ValueError,KeyError,TypeError) as exc:
                records[label].update(status='FAILED',reason=f'Missing/invalid validation summary: {exc}');ok=False
            save_status()
        return ok
    success={}; diagnostics=[]
    try:
        for key in keys:
            if args.integrated_only:
                success[key]=True; diagnostics.append(True)
                records['build_'+key]=dict(status='REUSED');records['validate_'+key]=prior_records['validate_'+key];save_status();continue
            success[key]=build(key,parts/key)
            if success[key]: diagnostics.append(validate(key,parts/key))
            else: records['validate_'+key]=dict(status='NOT_RUN');save_status()
        if 'all' in args.components:
            if all(success.values()):
                folder=out/'integrated'
                success['all']=build('all',folder,('--parts',str(parts),*(['--reuse-v9-parts'] if args.integrated_only else [])))
                if success['all']: diagnostics.append(validate('all',folder))
                else: records['validate_all']=dict(status='NOT_RUN')
            else:
                records['build_all']=dict(status='NOT_RUN');records['validate_all']=dict(status='NOT_RUN')
        ok=all(success.values()) and all(diagnostics)
        pipeline_status='COMPLETED' if ok else 'FAILED'
        return 0 if ok else 1
    except KeyboardInterrupt:
        pipeline_status='INTERRUPTED'
        return 130
    except Exception:
        pipeline_status='FAILED'
        raise
    finally:
        save_status()

if __name__=='__main__': sys.exit(main())

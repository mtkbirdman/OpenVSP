"""Materialize an explicitly reviewed CRM design; no search or native optimizer.

Keep the automatic CAD seed immutable. A revision contains complete replacement
component JSONs and reasons, bound to the seed. Generate a new data directory
for the existing native builder. No VSP3 XML editing or implicit promotion.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import shutil
from run_pipeline import COMPONENTS


def content_hash(path):
    """Ignore Git LF/CRLF changes for JSON; retain byte identity for NPZ."""
    p=Path(path);raw=p.read_bytes()
    if p.suffix=='.json': raw=raw.replace(b'\r\n',b'\n')
    return hashlib.sha256(raw).hexdigest()


def load(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def materialize(data, intent, output):
    data,intent,output=(Path(p).resolve() for p in (data,intent,output))
    if output.exists() or data in output.parents or intent in output.parents:
        raise ValueError('Use a new output directory outside the seed and intent directories')
    plan=load(intent/'manifest.json')
    if plan['schema_version']!=1 or plan['stage']!='manual_design_intent':
        raise ValueError('Unsupported design intent revision')
    expected={'manifest.json','aircraft.json','reference_samples.npz','fit_samples.npz',*[k+'.json' for k in COMPONENTS]}
    if set(plan['baseline_data_sha256'])!=expected:
        raise ValueError('Incomplete baseline identity')
    for name,digest in plan['baseline_data_sha256'].items():
        if content_hash(data/name)!=digest: raise ValueError('Seed mismatch: '+name)
    seed=load(data/'manifest.json')
    if seed['schema_version']!=3 or seed.get('design_stage','automatic_seed')!='automatic_seed':
        raise ValueError('Expected original schema 3 CAD seed')
    overrides=plan['overrides']
    if not set(overrides)<=set(COMPONENTS) or set(plan['unchanged'])!=set(COMPONENTS)-set(overrides):
        raise ValueError('All components must be explicitly changed or retained')
    for key,row in overrides.items():
        if row['file']!=key+'.json' or content_hash(intent/row['file'])!=row['sha256'] or not row['reason']:
            raise ValueError('Invalid intent override: '+key)
        replacement=load(intent/row['file'])
        if replacement['component']!=key or replacement['schema_version']!=load(data/(key+'.json'))['schema_version']:
            raise ValueError('Incompatible component override: '+key)
    output.mkdir(parents=True,exist_ok=False)
    for name in sorted(expected): shutil.copyfile(data/name,output/name)
    for key,row in overrides.items(): shutil.copyfile(intent/row['file'],output/(key+'.json'))
    seed.update(design_stage='manual_design_intent',design_intent_revision=plan['revision'],design_intent_manifest_sha256=content_hash(intent/'manifest.json'),baseline_model_sha256=plan['baseline_model_sha256'],design_intent_overrides=overrides,design_intent_unchanged=plan['unchanged'])
    (output/'manifest.json').write_text(json.dumps(seed,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    audit=dict(revision=plan['revision'],status='NOT_VERIFIED',source_manifest=plan,output_hashes={p.name:content_hash(p) for p in sorted(output.iterdir())})
    (output/'design_intent_audit.json').write_text(json.dumps(audit,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return audit


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,required=True)
    ap.add_argument('--intent',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(argv)
    audit=materialize(args.data,args.intent,args.output)
    print(json.dumps(dict(revision=audit['revision'],status=audit['status'],output=str(args.output)),indent=2))

if __name__=='__main__': main()

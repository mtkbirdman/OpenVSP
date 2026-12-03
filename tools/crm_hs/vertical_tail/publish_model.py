"""Publish a native integration result only after the measured gates pass."""
from pathlib import Path
import shutil
import tempfile
from contract import CRM, BASE_HASH, DATA, digest, read, write
from integrate_model import EVIDENCE, MODEL_NAME, CASES, evidence, require

REQUIRED_GATES = {'root_cap_sampled_containment','fuselage_overlap','horizontal_tail_no_overlap',
                  'compgeom_diagnostics','base_compgeom','base_unchanged','candidate_unchanged'}


def publication_record(out):
    out = Path(out)
    report = read(out/'integration.json')
    require(report['status']=='PASSED' and report['release_status']=='NOT_RELEASED', 'Integration has not passed')
    require(set(report['gates'])==REQUIRED_GATES and all(v is True for v in report['gates'].values()), 'Incomplete or failed integration gates')
    require(report['formal_geometry_acceptance']=='FAILED' and report['aerodynamic_validation']=='NOT_RUN', 'Incorrect acceptance status')
    require(report['native_version'].find('3.50.5')>=0, 'Unexpected native version')
    require(report['input_sha256']=={'base':BASE_HASH,'design':digest(DATA/'design_candidate.json'),
            'reference':digest(DATA/'native_reference.npz'),'acceptance':digest(EVIDENCE/'acceptance.json')}, 'Input provenance mismatch')
    for label in ('before_save','after_reload'):
        require(report[label]['tail_coordinates']['passed'] is True and all(r['passed'] is True for r in report[label]['tail_parameters']), f'Failed tail check: {label}')
    require(report['serialization']['passed'] is True, 'Serialization mismatch')
    require(digest(CRM/'CRM-HS.vsp3')==BASE_HASH, 'Base changed')
    require(digest(out/MODEL_NAME)==report['candidate_sha256'], 'Candidate hash mismatch')
    evidence()
    files=['integration.json','root_contact.npz','tail_samples.npz',*[f'compgeom_{k}.csv' for k in ('base',*CASES)]]
    return {'release_status':'RELEASED','integration_status':'PASSED','formal_geometry_acceptance':'FAILED',
            'global_geometry_acceptance':'PASSED','known_deviation':'Tip cap local RMS exceeds 5 mm',
            'aerodynamic_validation':'NOT_RUN','topology':'NOT_VERIFIED',
            'scope':'Geometry example; native sampled contact and CompGeom screens, not certified watertightness',
            'model':MODEL_NAME,'model_sha256':report['candidate_sha256'],'base_sha256':BASE_HASH,
            'files':{name:digest(out/name) for name in files}}


def publish(out):
    out=Path(out).resolve()
    record=publication_record(out)
    destination=CRM/'validation/integration'; model=CRM/MODEL_NAME
    require(not destination.exists() and not model.exists(),'Publication target already exists; will not overwrite')
    # Prepare all evidence before exposing the two new paths; rollback only our own output on failure.
    with tempfile.TemporaryDirectory(prefix='.vt-publish-',dir=CRM) as tmp:
        tmp=Path(tmp); folder=tmp/'integration'; folder.mkdir()
        for name,sha in record['files'].items():
            shutil.copyfile(out/name,folder/name)
            require(digest(folder/name)==sha,f'Publication copy mismatch: {name}')
        write(folder/'manifest.json',record)
        shutil.copyfile(out/MODEL_NAME,tmp/MODEL_NAME)
        require(digest(tmp/MODEL_NAME)==record['model_sha256'],'Publication model copy mismatch')
        folder.rename(destination)
        try:
            (tmp/MODEL_NAME).rename(model)
        except Exception:
            folder=destination.rename(tmp/'integration')
            raise
    return [model, *sorted(destination.iterdir())]


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True,help='Completed integration output directory')
    args=p.parse_args()
    for path in publish(args.output):
        print(path,flush=True)

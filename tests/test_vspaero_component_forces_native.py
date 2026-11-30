"""Native tests: stock 3.50.5 solver, mixed fixture, multi-case and CG checks."""
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

from openvsppy.vspaero import VSPAEROComponentForces as cf
from openvsppy.visualization import VSPAEROCpViewCapture as adb

FIXTURE = Path(__file__).parent / 'fixtures/native_solver_smoke'


@pytest.mark.native_solver
@pytest.mark.slow
def test_component_sweep_native(vspaero_binary, native_workspace):
    inputs = native_workspace/'inputs'; shutil.copytree(FIXTURE, inputs)
    base = inputs/'smoke'
    setup = base.with_suffix('.vspaero')
    original = setup.read_text()
    # Two angles, two Reynolds numbers and nonzero beta. A single fixed
    # wake iteration keeps the integration fixture reasonably inexpensive.
    text = cf._set_conditions(original, dict(AoA=[2.,4.],Beta=[1.],ReCref=[2.12e6,3e6]))
    setup.write_text(text)
    out = native_workspace/'output'
    polar, groups = cf.run_component_sweep(base,out,vspaero_binary=vspaero_binary,verbose=0)
    assert len(polar) == 4 and len(groups) == 16
    assert polar.AoA.tolist() == [2.,4.,2.,4.]
    assert polar['Re/1e6'].tolist() == [2.12,2.12,3.,3.]
    assert groups.GroupID.tolist() == [1,2,3,4]*4
    for key, rows in groups.groupby(list(cf.CONDITIONS),sort=False):
        row = polar.loc[(polar[list(cf.CONDITIONS)] == key).all(axis=1)].iloc[0]
        cols = ['CFxtot','CFytot','CFztot','CMix','CMiy','CMiz','CLtot','CDtot','CStot']
        np.testing.assert_allclose(rows[cols].sum(),row[cols],atol=1e-6,rtol=1e-5)
    path = out/'smoke.adb'
    assert [c.alpha_deg for c in adb.list_adb_cases(path)] == [2.,4.]
    first, second = adb.read_adb_case(path,1), adb.read_adb_case(path,2)
    assert first.cp.shape == second.cp.shape and not np.allclose(first.cp,second.cp)
    assert len(list(out.glob('*.polar'))) == 2
    assert not list(out.glob('*.group.[0-9]*')) and not list(out.glob('*.groups'))
    assert len(list(out.iterdir())) == 10
    assert (out/'smoke.history').read_text().count('Solver Case:') == 2
    assert (out/'smoke.lod').read_text().count('# Name') == 2
    assert not list(native_workspace.glob('.output-*'))
    # Compare with ordinary ungrouped one-point run at identical conditions.
    setup.write_text(cf._set_conditions(original,dict(AoA=[2.],Beta=[1.],ReCref=[2.12e6])))
    with (inputs/'standard.log').open('wb') as f:
        subprocess.run([str(vspaero_binary),'-omp','1','smoke'],cwd=inputs,stdout=f,stderr=subprocess.STDOUT,timeout=240,check=True)
    standard = cf._read_table(inputs/'smoke.polar',cf.POLAR_COLUMNS)[1]
    np.testing.assert_allclose(polar.iloc[0][list(cf.COEFFICIENTS)],standard.iloc[0][list(cf.COEFFICIENTS)],atol=1e-6,rtol=1e-5)
    np.testing.assert_array_equal(first.cp,adb.read_adb_case(inputs/'smoke.adb').cp)


@pytest.mark.native_vspaero
@pytest.mark.slow
def test_component_sweep_vsp3_api(native_vspaero_api, vspaero_binary, native_workspace):
    model = Path(__file__).parents[1]/'examples/models/G103A/G103A.vsp3'
    original = model.read_bytes()
    out = native_workspace/'component_output'
    polar, groups = cf.vsp_component_sweep(model,[2.],[.0857102],[2.12e6],output_dir=out,
                                           vsp=native_vspaero_api,vspaero_binary=vspaero_binary,
                                           wake_num_iter=3,wake_num_nodes=8,verbose=0)
    assert len(polar) == 1 and len(groups) >= 2
    assert model.read_bytes() == original
    assert (out/'G103A.vsp3').is_file()


@pytest.mark.native_solver
@pytest.mark.slow
def test_component_sweep_additional_outputs(vspaero_binary, native_workspace):
    inputs = native_workspace/'inputs'; shutil.copytree(FIXTURE, inputs)
    base = inputs/'smoke'; setup = base.with_suffix('.vspaero')
    original = setup.read_text()
    text = cf._set_conditions(original, dict(AoA=[2.,4.], ReCref=[2.12e6,3e6]))
    text = text.replace('NumberofSurveyPoints = 0', 'NumberofSurveyPoints = 2\n1 2 0 2\n2 3 1 2')
    text += '\nQuadTreeBufferLevels = 0\nNumberOfQuadTrees = 1\n1 2 0.25\n'
    text = text.replace('Write2DFEMFile = 0','Write2DFEMFile = 1').replace('WriteTecplotFile = 0','WriteTecplotFile = 1')
    setup.write_text(text)
    out = native_workspace/'extra'
    polar, groups = cf.run_component_sweep(base,out,vspaero_binary=vspaero_binary,verbose=0)
    assert len(polar)==4 and len(groups)==16
    assert [c.alpha_deg for c in adb.list_adb_cases(out/'smoke.adb')]==[2.,4.]
    for i in (1,2):
        assert (out/f'smoke.case.{i}.quad.1.dat').is_file()
    assert (out/'smoke.svy').read_text().count('Case:')==2
    for i in range(1,5):
        individual = out/'case_outputs'/f'case_{i:06d}'
        assert (individual/'smoke.fem2d').stat().st_size > 0
        assert (individual/'smoke.tec.dat').stat().st_size > 0
        if i>2:
            assert (individual/'smoke.case.1.quad.1.dat').is_file()
            assert (individual/'smoke.svy').is_file()
    assert [x['ADBCaseID'] for x in groups.attrs['CaseOutputs']]==[1,2,None,None]
    assert all((out/path).is_file() for x in groups.attrs['CaseOutputs'] for path in x['Files'])
    # Same-condition ungrouped run without postprocessing: compare loads and Cp.
    setup.write_text(original)
    with (inputs/'standard.log').open('wb') as f:
        subprocess.run([str(vspaero_binary),'-omp','1','smoke'],cwd=inputs,stdout=f,stderr=subprocess.STDOUT,timeout=240,check=True)
    standard = cf._read_table(inputs/'smoke.polar',cf.POLAR_COLUMNS)[1]
    np.testing.assert_allclose(polar.iloc[0][list(cf.COEFFICIENTS)],standard.iloc[0][list(cf.COEFFICIENTS)],atol=1e-6,rtol=1e-5)
    np.testing.assert_array_equal(adb.read_adb_case(out/'smoke.adb').cp,adb.read_adb_case(inputs/'smoke.adb').cp)


@pytest.mark.native_solver
@pytest.mark.slow
def test_component_sweep_ground_height(vspaero_binary, native_workspace):
    inputs = native_workspace/'inputs'; shutil.copytree(FIXTURE, inputs)
    base = inputs/'smoke'; setup = base.with_suffix('.vspaero')
    original = setup.read_text()
    setup.write_text(cf._set_conditions(original, dict(AoA=[2.,4.])) + '\nNumberOfQuadTrees = 1\n1 2 0.25\n')
    out = native_workspace/'ground'
    polar, groups = cf.run_component_sweep(base,out,vspaero_binary=vspaero_binary,ground_height=2.5,verbose=0)
    assert polar.AoA.tolist()==[2.,4.]
    assert groups.attrs['Reference']['Z_cg']==2.5
    assert groups.attrs['GroundEffect']['OriginalCG'][2]==.164
    assert groups.groupby('AoA').size().tolist()==[4,4]
    infos=adb.list_adb_cases(out/'smoke.adb')
    assert [info.alpha_deg for info in infos]==[0.,0.]
    assert all('AoA:' in info.comment for info in infos)
    assert not np.allclose(adb.read_adb_case(out/'smoke.adb',1).vertices,adb.read_adb_case(out/'smoke.adb',2).vertices)
    for i in (1,2):
        raw=cf._read_table(out/'case_outputs'/f'case_{i:06d}'/'smoke.polar',cf.POLAR_COLUMNS)[1]
        assert raw.AoA.iloc[0]==0
        assert (out/f'smoke.case.{i}.quad.1.dat').is_file()
    setup.write_text(original)
    with (inputs/'standard.log').open('wb') as f:
        subprocess.run([str(vspaero_binary),'-omp','1','-groundheight','2.5','smoke'],cwd=inputs,stdout=f,stderr=subprocess.STDOUT,timeout=240,check=True)
    standard=cf._read_table(inputs/'smoke.polar',cf.POLAR_COLUMNS)[1]
    np.testing.assert_allclose(polar.iloc[0][list(cf.COEFFICIENTS)],standard.iloc[0][list(cf.COEFFICIENTS)],atol=1e-6,rtol=1e-5)
    np.testing.assert_array_equal(adb.read_adb_case(out/'smoke.adb').cp,adb.read_adb_case(inputs/'smoke.adb').cp)


@pytest.mark.native_solver
@pytest.mark.parametrize('model,wake,quad,explicit_ref,multiple', [
    ('vlm',0,False,False,False), ('vlm',3,False,False,False),
    ('vlm',10,False,False,False), ('asymmetric',3,False,False,False),
    ('vlm',3,True,False,False), ('vlm',3,False,True,False),
    ('vlm',3,False,False,True)])
def test_wake_correction_native(vspaero_binary,native_workspace,model,wake,quad,explicit_ref,multiple):
    source=Path(__file__).parent/'fixtures/wake_correction'/model
    inputs=native_workspace/'inputs'; shutil.copytree(source,inputs)
    base=inputs/'synthetic'; setup=base.with_suffix('.vspaero')
    text=setup.read_text().replace('WakeIters = 3',f'WakeIters = {wake}')
    if quad: text=text.replace('NumberOfQuadTrees = 0','NumberOfQuadTrees = 1\n1 2 0.25')
    if explicit_ref: text+='\nVref = 20\nMref = 0.0857102\n'
    if multiple: text=cf._set_conditions(text,dict(AoA=[2.,4.],ReCref=[2.12e6,3e6]))
    setup.write_text(text)
    out=native_workspace/'output'
    polar,groups=cf.run_component_sweep(base,out,vspaero_binary=vspaero_binary,verbose=0,keep_intermediate_files=True)
    info=groups.attrs['WakeForceCorrection']
    assert len(polar)==(4 if multiple else 1)
    assert info['CorrectedCaseIDs']==(list(range(1,len(polar)+1)) if wake else [])
    assert all(c['MaxCorrectedGroup0Difference']<5e-11 for c in info['Cases'])
    if explicit_ref: assert info['EffectiveVref']==20 and info['NormalizationScale']==2000
    if quad: assert (out/'synthetic.case.1.quad.1.dat').is_file()
    for case,(_,p) in enumerate(polar.iterrows(),1):
        rows=groups.loc[(groups[list(cf.CONDITIONS)]==p[list(cf.CONDITIONS)]).all(axis=1)]
        np.testing.assert_allclose(rows[cf.WAKE_COLUMNS].sum(),p[cf.WAKE_COLUMNS],atol=1e-6,rtol=1e-5)


@pytest.mark.native_solver
def test_wake_correction_panel_native(vspaero_binary,native_workspace):
    source=Path(__file__).parent/'fixtures/wake_correction/panel'
    inputs=native_workspace/'inputs'; shutil.copytree(source,inputs)
    p,g=cf.run_component_sweep(inputs/'synthetic',native_workspace/'output',vspaero_binary=vspaero_binary,verbose=0)
    assert g.attrs['WakeForceCorrection']['CorrectedCaseIDs']==[]
    assert g.attrs['WakeForceCorrection']['Cases'][0]['Status'] in (
        'NOT_REQUIRED_SINGLE_ITERATION','NOT_REQUIRED_BELOW_RESOLUTION','NOT_REQUIRED_NATIVE_CONSISTENT')
    assert len(p)==len(g)==1


@pytest.mark.native_vspaero
@pytest.mark.slow
@pytest.mark.parametrize('quad',[False,True])
def test_component_sweep_vsp3_free_wake(native_vspaero_api,vspaero_binary,native_workspace,quad):
    # CpSlice has no public creation API in 3.50.5. Configure a temporary
    # copy using VSPAEROMgr::DecodeXml / CpSlice::DecodeXml (same schema as
    # the successful Windows phase-1 trial), never change the original model.
    import xml.etree.ElementTree as ET
    import uuid
    model=Path(__file__).parents[1]/'examples/models/G103A/G103A.vsp3'
    original=model.read_bytes()
    tree=ET.parse(model); settings=tree.getroot().find('VSPAEROSettings')
    count=settings.find('CpSliceCount')
    flag=settings.find('ParmContainer/VSPAERO/CpSliceFlag')
    if flag is None:
        flags=settings.findall('ParmContainer/*/CpSliceFlag'); assert len(flags)==1; flag=flags[0]
    for item in settings.findall('CpSlice'): settings.remove(item)
    planes=[(1,2.),(2,.25),(3,.5)] if quad else []
    count.text=str(len(planes)); flag.set('Value',str(int(quad)))
    existing={e.get('ID') for e in tree.iter()} | set(tree.getroot().itertext())
    for i,(direction,position) in enumerate(planes,1):
        node=ET.Element('CpSlice'); pc=ET.SubElement(node,'ParmContainer')
        def unique(n):
            while True:
                val=''.join(chr(65+int(c,16)) for c in uuid.uuid4().hex[:n])
                if val not in existing: existing.add(val); return val
        ET.SubElement(pc,'ID').text=unique(10)
        ET.SubElement(pc,'Name').text=f'{"XYZ"[direction-1]} = {position:g}'
        parms=ET.SubElement(pc,'CpSlice')
        for key,val in [('CutPosition',position),('CutType',direction-1),('DrawCutFlag',1)]:
            ET.SubElement(parms,key,Value=f'{val:.18e}',ID=unique(11))
        settings.insert(list(settings).index(count)+i,node)
    target=native_workspace/'G103A.vsp3'; tree.write(target,encoding='UTF-8',xml_declaration=True)
    before=target.read_bytes(); out=native_workspace/'output'
    p,g=cf.vsp_component_sweep(target,[2.,4.],[.0857102],[2.12e6],output_dir=out,
        vsp=native_vspaero_api,vspaero_binary=vspaero_binary,wake_num_iter=3,wake_num_nodes=8,
        fixed_wake_flag=False,verbose=0,keep_intermediate_files=True)
    settings=cf._setup_values((out/'G103A.vspaero').read_text())
    assert int(settings['WakeIters'])==3
    assert int(settings.get('NumberOfQuadTrees','0'))==len(planes)
    assert len(p)==2 and len(g)>=4
    assert all(c['MaxCorrectedGroup0Difference']<=1e-6 for c in g.attrs['WakeForceCorrection']['Cases'])
    if quad: assert all((out/f'G103A.case.{i}.quad.{j}.dat').is_file() for i in (1,2) for j in (1,2,3))
    assert model.read_bytes()==original and target.read_bytes()==before

"""Offline checks of fixed group inputs, polar semantics, and native-format merge."""
from pathlib import Path
import shutil

import numpy as np
import pytest

from openvsppy.vspaero import VSPAEROComponentForces as cf
from openvsppy.visualization import VSPAEROCpViewCapture as adb
from test_vspaero_cp_view_capture import _make_adb

FIXTURE = Path(__file__).parent / 'fixtures/native_solver_smoke'


def test_real_component_key_and_group_definition(tmp_path):
    rows = cf.read_vspaero_component_map(FIXTURE/'smoke.vkey')
    assert len(rows) == 6
    assert rows.groupby('GroupID').ComponentID.unique().apply(list).to_dict() == {1:[1],2:[2],3:[3],4:[4]}
    assert len(rows[rows.GroupID == 4]) == 2
    cf._write_groups(tmp_path/'smoke.groups', rows)
    text = (tmp_path/'smoke.groups').read_text()
    assert text.startswith('4\n#\nGroupName = G001\nNumberOfComponents = 1\n1\n')
    assert text.count('GeometryIsFixed = 1') == 4
    assert text.count('Mass = 1') == 4


def test_bad_component_map_is_rejected(tmp_path):
    shutil.copy2(FIXTURE/'smoke.vspgeom', tmp_path/'smoke.vspgeom')
    key = (FIXTURE/'smoke.vkey').read_text().replace('0,3,1,4\n', '0,3,1,99\n')
    p = tmp_path/'smoke.vkey'; p.write_text(key)
    with pytest.raises(ValueError, match='inverse-map'):
        cf.read_vspaero_component_map(p)


@pytest.mark.parametrize('endian', ['<','>'])
def test_merge_binary_case_payloads(tmp_path,endian):
    src = _make_adb(tmp_path, endian=endian)
    reader = adb._ADBReader(src); header = adb._read_header(reader); start = reader.offset
    infos = adb._case_file(src)
    offsets = [start]
    for info in infos:
        *_, n = adb._read_geometry(reader, header)
        adb._read_solution(reader, header, n, info)
        offsets.append(reader.offset)
    sources = []
    for i in range(2):
        p = tmp_path/f'single{i}.adb'
        # Change irrelevant bytes after the NUL in the second header name.
        h = bytearray(reader.data[:start]); h[80] = i+1
        p.write_bytes(h+reader.data[offsets[i]:offsets[i+1]])
        Path(str(p)+'.cases').write_text(f'{infos[i].mach} {infos[i].alpha_deg} {infos[i].beta_deg} Case: 1 ...\n')
        sources.append(p)
    out = adb.merge_adb_files(sources,tmp_path/'merged.adb')
    assert out.read_bytes()[start:] == src.read_bytes()[start:]
    for i in (1,2):
        np.testing.assert_array_equal(adb.read_adb_case(src,i).cp, adb.read_adb_case(out,i).cp)
        np.testing.assert_array_equal(adb.read_adb_case(src,i).vertices, adb.read_adb_case(out,i).vertices)
    assert len(adb.list_adb_cases(out)) == 2
    with pytest.raises(FileExistsError):
        adb.merge_adb_files(sources,out)


def test_merge_rejects_incompatible_and_truncated(tmp_path):
    a = _make_adb(tmp_path,n_cases=1)
    bdir = tmp_path/'b'; bdir.mkdir()
    b = _make_adb(bdir,n_cases=1,model_type=1)
    out = tmp_path/'merged.adb'
    with pytest.raises(adb.ADBFormatError,match='incompatible'):
        adb.merge_adb_files([a,b],out)
    assert not out.exists() and not Path(str(out)+'.cases').exists()
    b = _make_adb(bdir,n_cases=1)
    b.write_bytes(b.read_bytes()[:-1])
    with pytest.raises(adb.ADBFormatError,match='truncated'):
        adb.merge_adb_files([a,b],out)
    assert not out.exists()


def test_setup_vectors_and_rejected_modes():
    text = (FIXTURE/'smoke.vspaero').read_text()
    refs = cf._validate_setup(text)[1]
    assert refs['X_cg'] == 2.87
    result = cf._set_conditions(text, dict(AoA=[-2,0,5],Mach=[.1],Beta=[-1,1],ReCref=[1e6,2e6]))
    assert cf._setup_values(result)['AoA'] == '-2, 0, 5'
    with pytest.raises(ValueError,match='Symmetry'):
        cf._validate_setup(text.replace('Symmetry = 0','Symmetry = 1'))
    with pytest.raises(ValueError,match='nonduplicate'):
        cf._sequence([1,1],'Alpha')


def test_bad_solver_does_not_publish(tmp_path):
    # sys.executable exits on unknown -omp, exercising real subprocess failure.
    import sys
    out = tmp_path/'result'
    with pytest.raises(RuntimeError,match='diagnostic files retained'):
        cf.run_component_sweep(FIXTURE/'smoke',out,vspaero_binary=sys.executable,verbose=0)
    assert not out.exists()
    assert list(tmp_path.glob('.result-*/case/solver.log'))


def test_group_polar_schema_has_explicit_raw_moments():
    assert len(cf.COEFFICIENTS) == 39
    assert len(cf.GROUP_POLAR_COLUMNS) == 47
    assert 'CMytot_O' in cf.GROUP_POLAR_COLUMNS
    assert 'CMytot' not in cf.GROUP_POLAR_COLUMNS
    assert 'CMiy' in cf.GROUP_POLAR_COLUMNS


def test_control_input_requires_native_taglist(tmp_path):
    import sys
    inputs = tmp_path/'input'; shutil.copytree(FIXTURE, inputs)
    path = inputs/'smoke.vspaero'
    path.write_text(path.read_text().replace('NumberOfControlGroups = 0', 'NumberOfControlGroups = 1'))
    with pytest.raises(RuntimeError, match='Control groups require native'):
        cf.run_component_sweep(inputs/'smoke',tmp_path/'result',vspaero_binary=sys.executable,verbose=0)
    assert not (tmp_path/'result').exists()


def test_additional_output_settings():
    text = (FIXTURE/'smoke.vspaero').read_text()
    text = text.replace('NumberofSurveyPoints = 0', 'NumberofSurveyPoints = 2\n1 2 0 2\n2 3 1 2')
    text += '\nQuadTreeBufferLevels = 0\nNumberOfQuadTrees = 3\n1 1 2\n2 2 0.25\n3 3 0.5\n'
    text = text.replace('Write2DFEMFile = 0', 'Write2DFEMFile = 1').replace('WriteTecplotFile = 0', 'WriteTecplotFile = 1')
    settings, _ = cf._validate_setup(text)
    result = cf._additional_settings(text, settings)
    assert result == {'NumberOfQuadTrees': [(1.,2.),(2.,.25),(3.,.5)],
                      'NumberofSurveyPoints': [(2.,0.,2.),(3.,1.,2.)],
                      'Write2DFEMFile': True, 'WriteTecplotFile': True}
    assert 'NumberOfQuadTrees = 3' in cf._set_conditions(text, {'AoA':[4.]})


@pytest.mark.parametrize('old,new', [
    ('NumberOfQuadTrees = 1','NumberOfQuadTrees = -1'),
    ('NumberOfQuadTrees = 1','NumberOfQuadTrees = 2'),
    ('NumberOfQuadTrees = 1','NumberOfQuadTrees = 0'),
    ('1 2 0.25','1 4 0.25'),
    ('1 2 0.25','1 2.0 0.25'),
    ('1 2 0.25','1 2 nan'),
    ('1 2 0.25','2 2 0.25'),
    ('WriteTecplotFile = 0','WriteTecplotFile = 2'),
    ('Write2DFEMFile = 0','Write2DFEMFile = 0\nWrite2DFEMFile = 1'),
    ('NumberofSurveyPoints = 0','NumberofSurveyPoints = 1\n1 2 inf 3'),
])
def test_invalid_additional_setting(old,new):
    text = (FIXTURE/'smoke.vspaero').read_text() + '\nNumberOfQuadTrees = 1\n1 2 0.25\n'
    with pytest.raises(ValueError):
        cf._validate_setup(text.replace(old,new))


def test_additional_outputs_missing_is_error(tmp_path):
    base = tmp_path/'smoke'
    settings = {'NumberOfQuadTrees': [(2.,0.25)], 'NumberofSurveyPoints': [],
                'Write2DFEMFile': False, 'WriteTecplotFile': False}
    with pytest.raises(FileNotFoundError):
        cf._collect_additional_outputs(base,tmp_path/'out'/'smoke',settings,1,1)


def test_survey_retains_native_records_and_case_mapping(tmp_path):
    base = tmp_path/'smoke'
    final = tmp_path/'out'/'smoke'
    final.parent.mkdir()
    settings = {'NumberOfQuadTrees': [], 'NumberofSurveyPoints': [(2.,12345.,-12345.)],
                'Write2DFEMFile': False, 'WriteTecplotFile': False}
    # Y/Z fields are deliberately adjacent, as in CalculateVelocitySurvey.
    line = f'{2.:10.5f} {12345.:10.5f}{-12345.:10.5f}    {1.:10.5f} {2.:10.5f} {3.:10.5f} '
    src = base.with_suffix('.svy')
    src.write_text(' X Y Z U V W \nCase: 1 \n'+line+'\n\n')
    for i,adb_id in [(1,1),(2,2),(3,None)]:
        assert cf._collect_additional_outputs(base,final,settings,i,adb_id)
    assert final.with_suffix('.svy').read_text().count(line)==2
    assert 'Case: 2' in final.with_suffix('.svy').read_text()
    assert (final.parent/'case_outputs/case_000003/smoke.svy').read_bytes()==src.read_bytes()


WAKE_FIXTURE = Path(__file__).parent/'fixtures/wake_correction'
WINDOWS_SOLVER = 'f8cc76fc7f14f7ce284bf70ca410039dbe8749b7c155d26c3b75b4c05ebfc98d'


@pytest.mark.parametrize('model', ['vlm','asymmetric'])
@pytest.mark.parametrize('wake', [0,3,10,30])
def test_recorded_windows_wake(model,wake):
    folder = WAKE_FIXTURE/'recorded'/model/f'wake_{wake}'
    base = folder/'synthetic'
    before = {p.name:p.read_bytes() for p in folder.iterdir()}
    settings, refs = cf._validate_setup(base.with_suffix('.vspaero').read_text())
    context = cf._wake_solver_context((folder/'solver_identity.txt').read_text(), WINDOWS_SOLVER,
                                      cf._wake_reference_scale(settings))
    polar = cf._read_table(base.with_suffix('.polar'),cf.POLAR_COLUMNS)[1].iloc[0]
    hist = cf._read_table(base.with_suffix('.history'),('Iter','Mach','AoA','Beta'),required=cf.COEFFICIENTS)[1]
    comps = cf.read_vspaero_component_map(WAKE_FIXTURE/model/'synthetic.vkey')
    rows, iteration, info = cf._group_rows(base,polar,comps,refs,1e-6,1e-5,history=hist,wake_context=context)
    assert info['Status']==('APPLIED' if wake else 'NOT_REQUIRED_SINGLE_ITERATION')
    assert iteration==hist.Iter.iloc[-1]
    assert info['MaxCorrectedGroup0Difference'] < 2e-12
    for row in rows:
        raw = cf._read_table(folder/f'synthetic.group.{row["GroupID"]}',cf.GROUP_COLUMNS)[1].rename(columns=cf.GROUP_TO_POLAR).iloc[-1]
        for c in set(cf.COEFFICIENTS)-set(cf.WAKE_COLUMNS):
            assert row[c+'_O' if c.startswith('CM') else c]==raw[c]
    assert before=={p.name:p.read_bytes() for p in folder.iterdir()}


@pytest.mark.parametrize('settings,expected', [({'Sref':'10'},50000),
    ({'Sref':'10','Vinf':'20'},2000),({'Sref':'10','Vinf':'20','Vref':'10','Mref':'0.1'},500)])
def test_wake_reference_scale(settings,expected):
    assert cf._wake_reference_scale(settings)['NormalizationScale']==expected


@pytest.mark.parametrize('extra', [{'Vref':'1'}, {'Vref':'0','Mref':'0.1'}, {'Vinf':'nan'},
    {'Vinf':'-1'}, {'Vinf':'1e200'}, {'Vref':'10','Mref':'inf'}])
def test_invalid_wake_reference(extra):
    with pytest.raises(ValueError):
        cf._wake_reference_scale({'Sref':'10',**extra})


def _wake_tables(k,n=3,*,carryover=True,cancel=False):
    import pandas as pd
    # Known independent signed component loads; raw values follow native recurrence.
    true = np.array([[.03,-.04,.2],[.08,.03,.5],[.02,-.02,.6]]*4)[:n]
    actual = [true, -true if cancel else true*.25]
    actual.insert(0,actual[0]+actual[1])
    tables=[]
    for v in actual:
        raw=v.copy()
        if carryover:
            for i in range(1,n): raw[i]+=raw[i-1]/k
        df=pd.DataFrame(0.,index=range(n),columns=cf.COEFFICIENTS)
        df[cf.WAKE_FORCE_COLUMNS]=np.round(raw,12)
        tables.append(df)
    hist=pd.DataFrame(np.round(actual[0],12),columns=cf.WAKE_FORCE_COLUMNS)
    hist['Iter']=range(1,n+1)
    polar={'AoA':4.,'Beta':3.}
    ctx={'NormalizationScale':k,'SolverVersion':'7.2.2','SolverSHA256':WINDOWS_SOLVER}
    return tables,hist,polar,ctx,actual


@pytest.mark.parametrize('k',[.1,1,10,50,200,1700,10000,50000])
@pytest.mark.parametrize('n',[2,10])
def test_wake_recurrence(k,n):
    tables,h,p,ctx,actual=_wake_tables(k,n)
    if k==.1 and n==10:
        # Large accumulated terms cannot meet the conservative reconstruction bound.
        with pytest.raises(RuntimeError,match='INSUFFICIENT_NUMERICAL_PRECISION'):
            cf._correct_wake_group_rows(tables,h,p,ctx,1e-6,1e-5)
        return
    rows,info=cf._correct_wake_group_rows(tables,h,p,ctx,1e-6,1e-5)
    assert info['Status']=='APPLIED'
    for row,truth in zip(rows,actual):
        np.testing.assert_allclose(row[cf.WAKE_FORCE_COLUMNS],truth[-1],atol=1e-6,rtol=1e-5)
        a,b=np.radians([p['AoA'],p['Beta']]); x,y,z=truth[-1]
        np.testing.assert_allclose(row[['CLiw','CDiw','CSiw']],[-x*np.sin(a)+z*np.cos(a),
          (x*np.cos(a)+z*np.sin(a))*np.cos(b)-y*np.sin(b),
          (x*np.cos(a)+z*np.sin(a))*np.sin(b)+y*np.cos(b)],atol=1e-6,rtol=1e-5)


def test_wake_cancellation_and_unknown_solver():
    t,h,p,ctx,truth=_wake_tables(50000,cancel=True)
    rows,info=cf._correct_wake_group_rows(t,h,p,ctx,1e-6,1e-5)
    assert info['H0'] and info['H1'] and info['Status']=='APPLIED'
    np.testing.assert_allclose(rows[1][cf.WAKE_FORCE_COLUMNS],truth[1][-1],atol=2e-12,rtol=0)
    with pytest.raises(RuntimeError,match='UNRECOGNIZED_SOLVER'):
        cf._correct_wake_group_rows(t,h,p,{**ctx,'SolverSHA256':'unknown'},1e-6,1e-5)


def test_wake_patched_no_double_correction():
    t,h,p,ctx,_=_wake_tables(50000,carryover=False)
    rows,info=cf._correct_wake_group_rows(t,h,p,{**ctx,'SolverSHA256':'unknown'},1e-6,1e-5)
    assert info['Status']=='NOT_REQUIRED_NATIVE_CONSISTENT'
    np.testing.assert_array_equal(rows[1],t[1].iloc[-1])


def test_wake_subthreshold_and_unexplained():
    t,h,p,ctx,_=_wake_tables(1e8)
    assert cf._correct_wake_group_rows(t,h,p,ctx,1e-6,1e-5)[1]['Status']=='APPLIED'
    t[0].loc[2,'CFiwz']+=.002
    with pytest.raises(RuntimeError,match='UNEXPLAINED_MISMATCH'):
        cf._correct_wake_group_rows(t,h,p,ctx,1e-6,1e-5)


def test_wake_precision_loss_rejected():
    t,h,p,ctx,_=_wake_tables(.001,10)
    with pytest.raises(RuntimeError,match='INSUFFICIENT_NUMERICAL_PRECISION'):
        cf._correct_wake_group_rows(t,h,p,ctx,1e-6,1e-5)


@pytest.mark.parametrize('error', ['iteration','identity','viscous','moment'])
def test_wake_does_not_hide_corrupt_native_data(tmp_path,error):
    src=WAKE_FIXTURE/'recorded/vlm/wake_3'; shutil.copytree(src,tmp_path/'data')
    base=tmp_path/'data/synthetic'; path=Path(str(base)+'.group.0')
    lines=path.read_text().splitlines(); fields=lines[-1].split()
    col={'iteration':'Time','identity':'Cwx','viscous':'Cxo','moment':'Cmxo'}[error]
    fields[cf.GROUP_COLUMNS.index(col)]=str(float(fields[cf.GROUP_COLUMNS.index(col)])+.01)
    lines[-1]=' '.join(fields); path.write_text('\n'.join(lines)+'\n')
    settings,refs=cf._validate_setup(base.with_suffix('.vspaero').read_text())
    ctx=cf._wake_solver_context((base.parent/'solver_identity.txt').read_text(),WINDOWS_SOLVER,cf._wake_reference_scale(settings))
    p=cf._read_table(base.with_suffix('.polar'),cf.POLAR_COLUMNS)[1].iloc[0]
    h=cf._read_table(base.with_suffix('.history'),('Iter','Mach','AoA','Beta'),required=cf.COEFFICIENTS)[1]
    comps=cf.read_vspaero_component_map(WAKE_FIXTURE/'vlm/synthetic.vkey')
    with pytest.raises(RuntimeError): cf._group_rows(base,p,comps,refs,1e-6,1e-5,history=h,wake_context=ctx)


def test_group_polar_wake_metadata_compatibility(tmp_path):
    import json
    p=tmp_path/'synthetic.group.polar'
    metadata={'FormatVersion':1,'Groups':[{'GroupID':1}]}
    row=[0.,.1,2.,2.12,1]+[0.]*42
    def write():
        p.write_text('# Metadata = '+json.dumps(metadata)+'\n'+' '.join(cf.GROUP_POLAR_COLUMNS)+'\n'+' '.join(map(str,row))+'\n')
    write(); old=cf.read_group_polar(p)
    assert 'WakeForceCorrection' not in old.attrs
    metadata['WakeForceCorrection']={'Method':'native_previous_iteration_carryover','MethodVersion':1,
        'NormalizationScale':50000.,'CorrectedCaseIDs':[], 'Cases':[{'CaseID':1,'Status':'NOT_REQUIRED_SINGLE_ITERATION'}]}
    write(); new=cf.read_group_polar(p)
    np.testing.assert_array_equal(old,new)
    assert new.attrs['WakeForceCorrection']['CorrectedCaseIDs']==[]
    metadata['WakeForceCorrection']['CorrectedCaseIDs']=[1]
    write()
    with pytest.raises(ValueError,match='wake correction status'): cf.read_group_polar(p)


def test_wake_reference_log_mismatch():
    text='Sref = 10.000000\nVinf = 100.000000\nVref = 99.000000\nVSPAERO v.7.2.2 ---\n'
    with pytest.raises(ValueError,match='EFFECTIVE_SETTING_MISMATCH'):
        cf._wake_solver_context(text,WINDOWS_SOLVER,cf._wake_reference_scale({'Sref':'10'}))


def test_wake_unknown_solver_with_visible_carryover():
    t,h,p,ctx,_=_wake_tables(50000)
    with pytest.raises(RuntimeError,match='UNRECOGNIZED_SOLVER'):
        cf._correct_wake_group_rows(t,h,p,{**ctx,'SolverSHA256':'unknown'},1e-6,1e-5)


def test_duplicate_wake_reference_rejected():
    with pytest.raises(ValueError,match='duplicate'):
        cf._setup_values('Vref = 10\nVref = 20\n')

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

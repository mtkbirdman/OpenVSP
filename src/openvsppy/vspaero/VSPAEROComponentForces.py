"""Steady full-model component polar using the unmodified VSPAERO 3.50.5 CLI.

Use vsp_component_sweep for VSP3 input, or run_component_sweep for already
prepared VSPGEOM v3 inputs. Output is published only after all cases validate.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import warnings

import numpy as np
import pandas as pd

from ..visualization.VSPAEROCpViewCapture import (
    _ADBReader, _case_file, _read_header, _read_geometry, _read_solution,
    merge_adb_files,
)

CONDITIONS = ('Beta', 'Mach', 'AoA', 'Re/1e6')
POLAR_COLUMNS = tuple(('Beta Mach AoA Re/1e6 CLo CLi CLtot CDo CDi CDtot CSo CSi CStot L/D E '
                       'CMox CMoy CMoz CMix CMiy CMiz CMxtot CMytot CMztot CFox CFoy CFoz '
                       'CFix CFiy CFiz CFxtot CFytot CFztot CLwtot CDwtot CSwtot CLiw CDiw CSiw '
                       'CFwxtot CFwytot CFwztot CFiwx CFiwy CFiwz LoDw Ew StallFactor').split())
GROUP_COLUMNS = tuple(('Time Cx Cy Cz Cxo Cyo Czo Cxi Cyi Czi Cmx Cmy Cmz Cmxo Cmyo Cmzo '
                       'Cmxi Cmyi Cmzi CL CD CS CLo CDo CSo CLi CDi CSi Cwx Cwy Cwz Cxiw Cyiw Cziw '
                       'CLw CDw CSw CLiw CDiw CSiw').split())
GROUP_TO_POLAR = dict(zip(GROUP_COLUMNS[1:], ('CFxtot CFytot CFztot CFox CFoy CFoz CFix CFiy CFiz '
    'CMxtot CMytot CMztot CMox CMoy CMoz CMix CMiy CMiz CLtot CDtot CStot CLo CDo CSo CLi CDi CSi '
    'CFwxtot CFwytot CFwztot CFiwx CFiwy CFiwz CLwtot CDwtot CSwtot CLiw CDiw CSiw').split()))
COEFFICIENTS = tuple(x for x in POLAR_COLUMNS if x in GROUP_TO_POLAR.values())
GROUP_POLAR_COLUMNS = (*CONDITIONS, 'GroupID', *(x + '_O' if x.startswith('CM') else x for x in COEFFICIENTS),
                       'CMix', 'CMiy', 'CMiz')

WAKE_FORCE_COLUMNS = ['CFiwx', 'CFiwy', 'CFiwz']
WAKE_COLUMNS = [*WAKE_FORCE_COLUMNS, 'CLiw', 'CDiw', 'CSiw',
                'CFwxtot', 'CFwytot', 'CFwztot', 'CLwtot', 'CDwtot', 'CSwtot']
# Only binaries for which the carryover recurrence has been verified.
WAKE_CARRYOVER_SOLVERS = frozenset({
    'f8cc76fc7f14f7ce284bf70ca410039dbe8749b7c155d26c3b75b4c05ebfc98d',  # official Windows 3.50.5
    '20247471b2d4395e32f7727f1b034a4c7919cbf9b6ae7e6114b9f81e4989ff95',  # stock 3.50.5 Linux test build
})



def read_vspaero_component_map(vkey_path, vspgeom_path=None):
    """Map active VSPGEOM parts to external geomcopy# and deterministic groups."""
    vkey_path = Path(vkey_path)
    mesh = Path(vspgeom_path) if vspgeom_path else vkey_path.with_suffix('.vspgeom')
    lines = vkey_path.read_text(encoding='utf-8-sig').splitlines()
    if len(lines) < 5 or not lines[0].startswith('# VSPGEOM v3 Tag Key File'):
        raise ValueError('Only VSPGEOM v3 key files are supported')
    n = int(lines[2])
    if n <= 0 or lines[4].strip() != '# part#,geom#,surf#,gname,gid,thick,plate,copy#,geomcopy#':
        raise ValueError('Unexpected .vkey header')
    records = []
    for line in lines[5:5+n]:
        row = line.split(',')
        if len(row) != 9 or not row[3] or not row[4]:
            raise ValueError(f'Invalid .vkey row: {line}')
        records.append([int(row[0]), int(row[1]), int(row[2]), row[3], row[4], *map(int, row[5:])])
    columns = ['PartID', 'GeomIndex', 'SurfaceIndex', 'GeomName', 'GeomID', 'Thick', 'Plate', 'CopyID', 'ComponentID']
    df = pd.DataFrame(records, columns=columns)
    if len(df) != n or set(df.PartID) != set(range(1, n+1)):
        raise ValueError('Invalid or duplicate .vkey parts')
    # The solver reads the first mesh level's UV table, not all key rows.
    with mesh.open(encoding='utf-8-sig') as f:
        if f.readline().strip().lower() != '# vspgeom v3':
            raise ValueError('Only VSPGEOM v3 meshes are supported')
        levels = int(f.readline())
        nodes, loops, _ = map(int, f.readline().split())
        if min(levels, nodes, loops) < 1:
            raise ValueError('Empty VSPGEOM mesh')
        if n > loops:
            raise ValueError('VSPGEOM part count exceeds solver surface lookup bounds')
        for _ in range(nodes):
            if len(f.readline().split()) != 3:
                raise ValueError('Truncated VSPGEOM coordinates')
        if int(f.readline()) != loops:
            raise ValueError('VSPGEOM loop count mismatch')
        for _ in range(loops):
            conn = list(map(int, f.readline().split()))
            if not conn or conn[0] != len(conn)-1 or conn[0] < 3 or min(conn[1:]) < 1 or max(conn[1:]) > nodes:
                raise ValueError('Invalid VSPGEOM connectivity')
        active = set()
        for _ in range(loops):
            uv = f.readline().split()
            if len(uv) < 8:
                raise ValueError('Truncated VSPGEOM UV data')
            active.add(int(uv[0]))
    if not active <= set(df.PartID):
        raise ValueError('VSPGEOM contains parts absent from .vkey')
    df = df[df.PartID.isin(active)].copy()
    # 3.50.5 allocates the inverse component map using active surface count.
    if not df.ComponentID.between(1, len(df)).all():
        raise ValueError('External component ID outside solver inverse-map bounds')
    if (df.groupby('ComponentID').GeomID.nunique() != 1).any():
        raise ValueError('A solver component belongs to multiple Geom IDs')
    ordered = df.groupby('GeomID').ComponentID.min().sort_values().index
    df['GroupID'] = df.GeomID.map({gid: i for i, gid in enumerate(ordered, 1)})
    return df.sort_values(['GroupID', 'PartID']).reset_index(drop=True)


def _write_groups(path, components):
    groups = list(components.groupby('GroupID', sort=True))
    blocks = [str(len(groups))]
    for gid, rows in groups:
        ids = sorted(set(rows.ComponentID))
        blocks.extend(['#', f'GroupName = G{gid:03d}', f'NumberOfComponents = {len(ids)}', *map(str, ids),
                       'GeometryIsFixed = 1', 'GeometryIsDynamic = 0', 'GeometryIsARotor = 0',
                       'RotorDiameter = 0', 'OVec = 0 0 0', 'RVec = 0 0 1', 'Velocity = 0 0 0',
                       'Acceleration = 0 0 0', 'Omega = 0', 'Mass = 1', 'Ixx = 1', 'Iyy = 1', 'Izz = 1',
                       'Ixy = 0', 'Ixz = 0', 'Iyz = 0'])
    # Positive dummy mass/inertia avoid a singular matrix in LoadData; fixed
    # groups do not use these values in the steady aerodynamic calculation.
    Path(path).write_text('\n'.join(blocks)+'\n', encoding='ascii')


def _read_table(path, header, *, required=()):
    lines = Path(path).read_text(encoding='utf-8').splitlines()
    hits = [i for i, line in enumerate(lines) if tuple(line.split())[:len(header)] == tuple(header)]
    if len(hits) != 1:
        raise ValueError(f'{path}: expected exactly one table header')
    i = hits[0]
    cols = lines[i].split()
    if header == ('Iter', 'Mach', 'AoA', 'Beta'):
        # These multiword labels are single numeric columns.
        cols = lines[i].replace('L2 Residual', 'L2_Residual').replace('Max Residual', 'Max_Residual').split()
    if len(cols) != len(set(cols)) or not set(required) <= set(cols):
        raise ValueError(f'{path}: unexpected columns')
    rows = []
    for line in lines[i+1:]:
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != len(cols):
            raise ValueError(f'{path}: invalid row width')
        values = list(map(float, fields))
        if not np.isfinite(values).all():
            # Ratios such as L/D and E can be undefined at zero loading.
            if any(not math.isfinite(v) and c not in ('L/D', 'E', 'LoDw', 'Ew') for c, v in zip(cols, values)):
                raise ValueError(f'{path}: non-finite aerodynamic data')
        rows.append(values)
    if not rows:
        raise ValueError(f'{path}: no data rows')
    return '\n'.join(lines[:i+1])+'\n', pd.DataFrame(rows, columns=cols), lines[i+1:]


def _check(actual, expected, label, atol, rtol):
    if not np.allclose(actual, expected, atol=atol, rtol=rtol):
        a, e = np.broadcast_arrays(np.asarray(actual), np.asarray(expected))
        diff = np.abs(a-e)
        allowed = atol + rtol*np.abs(e)
        idx = np.unravel_index(np.argmax(np.where(np.isfinite(diff), diff-allowed, np.inf)), diff.shape)
        name = actual.index[idx[0]] if isinstance(actual, pd.Series) and a.ndim == 1 else idx
        raise RuntimeError(f'{label}: mismatch at {name}: actual={a[idx]}, expected={e[idx]}, '
                           f'absolute error={diff[idx]:.8g}, allowed={allowed[idx]:.8g}')


def _wake_reference_scale(settings):
    """Resolve the native 7.2.2 velocity reference (no density factor)."""
    sref = float(settings['Sref'])
    vinf = float(settings.get('Vinf', '100'))
    vref = float(settings.get('Vref', vinf))
    if 'Vref' in settings and ('Mref' not in settings or not math.isfinite(float(settings['Mref']))):
        raise ValueError('Vref requires finite Mref')
    scale = 0.5*sref*vref*vref
    if not all(math.isfinite(v) and v > 0 for v in (sref, vinf, vref, scale)):
        raise ValueError('Invalid wake reference quantities or normalization scale')
    return dict(Sref=sref, Vinf=vinf, EffectiveVref=vref, NormalizationScale=scale)


def _wake_solver_context(log, identity, reference):
    """Confirm the effective references printed by the same native process."""
    versions = re.findall(r'(?m)^VSPAERO v\.([0-9.]+)\s+---', log)
    if len(versions) != 1:
        raise ValueError('Cannot identify native solver version')
    for name, key in (('Sref', 'Sref'), ('Vinf', 'Vinf'), ('Vref', 'EffectiveVref')):
        values = re.findall(rf'(?m)^\s*{name}\s*=\s*(\S+)\s*$', log)
        if len(values) != 1 or not math.isclose(float(values[0]), reference[key], rel_tol=1e-14, abs_tol=5.00001e-7):
            raise ValueError(f'EFFECTIVE_SETTING_MISMATCH: native {name}')
    return {**reference, 'SolverVersion': versions[0], 'SolverSHA256': identity}


def _correct_wake_group_rows(tables, history, polar, context, atol, rtol):
    """Remove the verified steady wake carryover, never fit to whole-model loads.

    Group 0 and History distinguish H0 (native consistent) from H1 (known
    recurrence). The raw previous row, NOT a previously corrected row, is used.
    A verified binary is required for H1, including cancellation in Group 0.
    """
    k = context['NormalizationScale']
    if not math.isfinite(k) or k <= 0:
        raise ValueError('Invalid wake normalization scale')
    q = 0.5e-12  # native %16.12lf rounding half-width
    eps = np.finfo(float).eps
    whole = tables[0][WAKE_FORCE_COLUMNS].to_numpy(float)
    h = history[WAKE_FORCE_COLUMNS].to_numpy(float)
    previous = np.vstack([np.zeros((1, 3)), whole[:-1]])
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        carry = previous/k
        delta = whole-h
        # 64 epsilon allowance for accumulation/normalization and subtraction.
        h0_tol = 2*q + 64*eps*(np.abs(whole)+np.abs(h))
        h1_tol = h0_tol + q/k + 64*eps*np.abs(carry)
        h1_tol[0] = h0_tol[0]  # initial accumulator is exactly zero, not a printed previous value
        h0 = bool(np.isfinite(delta).all() and np.isfinite(h0_tol).all() and
                  (np.abs(delta) <= h0_tol).all())
        h1 = bool(np.isfinite(carry).all() and np.isfinite(h1_tol).all() and
                  (np.abs(delta-carry) <= h1_tol).all())
        individual = [t[WAKE_FORCE_COLUMNS].to_numpy(float)[:-1]/k for t in tables]
    if any(not np.isfinite(v).all() for v in individual):
        raise RuntimeError('INSUFFICIENT_NUMERICAL_PRECISION: nonfinite wake carryover')
    meaningful = any(np.any(np.abs(v) > q) for v in individual)
    known = context['SolverVersion'] == '7.2.2' and context['SolverSHA256'] in WAKE_CARRYOVER_SOLVERS
    if not (h0 or h1):
        raise RuntimeError('UNEXPLAINED_MISMATCH: Group 0 wake history fits neither native model')
    if len(whole) == 1:
        status = 'NOT_REQUIRED_SINGLE_ITERATION'
    elif h0 and not h1:
        status = 'NOT_REQUIRED_NATIVE_CONSISTENT'
    elif h0 and h1 and not meaningful:
        # A printed zero can hide up to half a decimal unit before scaling.
        if q/k > atol:
            raise RuntimeError('INSUFFICIENT_NUMERICAL_PRECISION: unresolved previous wake value')
        status = 'NOT_REQUIRED_BELOW_RESOLUTION'
    elif h1 and known:
        status = 'APPLIED'
    else:
        raise RuntimeError('UNRECOGNIZED_SOLVER: wake carryover detected or ambiguous; verify solver SHA256')
    rows = [t.iloc[-1].copy() for t in tables]
    info = dict(Status=status, H0=h0, H1=h1, FinalIteration=int(history.Iter.iloc[-1]),
                PreviousIteration=int(history.Iter.iloc[-2]) if len(history)>1 else None,
                MaxRawGroup0Difference=float(np.max(np.abs(delta[-1]))), Groups=[])
    if status == 'APPLIED':
        a,b = np.radians([polar['AoA'], polar['Beta']])
        sa,ca,sb,cb = np.sin(a),np.cos(a),np.sin(b),np.cos(b)
        for gid, (row, table) in enumerate(zip(rows, tables)):
            raw = row[WAKE_FORCE_COLUMNS].to_numpy(float)
            prev = table.iloc[-2][WAKE_FORCE_COLUMNS].to_numpy(float)
            correction = prev/k
            corrected = raw-correction
            # Bound cancellation and the propagation of the printed input
            # uncertainty. Include the final 12-decimal publication rounding.
            bound = q*(1+1/k) + 64*eps*(np.abs(raw)+np.abs(correction))
            row[WAKE_FORCE_COLUMNS] = corrected
            x,y,z = corrected
            row[['CLiw','CDiw','CSiw']] = [-x*sa+z*ca,(x*ca+z*sa)*cb-y*sb,(x*ca+z*sa)*sb+y*cb]
            for axis in 'xyz':
                row[f'CFw{axis}tot'] = row[f'CFiw{axis}']+row[f'CFo{axis}']
            for axis in 'LDS':
                row[f'C{axis}wtot'] = row[f'C{axis}iw']+row[f'C{axis}o']
            values = row[WAKE_COLUMNS].to_numpy(float)
            # Conservative L1 bound covers any wind-axis projection and sums.
            uncertainty = float(np.sum(bound)) + 2*q + 64*eps*float(np.max(np.abs(values)))
            if not np.isfinite(values).all() or not math.isfinite(uncertainty) or np.any(uncertainty > atol+rtol*np.abs(values)):
                raise RuntimeError(f'INSUFFICIENT_NUMERICAL_PRECISION: Group {gid} wake reconstruction')
            info['Groups'].append(dict(GroupID=gid, RawFinal=raw.tolist(), RawPrevious=prev.tolist(),
                                       Removed=correction.tolist(), MaxErrorBound=uncertainty))
    info['MaxCorrectedGroup0Difference'] = float(np.max(np.abs(rows[0][WAKE_FORCE_COLUMNS].to_numpy(float)-h[-1])))
    return rows, info


def _validate_group_identities(table, polar, atol, rtol):
    # Check native rows before any reconstruction so corruption is not hidden.
    a,b = np.radians([polar['AoA'], polar['Beta']])
    sa,ca,sb,cb = np.sin(a),np.cos(a),np.sin(b),np.cos(b)
    for axis in 'xyz':
        for prefix in ('CF', 'CM'):
            _check(table[f'{prefix}{axis}tot'], table[f'{prefix}i{axis}']+table[f'{prefix}o{axis}'],
                   'Group component identity', atol, rtol)
        _check(table[f'CFw{axis}tot'], table[f'CFiw{axis}']+table[f'CFo{axis}'],
               'Group wake force identity', atol, rtol)
    for axis in 'LDS':
        _check(table[f'C{axis}tot'], table[f'C{axis}i']+table[f'C{axis}o'], 'Group wind sum', atol, rtol)
        _check(table[f'C{axis}wtot'], table[f'C{axis}iw']+table[f'C{axis}o'], 'Group wake wind sum', atol, rtol)
    for force_cols, wind_cols in ((('CFix','CFiy','CFiz'),('CLi','CDi','CSi')),
                                  (('CFox','CFoy','CFoz'),('CLo','CDo','CSo')),
                                  (('CFiwx','CFiwy','CFiwz'),('CLiw','CDiw','CSiw'))):
        x,y,z = (table[c].to_numpy(float) for c in force_cols)
        _check(table[list(wind_cols)], np.column_stack([-x*sa+z*ca,(x*ca+z*sa)*cb-y*sb,(x*ca+z*sa)*sb+y*cb]),
               'Group wind-axis transformation', atol, rtol)


def _group_rows(base, polar, components, refs, atol, rtol, *, history, wake_context):
    group_ids = sorted(components.GroupID.unique())
    tables = []
    iterations = history.Iter.to_numpy()
    if not np.array_equal(iterations, np.arange(1,len(history)+1)):
        raise RuntimeError('INCONSISTENT_HISTORY: expected consecutive native wake iterations from 1')
    _check(history[['Mach','AoA','Beta']], np.broadcast_to(polar[['Mach','AoA','Beta']].to_numpy(float),(len(history),3)),
           'History case conditions', 5e-10, 1e-9)
    _check(history.iloc[-1][list(COEFFICIENTS)], polar[list(COEFFICIENTS)], 'History vs polar', atol, rtol)
    for gid in [0, *group_ids]:
        path = Path(f'{base}.group.{gid}')
        title = path.read_text(encoding='utf-8').splitlines()[0]
        expected = base.name if gid == 0 else f'G{gid:03d}'
        if title.strip() != f'Force Coefficients for group {gid} --> {expected}':
            raise ValueError(f'{path}: unexpected group identity {title!r}')
        _, table, _ = _read_table(path, GROUP_COLUMNS)
        if tuple(table.columns) != GROUP_COLUMNS or not np.array_equal(table.Time.to_numpy(),iterations):
            raise RuntimeError(f'INCONSISTENT_HISTORY: {path}: group and history iterations differ')
        table = table.rename(columns=GROUP_TO_POLAR)
        _validate_group_identities(table, polar, atol, rtol)
        tables.append(table)
    rows, correction_info = _correct_wake_group_rows(tables, history, polar, wake_context, atol, rtol)
    _validate_group_identities(pd.DataFrame(rows), polar, atol, rtol)
    whole = rows[0]
    _check(whole[list(COEFFICIENTS)], polar[list(COEFFICIENTS)], 'Group 0 vs polar', atol, rtol)
    summed = pd.DataFrame(rows[1:]).sum()
    forces = [c for c in COEFFICIENTS if not c.startswith('CM')]
    _check(summed[forces], whole[forces], 'Group force sum', atol, rtol)
    cg = np.array([refs['X_cg'], refs['Y_cg'], refs['Z_cg']])
    scale = np.array([refs['Bref'], refs['Cref'], refs['Bref']])
    result = []
    for gid, row in zip(group_ids, rows[1:]):
        data = {c: polar[c] for c in CONDITIONS}
        data['GroupID'] = int(gid)
        for c in COEFFICIENTS:
            data[c+'_O' if c.startswith('CM') else c] = row[c]
        mi = row[['CMix', 'CMiy', 'CMiz']].to_numpy(float)
        fi = row[['CFix', 'CFiy', 'CFiz']].to_numpy(float)
        data.update(zip(('CMix', 'CMiy', 'CMiz'), mi - np.cross(cg, fi)/scale))
        result.append(data)
    _check(pd.DataFrame(result)[['CMix','CMiy','CMiz']].sum(), whole[['CMix','CMiy','CMiz']],
           'CG-referenced inviscid moment sum', atol, rtol)
    if not cg.any():
        moments = [c for c in COEFFICIENTS if c.startswith('CM')]
        _check(summed[moments], whole[moments], 'Origin-referenced moment sum', atol, rtol)
    return result, iterations[-1], correction_info


def _setup_values(text):
    values = {}
    for line in text.splitlines():
        m = re.match(r'^\s*([A-Za-z_][A-Za-z_0-9]*)\s*=\s*(.*?)\s*$', line)
        if m:
            if m[1] in values and m[1] in {'Symmetry', 'VSP_StabilityType', 'NumberOfInlets', 'NumberOfNozzles',
                    'NumberOfRotors', 'NumberOfTimeSteps', 'NumberOfQuadTrees', 'NumberofSurveyPoints',
                    'Write2DFEMFile', 'WriteTecplotFile', 'QuadTreeBufferLevels', 'Sref', 'Bref', 'Cref',
                    'X_cg', 'Y_cg', 'Z_cg', 'AoA', 'Beta', 'Mach', 'ReCref', 'NumberOfControlGroups',
                    'Vinf', 'Vref', 'Mref', 'WakeIters'}:
                raise ValueError(f'{m[1]}: duplicate setting')
            values.setdefault(m[1], m[2])
    return values


def _sequence(values, name, positive=False):
    arr = np.atleast_1d(np.asarray(values, dtype=float))
    if arr.ndim != 1 or not len(arr) or not np.isfinite(arr).all() or len(set(arr)) != len(arr):
        raise ValueError(f'{name}: expected finite, nonduplicate sweep values')
    if positive and (arr <= 0).any():
        raise ValueError(f'{name}: expected positive values')
    return arr.tolist()


def _set_conditions(text, conditions):
    for key, vals in conditions.items():
        replacement = f'{key} = '+', '.join(format(v, '.17g') for v in vals)
        text, n = re.subn(rf'(?m)^[ \t]*{key}[ \t]*=.*$', replacement, text)
        if n != 1:
            raise ValueError(f'Expected one {key} setting in .vspaero')
    return text


def _validate_setup(text):
    settings = _setup_values(text)
    for key in ('Symmetry', 'VSP_StabilityType', 'NumberOfInlets', 'NumberOfNozzles',
                'NumberOfRotors', 'NumberOfTimeSteps'):
        if float(settings.get(key, '0')) != 0:
            raise ValueError(f'Unsupported component sweep setting: {key}={settings[key]}')
    _additional_settings(text, settings)
    if int(settings.get('NumberOfControlGroups', '0')) < 0:
        raise ValueError('Invalid NumberOfControlGroups')
    refs = {k: float(settings[k]) for k in ('Sref','Bref','Cref','X_cg','Y_cg','Z_cg')}
    if not all(map(math.isfinite, refs.values())) or min(refs[k] for k in ('Sref','Bref','Cref')) <= 0:
        raise ValueError('Invalid reference quantities')
    _wake_reference_scale(settings)
    return settings, refs


def _additional_settings(text, settings):
    """Read the two native counted blocks and two output flags, without rewriting input."""
    result = {}
    lines = text.splitlines()
    for key, width in (('NumberOfQuadTrees', 3), ('NumberofSurveyPoints', 4)):
        count = int(settings.get(key, '0'))
        if count < 0:
            raise ValueError(f'{key}: negative count')
        hits = [i for i, line in enumerate(lines) if re.match(rf'^\s*{key}\s*=', line)]
        if len(hits) > 1:
            raise ValueError(f'{key}: duplicate setting')
        records = []
        if hits:
            for i, line in enumerate((line for line in lines[hits[0]+1:] if line.strip()), 1):
                if i > count:
                    if line.strip() and re.fullmatch(r'[-+0-9.eE \t]+', line.strip()):
                        raise ValueError(f'{key}: surplus definition row')
                    break
                fields = line.split()
                if len(fields) != width or int(fields[0]) != i:
                    raise ValueError(f'{key}: invalid definition row {i}')
                values = tuple(map(float, fields[1:]))
                if not all(map(math.isfinite, values)) or (width == 3 and int(fields[1]) not in (1, 2, 3)):
                    raise ValueError(f'{key}: invalid direction or coordinates at row {i}')
                records.append(values)
        if len(records) != count:
            raise ValueError(f'{key}: missing definition rows')
        result[key] = records
    for key in ('Write2DFEMFile', 'WriteTecplotFile'):
        value = int(settings.get(key, '0'))
        if value not in (0, 1):
            raise ValueError(f'{key}: expected 0 or 1')
        result[key] = bool(value)
    if 'QuadTreeBufferLevels' in settings and int(settings['QuadTreeBufferLevels']) < 0:
        raise ValueError('QuadTreeBufferLevels: negative value')
    return result


def _collect_additional_outputs(casebase, finalbase, additional, case_id, adb_case_id):
    """Validate native records, then retain every requested output before scratch cleanup."""
    files = []
    root = finalbase.parent
    individual = root/'case_outputs'/f'case_{case_id:06d}'/finalbase.name
    destination = finalbase if adb_case_id is not None else individual

    def save(source, target):
        source, target = Path(source), Path(target)
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            if source.read_bytes() != target.read_bytes():
                raise ValueError(f'Inconsistent native output: {target.name}')
        else:
            shutil.copy2(source, target)
        files.append(target.relative_to(root).as_posix())

    planes = additional['NumberOfQuadTrees']
    if planes:
        src = Path(f'{casebase}.quad.cases')
        rows = src.read_text().splitlines()
        if len(rows) != len(planes)+1 or int(rows[0]) != len(planes):
            raise ValueError('Invalid .quad.cases plane count')
        for i, (line, (direction, position)) in enumerate(zip(rows[1:], planes), 1):
            index, direct, pos = map(float, line.split())
            _check([index, direct, pos], [i, direction, position], 'QuadTree definition', 5.1e-7, 0)
            data = Path(f'{casebase}.case.1.quad.{i}.dat')
            with data.open() as f:
                head = list(map(float, f.readline().split()))
                if len(head) != 4 or not np.isfinite(head).all():
                    raise ValueError(f'{data}: invalid QuadTree header')
                _check(head[:2], [direction, position], 'QuadTree data plane', 5.1e-7, 0)
                nodes, cells = map(int, f.readline().split())
                if min(nodes, cells) < 0:
                    raise ValueError(f'{data}: invalid counts')
                for j in range(1, nodes+1):
                    vals = list(map(float, f.readline().split()))
                    if len(vals) != 8 or vals[0] != j or not np.isfinite(vals).all():
                        raise ValueError(f'{data}: invalid node {j}')
                for j in range(1, cells+1):
                    vals = list(map(int, f.readline().split()))
                    if len(vals) != 5 or vals[0] != j or not all(1 <= v <= nodes for v in vals[1:]):
                        raise ValueError(f'{data}: invalid cell {j}')
                if f.read().strip():
                    raise ValueError(f'{data}: unexpected trailing records')
            save(data, f'{destination}.case.{adb_case_id or 1}.quad.{i}.dat')
        save(src, f'{destination}.quad.cases')

    points = additional['NumberofSurveyPoints']
    if points:
        src = Path(f'{casebase}.svy')
        lines = src.read_text().splitlines()
        if not lines or lines[0].split() != ['X','Y','Z','U','V','W']:
            raise ValueError('Invalid survey header')
        records = [line for line in lines[1:] if line.strip()]
        if len(records) != len(points)+1 or records[0].split() != ['Case:', '1']:
            raise ValueError('Invalid survey case or point count')
        for line, point in zip(records[1:], points):
            # Native uses %10.5f%10.5f for Y/Z with no separator.
            fields = re.findall(r'[+-]?\d+\.\d{5}', line)
            if len(fields) != 6 or re.sub(r'[+-]?\d+\.\d{5}', '', line).strip():
                raise ValueError('Invalid survey numeric record')
            vals = list(map(float, fields))
            if not np.isfinite(vals).all():
                raise ValueError('Non-finite survey output')
            _check(vals[:3], point, 'Survey point', 5.1e-6, 0)
        target = Path(f'{destination}.svy')
        if adb_case_id is None:
            save(src, target)
        else:
            with target.open('a', encoding='utf-8') as f:
                if adb_case_id == 1:
                    f.write(lines[0]+'\n')
                f.write(f'Case: {adb_case_id} \n'+'\n'.join(records[1:])+'\n\n\n')
            files.append(target.relative_to(root).as_posix())

    if additional['Write2DFEMFile']:
        src = Path(f'{casebase}.fem2d')
        lines = [line.strip() for line in src.read_text().splitlines() if line.strip()]
        if not lines[0].startswith('NumberOfNodes:') or not lines[1].startswith('NumberOfTris:'):
            raise ValueError('Invalid FEM2D header')
        nodes, tris = (int(line.split(':')[1]) for line in lines[:2])
        tri_start = 6+nodes
        sol = lines.index('Solution Data')
        if min(nodes, tris) <= 0 or lines[2:4] != ['Nodal data:', 'X, Y, Z'] or lines[4+nodes] != 'Tri data:' or sol < tri_start+tris or len(lines) != sol+2+tris:
            raise ValueError('Invalid FEM2D record counts')
        for i, line in enumerate(lines[4:4+nodes], 1):
            vals = list(map(float, line.split()))
            if len(vals) != 3 or not np.isfinite(vals).all():
                raise ValueError(f'Invalid FEM2D node {i}')
        for line in lines[tri_start:tri_start+tris]:
            vals = list(map(float, line.split()))
            if len(vals) != 9 or not np.isfinite(vals).all() or not all(v.is_integer() and 1 <= v <= nodes for v in vals[:3]):
                raise ValueError('Invalid FEM2D triangle')
        for i, line in enumerate(lines[sol+2:], 1):
            vals = list(map(float, line.split()))
            if len(vals) != 2 or vals[0] != i or not np.isfinite(vals).all():
                raise ValueError('Invalid FEM2D solution')
        save(src, f'{individual}.fem2d')

    if additional['WriteTecplotFile']:
        src = Path(f'{casebase}.tec.dat')
        with src.open() as f:
            if f.readline().strip() != 'VARIABLES=x,y,z,Cp':
                raise ValueError('Invalid Tecplot variables')
            match = re.match(r'ZONE N=(\d+), E=(\d+),', f.readline().strip())
            if not match:
                raise ValueError('Invalid Tecplot zone')
            nodes, tris = map(int, match.groups())
            if min(nodes, tris) <= 0 or f.readline().strip() != 'ZONETYPE=FETRIANGLE, DATAPACKING=BLOCK' or not f.readline().strip().startswith('SOLUTIONTIME'):
                raise ValueError('Invalid Tecplot format')
            for _ in range(3*nodes+tris):
                if not math.isfinite(float(f.readline())):
                    raise ValueError('Non-finite Tecplot value')
            for _ in range(tris):
                vals = list(map(int, f.readline().split()))
                if len(vals) != 3 or not all(1 <= v <= nodes for v in vals):
                    raise ValueError('Invalid Tecplot connectivity')
            if f.read().strip():
                raise ValueError('Unexpected Tecplot trailing records')
        save(src, f'{individual}.tec.dat')
    return files


def read_group_polar(path):
    """Read coefficient table; group definitions and references are in df.attrs."""
    path = Path(path)
    metadata = {}
    for line in path.read_text(encoding='utf-8').splitlines():
        if not line.startswith('#'):
            break
        if line.startswith('# Metadata = '):
            metadata = json.loads(line[len('# Metadata = '):])
    if metadata.get('FormatVersion') != 1:
        raise ValueError(f'{path}: unsupported group polar format')
    df = pd.read_csv(path, sep=r'\s+', comment='#')
    if tuple(df.columns) != GROUP_POLAR_COLUMNS or df.empty or not np.isfinite(df.to_numpy(float)).all():
        raise ValueError(f'{path}: invalid group polar table')
    ids = {g['GroupID'] for g in metadata['Groups']}
    if (df.GroupID <= 0).any() or set(df.GroupID) != ids or df.duplicated([*CONDITIONS,'GroupID']).any():
        raise ValueError(f'{path}: invalid group polar identifiers')
    if not all(set(g.GroupID) == ids for _, g in df.groupby(list(CONDITIONS))):
        raise ValueError(f'{path}: incomplete group polar case')
    correction = metadata.get('WakeForceCorrection')
    if correction is not None:
        # Old format-v1 files have no correction metadata. Never reconstruct
        # or reinterpret coefficients while reading either old or new files.
        if (not isinstance(correction, dict) or correction.get('Method') != 'native_previous_iteration_carryover'
                or correction.get('MethodVersion') != 1):
            raise ValueError(f'{path}: unknown wake correction metadata')
        scale = correction.get('NormalizationScale', 0)
        cases = correction.get('Cases', [])
        n_cases = len(df.groupby(list(CONDITIONS)))
        if (not isinstance(scale, (float,int)) or not math.isfinite(scale) or scale <= 0
                or not isinstance(cases,list) or len(cases) != n_cases
                or not all(isinstance(c,dict) for c in cases)
                or [c.get('CaseID') for c in cases] != list(range(1,n_cases+1))):
            raise ValueError(f'{path}: invalid wake correction case mapping')
        allowed = {'APPLIED','NOT_REQUIRED_SINGLE_ITERATION','NOT_REQUIRED_NATIVE_CONSISTENT','NOT_REQUIRED_BELOW_RESOLUTION'}
        if (any(c.get('Status') not in allowed for c in cases)
                or correction.get('CorrectedCaseIDs') != [c['CaseID'] for c in cases if c['Status']=='APPLIED']):
            raise ValueError(f'{path}: invalid wake correction status')
    df.attrs.update(metadata)
    return df


def run_component_sweep(model_base, output_dir, *, vspaero_binary, ncpu=1, timeout=600,
                        keep_intermediate_files=False, atol=1e-6, rtol=1e-5, verbose=1, ground_height=None):
    """Run from a prepared .vspaero/.vspgeom/.vkey (optional .csf).

    The four sweep vectors are read from .vspaero. Output directory must not
    exist. ground_height is an explicit CG height in model length units;
    when set, the native solver rotates the geometry and uses zero internal AoA.
    Returns (whole polar DataFrame, group polar DataFrame). No native
    Results Manager IDs are created. A failed run preserves its scratch path.
    """
    base = Path(model_base).expanduser().resolve()
    out = Path(output_dir).expanduser().resolve()
    binary = Path(vspaero_binary).expanduser().resolve()
    if not binary.is_file():
        raise FileNotFoundError(binary)
    if out.exists():
        raise FileExistsError(out)
    if int(ncpu) != ncpu or ncpu < 1 or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError('Invalid ncpu or timeout')
    if not all(math.isfinite(x) and x >= 0 for x in (atol, rtol)):
        raise ValueError('Invalid tolerances')
    if Path(f'{base}.groups').exists():
        raise ValueError('Existing .groups input is unsupported; use fixed-wing steady input')
    setup = Path(f'{base}.vspaero').read_text(encoding='utf-8')
    settings, refs = _validate_setup(setup)
    wake_reference = _wake_reference_scale(settings)
    solver_sha = hashlib.sha256(binary.read_bytes()).hexdigest()
    original_refs = refs.copy()
    if ground_height is not None:
        ground_height = float(ground_height)
        if not math.isfinite(ground_height) or ground_height <= 0:
            raise ValueError('ground_height must be positive and finite')
        refs['Z_cg'] = ground_height
    additional = _additional_settings(setup, settings)
    vectors = {k: _sequence([float(v) for v in settings[k].split(',')], k, k in ('Mach','ReCref'))
               for k in ('ReCref','Beta','Mach','AoA')}
    if any(m >= 1 for m in vectors['Mach']):
        raise ValueError('Component sweep supports 0 < Mach < 1; transonic/supersonic group validation is not complete')
    components = read_vspaero_component_map(f'{base}.vkey', f'{base}.vspgeom')
    group_meta = [{'GroupID': int(gid), 'GeomID': str(rows.GeomID.iloc[0]),
                   'GeomName': str(rows.GeomName.iloc[0]), 'ComponentIDs': sorted(map(int, rows.ComponentID.unique()))}
                  for gid, rows in components.groupby('GroupID')]
    out.parent.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix=f'.{out.name}-', dir=out.parent))
    stage = scratch/'results'
    stage.mkdir()
    work = scratch/'case'
    work.mkdir()
    casebase = work/base.name
    finalbase = stage/base.name
    case_id = None
    try:
        # Preserve the standard mesh sidecars as well as the mesh itself.
        # The solver consumes the native tag list, not just the .csf hinge file.
        source_files = [Path(f'{base}{ext}') for ext in ('.vspgeom', '.vkey', '.vspaero')]
        csf = Path(f'{base}.csf')
        if csf.is_file():
            source_files.append(csf)
        controls = Path(f'{base}.ControlSurfaces.taglist')
        if int(settings.get('NumberOfControlGroups', '0')) and not (csf.is_file() and controls.is_file()):
            raise FileNotFoundError('Control groups require native .csf and .ControlSurfaces.taglist/.tag inputs')
        for ext in ('.ALL.taglist', '.ControlSurfaces.taglist'):
            taglist = Path(f'{base}{ext}')
            if not taglist.is_file():
                continue
            source_files.append(taglist)
            tokens = taglist.read_text(encoding='utf-8').split()
            if not tokens or int(tokens[0]) != len(tokens)-1:
                raise ValueError(f'Invalid native tag list: {taglist}')
            for name in tokens[1:]:
                if Path(name).name != name or '/' in name or '\\' in name or name in ('.','..'):
                    raise ValueError(f'Invalid native tag name: {name}')
                source_files.append(base.parent / (name + '.tag'))
        input_names = {file.name for file in source_files if file.suffix != '.vspaero'}
        for file in dict.fromkeys(source_files):
            shutil.copy2(file, stage / file.name)
            if file.suffix != '.vspaero':
                shutil.copy2(file, work / file.name)
        _write_groups(f'{casebase}.groups', components)
        if Path(f'{base}.vsp3').is_file():
            shutil.copy2(f'{base}.vsp3', f'{finalbase}.vsp3')
        all_rows, group_rows, adb_paths, unconverged = [], [], [], []
        header = None
        case_outputs = []
        wake_cases = []
        env = os.environ.copy()
        env['OMP_NUM_THREADS'] = str(int(ncpu))
        cases = list(itertools.product(*vectors.values()))
        cli = [str(binary), '-omp', str(int(ncpu))]
        if ground_height is not None:
            cli.extend(['-groundheight', format(ground_height, '.17g')])
        cli.append(base.name)
        # Polar order is Re/Beta/Mach/AoA; first Re also supplies standard
        # history, LOD and ADB. Native Sweep does not write these for extra Re.
        for case_id, (reynolds,beta,mach,alpha) in enumerate(cases, 1):
            if verbose:
                print(f'Component sweep {case_id}/{len(cases)}: Re={reynolds:g}, beta={beta:g}, Mach={mach:g}, alpha={alpha:g}')
            one = dict(ReCref=[reynolds], Beta=[beta], Mach=[mach], AoA=[alpha])
            Path(f'{casebase}.vspaero').write_text(_set_conditions(setup, one), encoding='utf-8')
            with (work/'solver.log').open('wb') as log:
                subprocess.run(cli, cwd=work,
                               env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                               timeout=timeout, check=True)
            h, table, raw = _read_table(f'{casebase}.polar', POLAR_COLUMNS)
            if tuple(table.columns) != POLAR_COLUMNS or len(table) != 1:
                raise ValueError('Expected one native polar row')
            if header is None:
                header = h
            elif h != header:
                raise ValueError('Inconsistent polar headers')
            row = table.iloc[0]
            solver_alpha = 0. if ground_height is not None else alpha
            _check(row[list(CONDITIONS)], [beta,mach,solver_alpha,reynolds/1e6], 'Polar conditions', 5e-10, 1e-9)
            _, hist, _ = _read_table(f'{casebase}.history', ('Iter','Mach','AoA','Beta'), required=COEFFICIENTS)
            wake_context = _wake_solver_context((work/'solver.log').read_text(encoding='utf-8', errors='replace'),
                                                solver_sha, wake_reference)
            groups, iteration, correction_info = _group_rows(casebase, row, components, refs, atol, rtol,
                                                              history=hist, wake_context=wake_context)
            wake_cases.append(dict(CaseID=case_id, **correction_info))
            _check([hist.iloc[-1]['Iter'], *hist.iloc[-1][['Mach','AoA','Beta']]],
                   [iteration,mach,solver_alpha,beta], 'History case and iteration', 5e-10, 1e-9)
            residual = hist.iloc[-1]['Max_Residual']
            if float(settings.get('WakeIters','1')) > 0 and residual > math.log10(0.001*float(settings.get('NonLinearConvergenceFactor','1'))):
                unconverged.append(case_id)
                warnings.warn(f'Case {case_id}: nonlinear convergence threshold not met (log10 max residual={residual:g})', RuntimeWarning)
            native_row = next(line for line in raw if line.strip())
            if ground_height is not None:
                fields = native_row.split()
                fields[POLAR_COLUMNS.index('AoA')] = format(alpha, '.17g')
                all_rows.append(' '.join(fields))
                for group in groups:
                    group['AoA'] = alpha
            else:
                all_rows.append(native_row)
            group_rows.extend(groups)
            # Validate every source ADB, including those omitted by the Re policy.
            reader = _ADBReader(Path(f'{casebase}.adb'))
            hdr = _read_header(reader)
            infos = _case_file(reader.path)
            if len(infos) != 1:
                raise ValueError('Expected one ADB case per CLI execution')
            info = infos[0]
            _check([info.mach,info.alpha_deg,info.beta_deg], [mach,solver_alpha,beta], 'ADB case conditions', 1e-7, 1e-9)
            if ground_height is not None:
                _check(hdr['refs'], [refs[k] for k in ('Sref','Cref','Bref','X_cg','Y_cg','Z_cg')],
                       'ADB effective references', 1e-7, 1e-6)
            *_, n_control = _read_geometry(reader, hdr)
            _read_solution(reader, hdr, n_control, info)
            if reader.offset != len(reader.data):
                raise ValueError('Unexpected bytes after source ADB case')
            del reader
            if reynolds == vectors['ReCref'][0]:
                # Keep only representative flow records, not every Re copy.
                adb_index = len(adb_paths)+1
                adb = scratch/f'flow_{adb_index:06d}.adb'
                shutil.move(f'{casebase}.adb', adb)
                shutil.move(f'{casebase}.adb.cases', str(adb)+'.cases')
                adb_paths.append(adb)
                for ext in ('.history','.lod'):
                    block = Path(f'{casebase}{ext}').read_text(encoding='utf-8')
                    if not block.strip() or '# Name' not in block:
                        raise ValueError(f'Missing native case block: {ext}')
                    if ext == '.history':
                        block, count = re.subn(r'(?m)^Solver Case: 1\s*$', f'Solver Case: {case_id}\n', block)
                        if count != 1:
                            raise ValueError('Unexpected history case marker')
                    with Path(f'{finalbase}{ext}').open('a', encoding='utf-8') as f:
                        f.write(block.rstrip()+'\n\n')
            files = _collect_additional_outputs(casebase, finalbase, additional, case_id,
                                                adb_index if reynolds == vectors['ReCref'][0] else None)
            if ground_height is not None:
                native_polar = stage/'case_outputs'/f'case_{case_id:06d}'/(base.name+'.polar')
                native_polar.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(f'{casebase}.polar', native_polar)
                files.append(native_polar.relative_to(stage).as_posix())
            if files:
                case_outputs.append(dict(CaseID=case_id, ADBCaseID=adb_index if reynolds == vectors['ReCref'][0] else None,
                                         Mach=mach, AoA=alpha, SolverAoA=solver_alpha, Beta=beta, ReCref=reynolds, Files=files))
            # Remove all per-case outputs before next run; no stale result reuse.
            if keep_intermediate_files:
                debug = scratch/f'case_{case_id:06d}'
                shutil.copytree(work, debug)
                if reynolds == vectors['ReCref'][0]:
                    shutil.copy2(adb, debug/f'{base.name}.adb')
                    shutil.copy2(str(adb)+'.cases', debug/f'{base.name}.adb.cases')
            for file in work.iterdir():
                if file.name not in input_names | {base.name+'.groups'}:
                    if file.is_file():
                        file.unlink()
                    else:
                        raise RuntimeError(f'Unexpected solver output directory: {file}')
        Path(f'{finalbase}.polar').write_text(header+'\n'.join(all_rows)+'\n', encoding='utf-8')
        frame = pd.DataFrame(group_rows, columns=GROUP_POLAR_COLUMNS)
        metadata = dict(FormatVersion=1, VSPAEROVersion='3.50.5', Reference=refs, Groups=group_meta,
                        RawMomentReference=[0,0,0], InviscidMomentReference='XYZcg',
                        ADBReCref=vectors['ReCref'][0], SolverMode='independent CLI cases',
                        ViscousCGMoment='not available in general', UnconvergedCaseIDs=unconverged,
                        SolverSHA256=solver_sha,
                        NCPU=int(ncpu))
        metadata['WakeForceCorrection'] = dict(Method='native_previous_iteration_carryover', MethodVersion=1,
            **wake_context, CorrectedCaseIDs=[c['CaseID'] for c in wake_cases if c['Status']=='APPLIED'], Cases=wake_cases)
        if ground_height is not None:
            metadata['GroundEffect'] = dict(Enabled=True, CGHeight=ground_height,
                OriginalCG=[original_refs[k] for k in ('X_cg','Y_cg','Z_cg')],
                SolverCG=[refs[k] for k in ('X_cg','Y_cg','Z_cg')],
                CoefficientFrame='native solver axes', PolarAoA='requested', NativeADBAndHistoryAoA='solver')
        if case_outputs:
            metadata['AdditionalOutputs'] = {**additional, 'NumberOfQuadTrees': len(additional['NumberOfQuadTrees']),
                                             'NumberofSurveyPoints': len(additional['NumberofSurveyPoints'])}
            metadata['CaseOutputs'] = case_outputs
        gp = Path(f'{finalbase}.group.polar')
        with gp.open('w', encoding='utf-8') as f:
            f.write('# VSPAERO Component Group Polar\n# Metadata = '+json.dumps(metadata, ensure_ascii=False)+'\n')
            f.write(' '.join(GROUP_POLAR_COLUMNS)+'\n')
            for vals in frame.itertuples(index=False, name=None):
                f.write(' '.join(str(int(v)) if i == 4 else f'{v:16.12f}' for i,v in enumerate(vals))+'\n')
        merge_adb_files(adb_paths, Path(f'{finalbase}.adb'))
        whole = _read_table(f'{finalbase}.polar', POLAR_COLUMNS)[1]
        group = read_group_polar(gp)
        if len(whole) != len(cases) or len(group) != len(cases)*len(group_meta):
            raise RuntimeError('Final polar case counts do not match')
        # Native key stores a geometry filename on line 2; keep it valid after
        # publication instead of retaining a deleted preparation directory.
        key_path = Path(f'{finalbase}.vkey')
        key_lines = key_path.read_text(encoding='utf-8').splitlines()
        key_lines[1] = str(out / (base.name + '.vspgeom'))
        key_path.write_text('\n'.join(key_lines)+'\n', encoding='utf-8')
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
    except Exception as exc:
        raise RuntimeError(f'Component sweep failed (CaseID={case_id}); diagnostic files retained at {scratch}: {exc}') from exc
    if keep_intermediate_files:
        print(f'Intermediate files retained at {scratch}')
    else:
        shutil.rmtree(scratch)
    return whole, group


def vsp_component_sweep(vsp3_path, alpha, mach, reynolds=(1e6,), *, beta=(0.,), output_dir,
                        vsp=None, vspaero_binary=None, ncpu=1, wake_num_iter=None, wake_num_nodes=None,
                        fixed_wake_flag=None, thick_geom_set=None, thin_geom_set=None, timeout=600,
                        keep_intermediate_files=False, atol=1e-6, rtol=1e-5, verbose=1):
    """Prepare a copied VSP3 with the native API and run independent CLI cases.

    Replaces the API's currently loaded model. The original VSP3 is untouched.
    Explicit nonuniform sweep lists are supported. The output directory must
    not already exist. Returns two DataFrames, not an OpenVSP result ID.
    """
    if vsp is None:
        import openvsp as vsp
    if not re.search(r'\b3\.50\.5\b', str(vsp.GetVSPVersion())):
        raise ValueError('OpenVSP 3.50.5 required')
    source = Path(vsp3_path).expanduser().resolve()
    out = Path(output_dir).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(source)
    if out.exists():
        raise FileExistsError(out)
    vectors = dict(AoA=_sequence(alpha,'AoA'), Mach=_sequence(mach,'Mach',True),
                   ReCref=_sequence(reynolds,'ReCref',True), Beta=_sequence(beta,'Beta'))
    if any(m >= 1 for m in vectors['Mach']):
        raise ValueError('Component sweep supports 0 < Mach < 1; transonic/supersonic group validation is not complete')
    if vspaero_binary is None:
        vspaero_binary = os.getenv('VSPAERO_BINARY')
    if vspaero_binary is None:
        directory = Path(vsp.GetVSPAEROPath())
        vspaero_binary = next((p for p in (directory/'vspaero.exe',directory/'vspaero') if p.is_file()), None)
    if vspaero_binary is None:
        vspaero_binary = shutil.which('vspaero') or shutil.which('vspaero.exe')
    if vspaero_binary is None:
        raise FileNotFoundError('VSPAERO 3.50.5 executable not found')
    out.parent.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix=f'.{out.name}-prepare-', dir=out.parent))
    model = scratch/source.name
    shutil.copy2(source, model)
    base = model.with_suffix('')
    try:
        vsp.ClearVSPModel()
        vsp.ReadVSPFile(str(model))
        vsp.SetVSP3FileName(str(model))
        vsp.Update()
        vsp.SetComputationFileName(vsp.VSPAERO_VSPGEOM_TYPE, str(base)+'.vspgeom')
        # Reuse the existing sweep setup path; its opt-in preparation mode
        # checks unsupported settings before the mesh or solver is launched.
        from .AnalysisVSPAERO import vsp_sweep
        vsp_sweep(vsp, vectors['AoA'], vectors['Mach'], vectors['ReCref'], verbose,
                  ncpu=ncpu, wake_num_iter=wake_num_iter, wake_num_nodes=wake_num_nodes,
                  fixed_wake_flag=fixed_wake_flag, thick_geom_set=thick_geom_set,
                  thin_geom_set=thin_geom_set, beta=vectors['Beta'][0], _prepare_component_sweep=True)
        setup_path = Path(f'{base}.vspaero')
        setup_path.write_text(_set_conditions(setup_path.read_text(encoding='utf-8'),vectors),encoding='utf-8')
        result = run_component_sweep(base, out, vspaero_binary=vspaero_binary, ncpu=ncpu, timeout=timeout,
                                     keep_intermediate_files=keep_intermediate_files, atol=atol, rtol=rtol, verbose=verbose)
    except Exception as exc:
        raise RuntimeError(f'Component sweep preparation retained at {scratch}: {exc}') from exc
    finally:
        # Avoid leaving the native model's filename pointing at deleted scratch.
        vsp.SetVSP3FileName(str(source))
        vsp.SetComputationFileName(vsp.VSPAERO_VSPGEOM_TYPE, str(source.with_suffix('.vspgeom')))
    if not keep_intermediate_files:
        shutil.rmtree(scratch)
    return result

"""OpenVSP CompGeom surface-area and enclosed-volume analysis."""

from __future__ import annotations

import warnings
from contextlib import nullcontext
from numbers import Integral

import numpy as np
import pandas as pd

from ..core.util import suppress_stdout


def vsp_comp_geom(vsp, geom_set=None, *, geom_ids=None, verbose=1):
    """Run CompGeom on the currently loaded OpenVSP 3.50.5 model.

    Parameters
    ----------
    vsp : module or object
        OpenVSP API with the desired model already loaded.
    geom_set : int or None
        Geometry set index. Defaults to SET_ALL if geom_ids is omitted.
    geom_ids : sequence of str or None
        Explicit Geom IDs, mutually exclusive with geom_set. A temporary
        membership in SET_FIRST_USER is used and restored afterwards.
    verbose : int or bool
        0 suppresses Python stdout and the summary; 1 prints the summary;
        2 also leaves native API output enabled (native stdout may bypass Python).

    Returns
    -------
    components : pandas.DataFrame
        Native TMesh rows: Comp_Name, Theo_Area, Wet_Area, Theo_Vol, Wet_Vol.
        Names need not be unique. Wet_Vol is an approximate allocation, not
        an independently calculated Boolean difference for each Geom.
    summary : dict
        Four Total_* area/volume values and native mesh diagnostics.
        Total_Wet_Vol is the trimmed volume of the combined geometry, i.e.
        the union for ordinary closed positive-volume shapes. Units are
        model length squared/cubed; no unit conversion is performed.

    Notes
    -----
    Full mesh, current tessellation, no TXT/CSV export. Generated MeshGeom
    and this call's Comp_Geom Results are deleted after copying the data.
    Original set membership, visibility and export flags are restored, also
    on Python exceptions. OpenVSP's active GUI selection is not restored
    (no public getter/setter for the active Geom vector in 3.50.5).
    Do not call concurrently on the same OpenVSP model. Native crashes
    cannot be recovered by Python. Open-mesh diagnostics require review;
    zero counts do not certify a closed mesh (3.50.5 can retain open meshes).
    """
    original_ids = list(vsp.FindGeoms())
    if geom_set is not None and geom_ids is not None:
        raise ValueError('Specify either geom_set or geom_ids, not both.')

    # Use an existing user set temporarily; never change its name or count.
    original_membership = {}
    if geom_ids is not None:
        if isinstance(geom_ids, str):
            raise ValueError('geom_ids must be a sequence of Geom IDs, not a string.')
        target_ids = set(geom_ids)
        if not target_ids or not target_ids.issubset(original_ids):
            raise ValueError('geom_ids must contain existing Geom IDs and cannot be empty.')
        geom_set = vsp.SET_FIRST_USER
        if geom_set >= vsp.GetNumSets():
            raise ValueError('An existing user-defined set is required for geom_ids.')
        original_membership = {
            gid: vsp.GetSetFlag(gid, geom_set) for gid in original_ids
        }
    else:
        geom_set = vsp.SET_ALL if geom_set is None else geom_set
        if not isinstance(geom_set, Integral) or not 0 <= geom_set < vsp.GetNumSets():
            raise ValueError('geom_set must be a valid set index.')
        geom_set = int(geom_set)
        if not vsp.GetGeomSetAtIndex(geom_set):
            raise ValueError('The selected geometry set is empty.')

    original_visibility = {
        gid: vsp.GetSetFlag(gid, vsp.SET_SHOWN) for gid in original_ids
    }
    export_flags = {}
    for name in ('CompGeom_TXT_Export', 'CompGeom_CSV_Export'):
        parm_id = vsp.FindParm(vsp.GetVehicleID(), name, 'ExportFlag')
        if not parm_id:
            raise RuntimeError(f'CompGeom export parameter not found: {name}.')
        export_flags[parm_id] = vsp.GetParmVal(parm_id)

    result_name = 'Comp_Geom'
    original_result_count = vsp.GetNumResults(result_name)
    try:
        if geom_ids is not None:
            for gid in original_ids:
                vsp.SetSetFlag(gid, geom_set, gid in target_ids)

        with suppress_stdout() if verbose < 2 else nullcontext():
            mesh_id = vsp.ComputeCompGeom(geom_set, False, 0)

        # ComputeCompGeom returns a MeshGeom ID, not a Results ID. A failed
        # call may leave an older result as the latest one.
        if not mesh_id or mesh_id == 'NONE' or mesh_id in original_ids or mesh_id not in vsp.FindGeoms():
            raise RuntimeError('CompGeom did not create a new MeshGeom.')
        if vsp.GetNumResults(result_name) != original_result_count + 1:
            raise RuntimeError('CompGeom did not create exactly one new result.')
        result_id = vsp.FindResultsID(result_name, original_result_count)
        if not result_id or tuple(vsp.GetStringResults(result_id, 'Mesh_GeomID')) != (mesh_id,):
            raise RuntimeError('CompGeom result does not match the generated MeshGeom.')

        # CompGeom has mixed string/vector/scalar data, unlike VSPAERO ResultsVec.
        area_volume_fields = ('Theo_Area', 'Wet_Area', 'Theo_Vol', 'Wet_Vol')
        count_fields = ('Num_Meshes', 'Num_Degen_Tris_Removed',
                        'Num_Open_Meshes_Removed', 'Num_Open_Meshes_Merged')
        name_fields = ('Meshes_Removed_Names', 'Meshes_Merged_Names')
        total_fields = tuple('Total_' + field for field in area_volume_fields)
        required = {'Comp_Name', *area_volume_fields, *count_fields, *name_fields, *total_fields}
        missing = required - set(vsp.GetAllDataNames(result_id))
        if missing:
            raise RuntimeError(f'CompGeom result is missing fields: {sorted(missing)}.')

        summary = {}
        for fields, getter in ((total_fields, vsp.GetDoubleResults),
                               (count_fields, vsp.GetIntResults)):
            for field in fields:
                values = getter(result_id, field)
                if len(values) != 1 or not np.isfinite(values[0]):
                    raise RuntimeError(f'Invalid CompGeom scalar: {field}.')
                summary[field] = values[0]
        for field in name_fields:
            summary[field] = list(vsp.GetStringResults(result_id, field))

        data = {'Comp_Name': list(vsp.GetStringResults(result_id, 'Comp_Name'))}
        for field in area_volume_fields:
            data[field] = list(vsp.GetDoubleResults(result_id, field))
        if summary['Num_Open_Meshes_Removed'] or summary['Num_Open_Meshes_Merged']:
            warnings.warn(
                'CompGeom modified open meshes: '
                f"removed={summary['Num_Open_Meshes_Removed']} {summary['Meshes_Removed_Names']}, "
                f"merged={summary['Num_Open_Meshes_Merged']} {summary['Meshes_Merged_Names']}. "
                'Review the geometry before using its volume.',
                RuntimeWarning, stacklevel=2,
            )
        if summary['Num_Meshes'] <= 0 or any(len(values) != summary['Num_Meshes'] for values in data.values()):
            raise RuntimeError('CompGeom returned no meshes or inconsistent component rows.')
        components = pd.DataFrame(data)
        if not np.isfinite(components[list(area_volume_fields)].to_numpy()).all():
            raise RuntimeError('CompGeom returned non-finite component area or volume.')
    finally:
        # Also handle a native/API exception after creating a mesh or result.
        # The analysis is synchronous: only this call can have added Geoms.
        for gid in list(vsp.FindGeoms()):
            if gid not in original_ids:
                vsp.DeleteGeom(gid)
        for index in range(vsp.GetNumResults(result_name) - 1, original_result_count - 1, -1):
            vsp.DeleteResult(vsp.FindResultsID(result_name, index))
        for gid, flag in original_membership.items():
            vsp.SetSetFlag(gid, geom_set, flag)
        for gid, flag in original_visibility.items():
            vsp.SetSetFlag(gid, vsp.SET_SHOWN, flag)
        for parm_id, value in export_flags.items():
            vsp.SetParmVal(parm_id, value)
        vsp.Update()

    if verbose:
        print(f"CompGeom: meshes={summary['Num_Meshes']}, "
              f"wet area={summary['Total_Wet_Area']:.8g}, "
              f"wet volume={summary['Total_Wet_Vol']:.8g}", flush=True)
    return components, summary

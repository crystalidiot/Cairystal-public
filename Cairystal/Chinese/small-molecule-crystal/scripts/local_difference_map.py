"""Sample an unweighted Fo-Fc map from a centrosymmetric native SHELXL LIST 6 export."""
import argparse
import collections
import json
import math
from pathlib import Path
import tempfile
import time

import gemmi
import numpy as np

from crystal_runtime import symmetry_operations
from structure_diagnostics import digest, newjson, res_records, structure


def selected_sites(atoms, labels):
    by_label = collections.defaultdict(list)
    for atom in atoms:
        by_label[atom['label'].upper()].append(atom)
    selected = []
    for label in labels:
        matches = by_label.get(label.upper(), [])
        if len(matches) != 1:
            problem = 'ambiguous' if matches else 'missing'
            raise ValueError(f'{problem} CIF atom-site label {label!r}; use the full site label including its residue or disorder suffix')
        selected.append((label, matches[0]))
    return selected


def sphere_offsets(radius, step):
    # Keep the historical sampling origin, inclusion of boundary points, and x/y/z order.
    axis = np.arange(-radius, radius + step * .1, step)
    x, y, z = np.ogrid[:len(axis), :len(axis), :len(axis)]
    inside = axis[x]**2 + axis[y]**2 + axis[z]**2 <= radius**2
    offsets = np.column_stack([axis[idx] for idx in np.nonzero(inside)])
    if not len(offsets):
        raise ValueError('No points inside the requested sphere; reduce the sampling step')
    return offsets


def sample_region(grid, cell, label, xyz, offsets, radius, step):
    centre = cell.orthogonalize(gemmi.Fractional(*xyz))
    positions = offsets + [centre.x, centre.y, centre.z]
    batch = getattr(grid, 'interpolate_position_array', None)
    if batch is None:
        values = np.array([grid.interpolate_value(cell.fractionalize(gemmi.Position(*p))) for p in positions])
    else:
        # Gemmi takes orthogonal positions in angstroms; its default interpolation is linear.
        values = np.asarray(batch(positions, order=1), dtype=np.float64)
    order = np.argsort(values)
    low, high = int(order[0]), int(order[-1])

    def fractional_at(index):
        point = cell.fractionalize(gemmi.Position(*positions[index]))
        return [point.x, point.y, point.z]

    return {
        'label': label, 'centre_fractional': xyz, 'radius_A': radius, 'step_A': step, 'points': len(values),
        'density_at_atom': grid.interpolate_value(gemmi.Fractional(*xyz)),
        'local_max': float(values[high]), 'max_fractional': fractional_at(high),
        'local_min': float(values[low]), 'min_fractional': fractional_at(low),
        'rms_about_zero': float(np.sqrt(np.mean(values * values))),
        'positive_integral_on_sample_grid': float(np.maximum(values, 0).sum() * step**3),
        'integral_scope': 'Overlapping atom-centred spheres and Fourier truncation: not a solvent electron count or formula.'
    }


def calculate(fcf, output, baseline_cif, baseline_res, labels, radius=1.6, step=.2):
    if not all(math.isfinite(v) and v > 0 for v in [radius, step]) or (math.ceil(2*radius/step)+1)**3 > 2000000:
        raise ValueError('Invalid or excessive local map sampling')
    start = time.perf_counter()
    fcf, out = Path(fcf), Path(output)
    if out.exists():
        raise FileExistsError(str(out))
    block = gemmi.cif.read_file(str(fcf)).sole_block()
    if block.find_value('_shelx_refln_list_code') != '6':
        raise ValueError('Native LIST 6 FCF required')
    params = ['length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma']
    cell = gemmi.UnitCell(*[gemmi.cif.as_number(block.find_value('_cell_'+p)) for p in params])
    ops = gemmi.GroupOps([gemmi.Op(gemmi.cif.as_string(v)) for v in block.find_values('_space_group_symop_operation_xyz')])
    sg = gemmi.find_spacegroup_by_ops(ops)
    if sg is None or not sg.is_centrosymmetric():
        raise ValueError('This tested map route currently requires a centrosymmetric setting')
    model, model_cell, _, atoms, _ = structure(baseline_cif, baseline_res)
    if symmetry_operations(block) != symmetry_operations(model):
        raise ValueError('Map/model symmetry setting mismatch')
    if max(abs(x-y) for x,y in zip(cell.parameters,model_cell.parameters)) > .01:
        raise ValueError('Map/model cell mismatch')
    sites = selected_sites(atoms, labels)
    tags = ['_refln_index_h','_refln_index_k','_refln_index_l','_refln_F_squared_meas',
            '_refln_F_squared_sigma','_refln_F_calc','_refln_phase_calc']
    rows = np.array([[float(v) for v in row] for row in block.find(tags)], dtype=float)
    if not len(rows) or not np.isfinite(rows).all():
        raise ValueError('Missing/nonfinite LIST6 data')
    if not np.equal(rows[:,:3], np.round(rows[:,:3])).all():
        raise ValueError('Noninteger reflection indices are not permitted')
    hkl = rows[:,:3].astype(np.int32)
    if len({tuple(x) for x in hkl}) != len(hkl):
        raise ValueError('Duplicate hkl records need explicit merging review')
    coefficients = ((np.sqrt(np.maximum(rows[:,3],0)) - rows[:,5])*np.exp(1j*np.deg2rad(rows[:,6]))).astype(np.complex64)
    data = gemmi.ComplexAsuData(cell, sg, hkl, coefficients)
    if math.prod(data.get_size_for_hkl(sample_rate=4)) > 20000000:
        raise ValueError('Map size exceeds bounded local diagnostic route')
    grid = data.transform_f_phi_to_map(sample_rate=4)
    offsets = sphere_offsets(radius, step) if sites else None
    regions = [sample_region(grid, cell, label, atom['xyz'], offsets, radius, step) for label, atom in sites]
    peak_file = fcf.with_suffix('.res')
    peaks = res_records(peak_file)['peaks'] if peak_file.is_file() else []
    comparisons = []
    for peak in peaks[:10]:
        value = grid.interpolate_value(gemmi.Fractional(*peak['xyz']))
        comparisons.append({'label':peak['label'], 'SHELXL_peak':peak['height'],
                            'Gemmi_at_reported_coordinate':value, 'difference':value-peak['height']})

    result = {
        'schema': 1, 'source_fcf': str(fcf), 'source_sha256': digest(fcf),
        'baseline_cif_sha256': digest(baseline_cif), 'baseline_res_sha256': digest(baseline_res),
        'native_peak_res_sha256': digest(peak_file) if peak_file.is_file() else None,
        'method': '(sqrt(max(Fo2,0))-Fc)*exp(i*phi_calc); crystallographic FFT normalized by cell volume',
        'sampling_backend': 'gemmi_batch' if hasattr(grid,'interpolate_position_array') else 'gemmi_scalar',
        'space_group': sg.xhm(), 'reflections': len(rows), 'negative_Fo2_clipped_for_map': int((rows[:,3]<0).sum()),
        'grid_dimensions': list(grid.shape), 'grid_max': float(grid.array.max()), 'grid_min': float(grid.array.min()),
        'grid_rms': float(grid.array.std()), 'regions': regions, 'SHELXL_peak_comparison': comparisons,
        'limitations': ['Model-derived phases can bias the map, including an omit map. Density alone cannot determine atom identity or occupancy.',
                        'Unweighted map coefficients and interpolation may differ from SHELXL peak optimization.',
                        'All LIST 6 rows are used. Any omissions or resolution limits in the native export remain in effect.',
                        'Positive integral is diagnostic only, not absolute electron counting.']
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.cairystal-map-', dir=out.parent) as tmp:
        ready = Path(tmp)/'ready'
        ready.mkdir()
        ccp4 = gemmi.Ccp4Map()
        ccp4.grid = grid
        ccp4.update_ccp4_header()
        ccp4.write_ccp4_map(str(ready/'difference.ccp4'))
        result['seconds'] = time.perf_counter()-start
        newjson(ready/'map_summary.json', result)
        if out.exists():
            raise FileExistsError(str(out))
        ready.rename(out)
    return result


def brief_output(output, result):
    regions = result['regions']
    reply = {'seconds': result['seconds'], 'site_count': len(regions),
             'report': str((Path(output)/'map_summary.json').resolve()),
             'difference_map': str((Path(output)/'difference.ccp4').resolve())}
    for key, extreme in [('local_max', max), ('local_min', min)]:
        site = extreme(regions, key=lambda region: region[key]) if regions else None
        reply[key] = {'label': site['label'], 'e_per_A3': site[key]} if site else None
    return reply


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ['fcf','output','baseline-cif','baseline-res']:
        parser.add_argument('--'+option, required=True)
    parser.add_argument('--labels', nargs='+', required=True)
    parser.add_argument('--radius', type=float, default=1.6, help='Sampling sphere radius in angstroms')
    parser.add_argument('--step', type=float, default=.2, help='Cartesian sampling step in angstroms')
    parser.add_argument('--brief', action='store_true', help='Show two extrema and artifact paths; retain all sites in JSON')
    a = parser.parse_args()
    v = calculate(a.fcf,a.output,a.baseline_cif,a.baseline_res,a.labels,a.radius,a.step)
    reply = brief_output(a.output,v) if a.brief else {'output':a.output,'seconds':v['seconds'],'regions':v['regions']}
    print(json.dumps(reply,ensure_ascii=False))

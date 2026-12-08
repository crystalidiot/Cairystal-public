"""Compare alternative orientations of one hydrogen-free organic scaffold on its original HKL."""
from pathlib import Path
import json
import shutil
import time
import numpy as np

from crystal_runtime import paired_bundle, records, sha, write_json
from guest_paths import WorkingModel, native
from whole_molecule_disorder import bonds, target_peaks, trace, split_rows
import whole_chemistry


def screen(m):
    labels = m.ordered(m.heavy)
    if not 8 <= len(labels) <= 60 or len(m.atoms) != len(labels):
        return None
    if len(next(row for row in m.rows if row[0].upper() == 'FVAR')) != 2:
        return None
    atoms = [m.atoms[k] for k in labels]
    if any(a['element'] not in {'C','N','O'} or a['part'] or a['residue'] != '0'
           or a['encoded_sof'] != 11 or abs(a['occupancy']-1) > .002 for a in atoms):
        return None
    z = float(next(r[1] for r in m.rows if r[0].upper() == 'ZERR'))
    if z != len(m.ops) or any(len({tuple(round(t % 1, 4) for t in op.apply_to_xyz(a['xyz']))
                                   for op in m.ops}) != len(m.ops) for a in atoms):
        return None
    if r1(m) < .09:
        return None
    xyz = np.array([m.cart @ m.at[k] for k in labels])
    try:
        edges, angles = bonds(xyz)
    except ValueError:
        return None
    peaks, heights = target_peaks(m, xyz)
    if len(peaks) < 6:
        return None
    order = np.argsort(-heights, kind='stable')[:96]
    peaks, heights = peaks[order], heights[order]
    d = np.linalg.norm(peaks[:, None] - xyz[None, :], axis=2)
    anchors = np.unique(d[(heights >= .40) & (d.min(axis=1) >= .60) & (d.min(axis=1) <= 1.9)].argmin(axis=1))
    if len(anchors) < 4:
        return None
    span = np.linalg.norm(xyz[:, None] - xyz[None, :], axis=2)
    if span[np.ix_(anchors, anchors)].max() < .52*span.max():
        return None
    return labels, xyz, edges, angles, peaks, heights


def r1(model):
    return float(model.block.find_value('_refine_ls_R_factor_gt'))


def rankable(metrics):
    return (metrics.get('NPD_atoms') == 0 and metrics.get('R1_observed') is not None
            and (metrics.get('last_abs_max_shift_esd') is not None))


def compare(base, out, software, stem='case', model=None, inputs=None):
    started = time.perf_counter()
    base, out = Path(base), Path(out)
    m = model or WorkingModel(base, stem)
    inputs = inputs if inputs is not None else screen(m)
    out.mkdir(parents=True, exist_ok=False)
    report = dict(status='not_applicable', source_stage=str(base), model_adopted=False,
                  trials=[], chemistry=[], anisotropic=[], seconds=None)
    def save():
        report['seconds'] = round(time.perf_counter()-started, 3)
        write_json(out/'result.json', report)
        return report
    if inputs is None:
        return save()
    labels, xyz, edges, angles, peaks, heights = inputs
    # Initial SHELXT atom types are provisional. Freeze its data and test pairing first.
    original = paired_bundle(base, stem)
    source = out/'source'
    source.mkdir()
    for ext, path in original['files'].items():
        shutil.copy2(path, source/('case.'+ext))
    report.update(source_hashes=original['source_sha256'], source_labels=labels, edges=edges,
                  initial_R1=r1(m), peak_images=len(peaks), status='searching')
    save()
    poses = trace(xyz, peaks, heights)
    if not poses:
        report['status'] = 'no_supported_orientation'
        return save()
    for idx, pose in enumerate(poses, 1):
        trial = dict(id=idx, matched=pose['matched'], rms_A=pose['rms_A'], density_score=pose['score'])
        report['trials'].append(trial)
        try:
            rows, groups = split_rows(m, labels, pose['coords'], edges, angles)
            seed = out/f'pose_{idx}'
            trial['isotropic'] = native(source, seed, rows, software, 12)
            rows = records((seed/'case.res').read_text('latin1'))
            at = next(i for i, row in enumerate(rows) if row[0].upper() == 'FVAR')
            rows[at:at] = [['ANIS', *groups[0]], ['RIGU','.008','.016',*groups[0]]]
            fit = out/f'major_ani_{idx}'
            trial['major_ani'] = native(seed, fit, rows, software, 24)
            trial.update(directory=str(fit), groups=groups)
            pop = float(next(row[2] for row in records((fit/'case.res').read_text('latin1')) if row[0]=='FVAR'))
            trial['major_population'] = pop
            trial['promote'] = (rankable(trial['major_ani']) and .51 < pop < .95 and
                                trial['major_ani']['R1_observed'] < r1(m)-.005)
        except (ValueError, OSError, RuntimeError, KeyError) as exc:
            trial['error'] = str(exc)
        save()
    shortlist = sorted([t for t in report['trials'] if t.get('promote')],
                       key=lambda t: t['major_ani']['R1_observed'])[:2]
    report['status'] = 'candidates_for_review' if shortlist else 'retain_control'
    for trial in shortlist:
        folder, groups = Path(trial['directory']), trial['groups']
        try:
            # Some weak minor sites are omitted by SHELXL from the summary CIF. Element
            # proposals use the major coordinates directly from its native refinement.
            rows = records((folder/'case.res').read_text('latin1'))
            coordinates = {r[0]: m.cart @ np.array(r[2:5], dtype=float)
                           for r in rows if r[0] in groups[0]}
            coords = np.array([coordinates[k] for k in groups[0]])
            sfac = next(r[1:] for r in rows if r[0]=='SFAC')
            plans = whole_chemistry.proposals(coords, edges, [m.atoms[k]['element'] for k in labels], {e.upper() for e in sfac})
        except (ValueError, KeyError, RuntimeError) as exc:
            trial['chemistry_error'] = str(exc)
            continue
        for j, plan in enumerate(plans, 1):
            chem = out/f'chem_{trial["id"]}_{j}'
            item = dict(source=trial['id'], plan=plan, directory=str(chem))
            report['chemistry'].append(item)
            try:
                instructions, names = whole_chemistry.apply(rows, groups, plan)
                item['metrics'] = native(folder, chem, instructions, software, 20)
                item['groups'] = names
                write_json(chem/'geometry_map.json',dict(source=labels, groups=names, edges=edges, angles=angles))
            except (ValueError, KeyError, OSError, RuntimeError) as exc:
                item['error'] = str(exc)
            save()
    # Select a limited set for the expensive ADP comparison, never certify chemistry by R alone.
    for trial in shortlist:
        options = [c for c in report['chemistry'] if c['source']==trial['id'] and rankable(c.get('metrics', {}))]
        options.sort(key=lambda c: c['metrics']['R1_observed'])
        for candidate in options[:2]:
            base_chem = Path(candidate['directory'])
            dest = out/('ani_'+base_chem.name)
            entry = dict(directory=str(dest), parent=str(base_chem))
            report['anisotropic'].append(entry)
            try:
                rows = [r for r in records((base_chem/'case.res').read_text('latin1')) if r[0]!='EADP']
                loc = next(i for i, r in enumerate(rows) if r[0]=='FVAR')
                minor = candidate['groups'][1]
                rows[loc:loc] = [['ANIS',*minor], ['RIGU','.004','.008',*minor], ['SIMU','.025','.05','1.7',*minor]]
                entry['metrics'] = native(base_chem, dest, rows, software, 24)
                shutil.copy2(base_chem/'geometry_map.json', dest/'geometry_map.json')
                entry['population'] = float(next(r[2] for r in records((dest/'case.res').read_text('latin1')) if r[0]=='FVAR'))
            except (ValueError, KeyError, OSError, RuntimeError) as exc:
                entry['error'] = str(exc)
            save()
    from whole_orientation_review import review
    try:
        report['review'] = review(report['anisotropic'],out/'review',software)
    except (ValueError, KeyError, OSError, RuntimeError) as exc:
        report['review'] = dict(status='needs_review',reason=str(exc))
    if any(sha(path) != original['source_sha256'][ext] for ext,path in original['files'].items()):
        raise ValueError('Source refinement files changed during comparison')
    report['source_unchanged'] = True
    from orientation_guidance import advise
    try:
        advice = advise(report,out)
        report['guidance'] = dict(path=str(out/'orientation_guidance.json'), actions=[s['code'] for s in advice['steps']])
    except (OSError,ValueError,KeyError,RuntimeError) as exc:
        report['guidance'] = dict(error=str(exc))
    return save()


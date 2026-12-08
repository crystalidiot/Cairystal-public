"""Test restraint sensitivity and shared sites after independent placements agree."""
from pathlib import Path
import json
import shutil
import numpy as np

from crystal_runtime import paired_bundle
from guest_paths import WorkingModel, native
from routine_finish import read_weights
from whole_shared_sites import candidates, compare as compare_shared


def geometry(model, mapping):
    groups = mapping['groups']
    lengths = np.array([[model.length(model.at[group[i]], model.at[group[j]])
                         for i,j in mapping['edges']] for group in groups])
    return dict(mean_bond_difference_A=float(abs(lengths[0]-lengths[1]).mean()),
                max_bond_difference_A=float(abs(lengths[0]-lengths[1]).max()),
                minor_max_Ueq=max(model.atoms[k]['Ueq'] for k in groups[1]),
                minor_min_eigenvalue=min(float(np.linalg.eigvalsh(model.atoms[k]['cartesian_tensor']).min())
                                         for k in groups[1]))


def review(variants, out, software):
    qualified = []
    for row in variants:
        metrics = row.get('metrics',{})
        if (metrics.get('NPD_atoms') != 0 or (metrics.get('last_abs_max_shift_esd') or 0) > .1
                or metrics.get('last_abs_max_shift_esd') is None or not .51 < row.get('population',0) < .95):
            continue
        folder = Path(row['directory'])
        mapping = json.loads((folder/'geometry_map.json').read_text('utf8'))
        try:
            m = WorkingModel(folder)
            stats = row['geometry'] = geometry(m, mapping)
            if stats['minor_min_eigenvalue']<=0 or stats['max_bond_difference_A']>.16:
                continue
            labels = sum(mapping['groups'],[])
            qualified.append((metrics['R1_observed'],folder,mapping,labels,np.array([m.cart@m.at[k] for k in labels])))
        except (ValueError,KeyError,TypeError,np.linalg.LinAlgError) as exc:
            row['geometry_error'] = str(exc)
    qualified.sort(key=lambda item:(item[0],str(item[1])))
    if not qualified:
        return dict(status='no_converged_comparison')
    _, folder, mapping, labels, xyz = qualified[0]
    agreeing = [str(f) for _,f,_,keys,y in qualified[1:] if keys==labels and
                np.sqrt(np.mean(np.sum((xyz-y)**2,axis=1))) < .15]
    if not agreeing:
        return dict(status='placements_need_review')
    out.mkdir()
    result = dict(status='concordant_placements', starting_model=str(folder), other_models=agreeing,
                  sensitivity=[], model_adopted=False)
    model = WorkingModel(folder)
    _, weights = read_weights(model.res.read_text('latin1'))
    # Hold the same weight law across all restraint-strength branches.
    for multiplier, suffix in [(1,'original'),(2,'relaxed'),(None,'released')]:
        dest = out/suffix
        item = dict(directory=str(dest), sadi_multiplier=multiplier)
        result['sensitivity'].append(item)
        rows = []
        for row in model.rows:
            if row[0]=='WGHT' and weights:
                row=['WGHT', *map(str,weights)]
            if row[0]=='SADI':
                if multiplier is None:
                    continue
                row = ['SADI',str(float(row[1])*multiplier),*row[2:]]
            rows.append(row)
        try:
            item['metrics'] = native(folder,dest,rows,software,24)
            shutil.copy2(folder/'geometry_map.json',dest/'geometry_map.json')
            item['geometry'] = geometry(WorkingModel(dest),mapping)
        except (ValueError,OSError,KeyError,RuntimeError,TypeError,np.linalg.LinAlgError) as exc:
            item['error'] = str(exc)
    # A positive-definite, settled model with a modest relaxed-bond difference can
    # seed shared-site tests. Keep results for inspection; never change the control.
    mid = result['sensitivity'][1]
    metrics = mid.get('metrics',{})
    geom = mid.get('geometry',{})
    if (metrics.get('NPD_atoms') == 0 and metrics.get('last_abs_max_shift_esd',1) <= .1 and
            geom.get('minor_min_eigenvalue',0)>0 and geom['max_bond_difference_A']<=.16):
        base = Path(mid['directory'])
        paired_bundle(base,'case')
        if candidates(WorkingModel(base),mapping['groups']):
            shared = compare_shared(base,out/'shared_sites',software,mapping['groups'])
            result['shared_site_trials'] = len(shared['trials'])
            result['shared_site_report'] = str(out/'shared_sites/result.json')
    return result


"""Compare chemically equivalent arms under a single symmetry operation for the whole ion."""
from itertools import permutations
from pathlib import Path
import numpy as np

from guest_paths import WorkingModel


def align(reference, other, central, branches, elements, operations, cart):
    """Coordinates are fractional, are unwrapped as one molecule and retain the same origin."""
    reference = np.asarray(reference)
    other = np.asarray(other)
    trials = []
    for op in operations:
        xyz = np.array([op.apply_to_xyz(point) for point in other])
        xyz += np.rint(reference[central] - xyz[central])
        for assignment in permutations(branches):
            order = list(range(len(elements)))
            for (i, j), (s, t) in zip(branches, assignment):
                order[i], order[j] = s, t
            if any(elements[i] != elements[j] for i, j in enumerate(order)):
                continue
            distance = np.linalg.norm((xyz[order] - reference) @ cart.T, axis=1)
            trials.append((float(np.mean(distance**2)), distance))
    if not trials:
        raise ValueError("No element- and connectivity-preserving assignment")
    return min(trials, key=lambda item: item[0])[1]


def assess(report, labels, elements, central, branches):
    controls = [c for c in report['controls'] if 'error' not in c and c.get('unit_discrepancies') == {}
                and c['metrics'].get('NPD_atoms') == 0 and c['metrics'].get('last_abs_max_shift_esd',1) <= .1]
    full = next((c for c in controls if c['shared'] and c['restraint_scale'] == 1), None)
    split = next((c for c in controls if not c['shared'] and c['restraint_scale'] == 1), None)
    review = dict(shared_center_supported_as_working_choice=False, equivalent_pose_uncertainty_A={},
                  scope='Spread among sampled starts is a sensitivity diagnostic, not a coordinate standard uncertainty.')
    if not (split and full):
        review['next_action']='Inspect convergence, ADPs and UNIT before comparing the central site.'
        return review
    model = WorkingModel(full['directory'])
    alternative = WorkingModel(split['directory'])
    distances = {}
    for anchor, group in labels.items():
        displacement = alternative.at[group[central]] - model.at[group[central]]
        distances[anchor] = float(np.linalg.norm(model.cart @ (displacement - np.rint(displacement))))
    review['center_displacement_A'] = distances
    review['shared_minus_split_R1'] = full['metrics']['R1_observed'] - split['metrics']['R1_observed']
    common = (max(distances.values()) <= .20 and abs(review['shared_minus_split_R1']) <= .002
              and full['max_bond_deviation_A'] <= .12)
    review['shared_center_supported_as_working_choice'] = common
    review['working_control'] = (full if common else split)['directory']
    review['next_action']='Compare the guest-omit map at each arm and retain chemically plausible alternative orientations.'
    # Analyze comparably fitting anisotropic starts; never mix different reflection counts or chemistries.
    candidates = [c for c in report['finalists'] if c.get('metrics',{}).get('NPD_atoms') == 0 and
                  c['metrics'].get('last_abs_max_shift_esd',1) <= .1 and c['metrics']['unique'] == split['metrics']['unique']]
    if candidates:
        best = min(c['metrics']['R1_observed'] for c in candidates)
        candidates = [c for c in candidates if c['metrics']['R1_observed'] <= best + .004]
    for anchor, group in labels.items():
        reference = np.array([alternative.at[s] for s in group])
        spreads = []
        for item in candidates:
            fit = WorkingModel(item['directory'])
            spreads.append(align(reference, [fit.at[s] for s in group], central, branches, elements, model.ops, model.cart))
        if spreads:
            review['equivalent_pose_uncertainty_A'][anchor] = dict(zip(group, np.max(spreads,axis=0).tolist()))
    review['alternative_count']=len(candidates)
    review['terminal_diagnostics']={}
    for group in labels.values():
        for i,j in branches:
            parent,tip=group[i],group[j]
            adp=model.atoms[tip]['cartesian_tensor']
            tests=[t for t in report.get('torsion_trials',[]) if t['terminal']==tip]
            good=[t for t in tests if t.get('metrics',{}).get('NPD_atoms')==0 and
                  (t['metrics'].get('last_abs_max_shift_esd') or 0)<=.1 and t['metrics'].get('last_abs_max_shift_esd') is not None
and abs(t['metrics']['R1_observed']-full['metrics']['R1_observed'])<=.0040001]
            vs=[]
            for t in good:
                trial=WorkingModel(t['directory'])
                spread=align([model.at[k] for k in group],[trial.at[k] for k in group],central,branches,elements,model.ops,model.cart)
                vs.append(float(spread[j]))
            largest=float(np.sqrt(max(np.linalg.eigvalsh(adp)))) if adp is not None else None
            ratio=model.atoms[tip]['Ueq']/max(.0001,model.atoms[parent]['Ueq'])
            # An ADP width describes displacement/delocalization. It is not a coordinate e.s.d.
            review['terminal_diagnostics'][tip]=dict(parent=parent,Ueq_ratio=ratio,largest_rms_displacement_A=largest,
                comparable_torsion_starts=len(vs),max_shift_across_torsions_A=max(vs,default=None),
                needs_local_map_review=(not vs or max(vs)>.35 or (largest is not None and largest>.50) or ratio>1.6))
    review['weakly_localized_or_untested']=[k for k,v in review['terminal_diagnostics'].items() if v['needs_local_map_review']]
    review['ambiguous_sites'] = [site for group in review['equivalent_pose_uncertainty_A'].values()
                                 for site, distance in group.items() if distance > .35]
    return review

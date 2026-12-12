"""Short comparisons of complete 2D assignments using only current-run observations."""
import math
import time
import json
from pathlib import Path
from types import SimpleNamespace
from crystal_runtime import sha, write_json
from refinement_gate import assess

PROBE_CYCLES = 6


def plausible_fit(metrics):
    return metrics['R1_observed'] <= .12 and .5 <= metrics['GooF'] <= 2


def r1_margin(r1):
    return max(.003,.05*r1)

def settled(gate):
    m = gate['metrics']
    shift = m.get('last_abs_max_shift_esd')
    return (gate['execution_complete'] and not gate['review_reasons']
            and m.get('NPD_atoms') == 0 and shift is not None and 0 <= shift <= .01
            and all(isinstance(m.get(k), (int, float)) and math.isfinite(m[k])
                    for k in ('R1_observed', 'wR2', 'GooF', 'unique'))
            and m['R1_observed'] >= 0 and m['wR2'] >= 0 and m['GooF'] > 0 and m['unique'] > 0)


def broken_bonds(path, graph, mapping):
    """Only reject a converged ordinary assignment for a clearly absent required bond."""
    import gemmi
    from graph_assignment import geometry
    _, _, distances, _ = geometry(path, graph)
    elements = {a['id']: gemmi.Element(a['element']) for a in graph['atoms']}
    findings = []
    for left, right, _ in graph['bonds']:
        a, b = elements[left], elements[right]
        if a.name not in ('C', 'N', 'O') or b.name not in ('C', 'N', 'O'):
            continue
        pair = tuple(sorted((mapping[left], mapping[right])))
        distance = distances[pair]
        if distance > a.covalent_r + b.covalent_r + .55:
            findings.append({'required_sites': list(pair), 'distance_A': distance,
                             'covalent_radius_sum_A': a.covalent_r + b.covalent_r})
    return findings


def continue_unique(outcome, run, stages, journal, history):
    """A unique complete hypothesis can need more moving cycles after H placement."""
    from convergence_trend import ONLY_REASON, analyse

    label, source, baseline = outcome
    if (not baseline.get('execution_complete') or baseline.get('review_reasons') != [ONLY_REASON]
            or not plausible_fit(baseline['metrics'])):
        return outcome
    from routine_finish import movement_review, read_weights
    first = stages/source
    current = outcome
    for index in (1, 2):
        _, name, gate = current
        folder = stages/name
        trend = analyse((folder/'model.lst').read_text('latin1'), gate, (folder/'model.ins').read_text('latin1'))
        history[-1]['convergence_trend'] = trend
        write_json(journal, history)
        if not trend['eligible']:
            break
        plan = {'cycles': trend['suggested_extra_cycles'], 'reason': trend['reason']}
        current = run(f'{label}_continue_{index}', name, plan)
        _, actual, next_gate = current
        after = stages/actual
        if (sha(after/'model.hkl') != sha(first/'model.hkl')
                or next_gate['metrics'].get('unique') != baseline['metrics']['unique']):
            raise ValueError('Observations changed during graph continuation')
        weights = read_weights((after/'model.ins').read_text('latin1'))[0]
        if weights != read_weights((first/'model.ins').read_text('latin1'))[0]:
            raise ValueError('Weight changed during graph continuation')
        if settled(next_gate):
            history[-1]['stability'] = movement_review(first/'model.res', after/'model.res', baseline, next_gate)
            write_json(journal, history)
            break
        shift = next_gate['metrics'].get('last_abs_max_shift_esd')
        if (next_gate.get('review_reasons') != [ONLY_REASON] or shift is None
                or shift >= gate['metrics']['last_abs_max_shift_esd']):
            break
    return current


def run_candidate(root, state, folder, source, stage, candidate, plan, graph, competing, *, resume=None, unique=False):
    import crystal_pipeline as pipeline
    journal = folder / (candidate['id'] + '_attempts.json')
    if journal.is_file():
        history=json.loads(journal.read_text('utf8'))
    else:
        history=[]
    def run(label, origin, instructions):
        path = folder / (label + '_input.json')
        write_json(path, instructions)
        started = time.perf_counter()
        event = {'stage': label, 'source': origin, 'cycles': instructions['cycles']}
        history.append(event)
        write_json(journal, history)
        try:
            pipeline.step(root, state, SimpleNamespace(source=origin, plan=str(path), name=label),
                          publish_candidate=False, within_graph_batch=True)
            actual = label + '_hbonds'
            if not (root / 'session/stages' / actual / 'model.res').is_file():
                actual = label
            directory = root / 'session/stages' / actual
            gate = assess(directory, 'model')
            event.update(metrics=gate['metrics'], complete=gate['execution_complete'])
            return label, actual, gate
        except (ValueError, OSError, RuntimeError) as exc:
            event.update(complete=False, error=str(exc), evidence=str(root/'session/stages'/label))
            raise
        finally:
            event['seconds'] = round(time.perf_counter()-started, 5)
            write_json(journal, history)

    if resume is None and competing:
        try:
            resume = run(stage+'_probe', source, dict(plan, cycles=PROBE_CYCLES))
        except (ValueError, OSError, RuntimeError):
            if competing=='screen':
                raise
        if resume and settled(resume[2]):
            try:
                rejected=broken_bonds(root/'session/stages'/resume[1]/'model.res',graph,candidate['mapping'])
            except (KeyError,ValueError,RuntimeError):
                rejected=None
            if rejected is not None:
                return resume,history,rejected
        if competing=='screen':
            return resume,history,[]
    # Apply the assignment once. Continuations inherit the refined coordinates and ADPs.
    if resume and resume[2]['execution_complete']:
        try:
            final = run(stage, resume[1], {'cycles': max(1,plan['cycles']-PROBE_CYCLES),
                         'reason':'Continue shortlisted graph assignment on the same data and weights.'})
            return final, history, []
        except (ValueError, OSError, RuntimeError):
            return run(stage+'_full', source, plan), history, []
    outcome = run(stage, source, plan)
    if unique:
        outcome = continue_unique(outcome, run, root/'session/stages', journal, history)
    return outcome, history, []


def screen_all(root,state,folder,source,name,candidates,graph):
    """Run every sibling from the same source before spending a continuation on any one."""
    probes={}
    for c in candidates:
        try:
            probes[c['id']]=run_candidate(root,state,folder,source,name+'_'+c['id'],c,c['plan'],graph,'screen')
        except (ValueError,OSError,RuntimeError):
            probes[c['id']]=None  # Unresolved. Retry on the full native route, never count as rejected.
    compatible={k:v for k,v in probes.items() if v and not v[2] and settled(v[0][2])}
    # Gaps count only for equally prepared, converged H-free models with the same
    # observations. A poor overall fit (e.g. an unresolved twin) cannot rank types.
    comparable=len(compatible)==len(candidates) and len({v[0][2]['metrics']['unique'] for v in compatible.values()})==1
    screened=set()
    if comparable:
        metrics={k:v[0][2]['metrics'] for k,v in compatible.items()}
        best=min(metrics,key=lambda k:metrics[k]['R1_observed'])
        m=metrics[best]
        if plausible_fit(m):
            for k,v in metrics.items():
                if (v['R1_observed']-m['R1_observed']>r1_margin(m['R1_observed'])
                        and v['wR2']-m['wR2']>max(.003,.025*m['wR2'])):
                    screened.add(k)
    # When all nearly stationary models fail the same broad goodness-of-fit
    # check, more cycles on those same assumptions do not resolve the chemistry.
    nearly=[]
    for trial in probes.values():
        if not trial or trial[2] or not trial[0][2]['execution_complete']:break
        gate=trial[0][2];m=gate['metrics']
        if any(not str(r).startswith('Not converged to the review threshold') for r in gate.get('review_reasons',[])):break
        if not all(type(m.get(k)) in (float,int) and math.isfinite(m[k]) for k in ('R1_observed','wR2','GooF','last_abs_max_shift_esd','unique')):break
        if m['unique']<=0 or m.get('NPD_atoms')!=0 or not 0<=m['last_abs_max_shift_esd']<=.05 or m['GooF']<=2:break
        nearly.append(m)
    common_misfit=(len(nearly)==len(probes) and len(nearly)>1 and len({m['unique'] for m in nearly})==1
                   and max(m['R1_observed'] for m in nearly)-min(m['R1_observed'] for m in nearly)<.01)
    write_json(folder/'short_screen.json',{'cycles':PROBE_CYCLES,'source':source,'order':list(probes),
        'screened_lower_fit':sorted(screened),'comparable_settled_probes':comparable,
        'common_fit_review_before_continuation':common_misfit,
        'scope':'Scheduling only. Final review retains competing metrics, including screened models.'})
    return probes,screened,common_misfit


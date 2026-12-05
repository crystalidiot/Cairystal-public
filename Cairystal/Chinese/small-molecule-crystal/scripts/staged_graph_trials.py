"""Short comparisons of complete 2D assignments using only current-run observations."""
import math
import time
from pathlib import Path
from types import SimpleNamespace
from crystal_runtime import write_json
from refinement_gate import assess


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


def run_candidate(root, state, folder, source, stage, candidate, plan, graph, competing):
    import crystal_pipeline as pipeline
    history = []
    journal = folder / (candidate['id'] + '_attempts.json')
    def run(label, origin, instructions):
        path = folder / (label + '_input.json')
        write_json(path, instructions)
        started = time.perf_counter()
        event = {'stage': label, 'source': origin, 'cycles': instructions['cycles']}
        history.append(event)
        write_json(journal, history)
        try:
            pipeline.step(root, state, SimpleNamespace(source=origin, plan=str(path), name=label))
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

    if not competing:
        return run(stage, source, plan), history, []
    # Only competing, H-free graph assignments use a short screen. The usual
    # one-candidate combined H path retains its native convergence budget.
    pilot = stage + '_probe'
    try:
        first = run(pilot, source, dict(plan, cycles=6))
    except (ValueError, OSError, RuntimeError):
        # A failed short probe supplies no evidence against the assignment.
        return run(stage, source, plan), history, []
    if settled(first[2]):
        try:
            rejected = broken_bonds(root/'session/stages'/first[1]/'model.res', graph, candidate['mapping'])
        except (KeyError, ValueError, RuntimeError):
            rejected = None
        if rejected is not None:
            return first, history, rejected
    # Resume only the refined coordinates/ADPs, never apply a rename twice.
    # If continuation itself fails, retain both attempts and try the unsplit protocol.
    if first[2]['execution_complete']:
        try:
            final = run(stage, first[1], {'cycles': plan['cycles']-6,
                         'reason':'Continue the same assignment and starting weights after six cycles.'})
            return final, history, []
        except (ValueError, OSError, RuntimeError):
            return run(stage+'_full', source, plan), history, []
    return run(stage, source, plan), history, []


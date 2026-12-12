"""Explain unresolved graph trials using their original sites and current native outputs."""
import json
import math
import re

from convergence_trend import RECORD
from crystal_runtime import sha, write_json
from hydrogen_plan import parse_graph, rule


def site_roles(graph, candidates):
    """A label can change after each trial. Align hypotheses by the unedited RES label."""
    atoms, edges = parse_graph(graph)
    roles = {}
    for key, atom in atoms.items():
        code, count, _ = rule(atom, list(edges[key].values()), 'supplied graph hypothesis')
        roles[key] = atom['element'], count, code, atom['formal_charge']
    choices = {}
    for candidate in candidates:
        for key, label in candidate['original_mapping'].items():
            choices.setdefault(label, {})[candidate['id']] = (candidate['mapping'][key], roles[key])
    return {label: values for label, values in sorted(choices.items())
            if len({role for _, role in values.values()}) > 1}


def native_signals(text):
    """Report the last shift and printed residuals. A split hint is not a decision."""
    signals = {}
    for shift in RECORD.finditer(text):
        signals['parameter'] = ' '.join(shift[3].split())
    labels = re.findall(r'^\s*(?:[+-]?[\d.]+\s+){3}(\S+)\s+may be split into\b', text, re.M | re.I)
    if labels:
        signals['split_hints'] = labels
    for match in re.finditer(r'^\s*(Highest peak|Deepest hole)\s+([+-]?[\d.]+)\s+at[^\r\n]*?'
                             r'\[\s*([\d.]+)\s+A from\s+(\S+?)\s*\]', text, re.M | re.I):
        key = 'peak' if match[1].lower().startswith('highest') else 'hole'
        signals[key] = dict(e_A3=float(match[2]), distance_A=float(match[3]), nearest=match[4])
    return signals


def describe(stages, folder, graph, candidates, trials):
    choices = site_roles(graph, candidates)
    rows = []
    for trial in trials:
        row = dict(id=trial['id'], stage=trial['stage'], complete=trial['execution_complete'])
        rows.append(row)
        if not row['complete']:
            row['error'] = trial.get('error')
            continue
        stage = stages / row['stage']
        m = trial['metrics']
        row['metrics'] = {key: m.get(key) for key in
                          ('R1_observed', 'wR2', 'GooF', 'unique', 'last_abs_max_shift_esd', 'NPD_atoms')}
        row['findings'] = trial.get('review_reasons', [])
        row['screening'] = trial.get('screening') or trial.get('disposition')
        view = json.loads((stage/'model_review.json').read_text('utf8'))
        by_label = {a['label'].upper(): a for a in view['atoms']}
        row['model'] = str(stage/'model.res')
        row['signals'] = native_signals((stage/'model.lst').read_text('latin1'))
        row['sites'] = {}
        for original, variants in choices.items():
            label, (element, h, code, charge) = variants[row['id']]
            atom = by_label[label.upper()]
            if atom['element'].upper() != element.upper():
                raise ValueError('Native type differs from graph at ' + label)
            u = atom.get('Ueq')
            row['sites'][original] = dict(label=label, element=element, proposed_H=h, HFIX=code, charge=charge,
                Ueq_A2=u if u is not None and math.isfinite(u) else None, contacts_A=atom['neighbors'])
    report = folder/'assignment_review.json'
    write_json(report, dict(trials=rows, original_sites=list(choices), selected=False,
        scope='Compare original sites across renaming. H counts are hypotheses. Contacts below 1.95 A and native split hints require chemical and map review.'))
    brief = dict(record=str(report), sha256=sha(report), trials=len(rows), site_count=len(choices),
                 original_sites=list(choices)[:10])
    if len(rows) == 1 and rows[0]['complete']:
        row = rows[0]
        signals = row['signals']
        brief.update(stage=row['stage'], parameter=signals.get('parameter'),
                     max_shift_esd=row['metrics']['last_abs_max_shift_esd'],
                     split_hints=signals.get('split_hints', [])[:5], hole=signals.get('hole'))
    return brief

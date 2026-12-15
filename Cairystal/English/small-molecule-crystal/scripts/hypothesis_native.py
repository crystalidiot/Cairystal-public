"""Isolated, same-observation comparisons, with the original native products retained."""
from contextlib import redirect_stdout
from collections import Counter
import math
import re
from types import SimpleNamespace
from time import perf_counter

import gemmi
from audit_occupancy import audit
from crystal_runtime import sha, write_json
from refinement_gate import assess
from run_crystal_stage import run


def refine(source, out, text, software, reason):
    hkl = source/'model.hkl'
    before = sha(hkl)
    start = perf_counter()
    ins = out.with_suffix('.ins')
    with ins.open('x', encoding='ascii') as stream:
        stream.write(text)
    args = SimpleNamespace(executable=software['shelxl'], ins=str(ins), hkl=str(hkl),
        parent_res=source/'model.res', stem='model', output=str(out), reason=reason,
        threads=2, timeout=150)
    with out.with_suffix('.log').open('x',encoding='utf8') as log,redirect_stdout(log):
        if run(args):
            raise ValueError('SHELXL stage failed, see '+str(out/'attempt.json'))
    if sha(out/'model.hkl') != before or sha(hkl) != before:
        raise ValueError('Changed HKL in an isolated comparison')
    gate = assess(out,'model')
    if not gate['execution_complete']:
        raise ValueError('Incomplete native refinement: '+str(gate.get('failures')))
    audit_result = audit(out/'model.res',gemmi)
    block = gemmi.cif.read_file(str(out/'model.cif')).sole_block()
    def field(tag):
        num = gemmi.cif.as_number(block.find_value('_'+tag) or '?')
        return num if math.isfinite(num) else None
    row = dict(path=str(out), elapsed=round(perf_counter()-start,4), metrics=gate['metrics'],
        flags=gate['review_reasons'], hkl_sha256=before, model_sha256=sha(out/'model.res'),
        occupancy_ok=not (audit_result['unit_discrepancies'] or audit_result['overlapping_orbit_groups']),
        dmin=field('refine_diff_density_min'),dmax=field('refine_diff_density_max'),
        nparams=field('refine_ls_number_parameters'),restraints=field('refine_ls_number_restraints'))
    write_json(out/'comparison.json',row)
    return row


def with_h(stage, session, graph, mapping, donor_basis):
    from crystal_session import edit_candidate
    from hydrogen_plan import generate, model_context, plan_from_decisions
    atoms,near,_ = model_context(stage/'model.res',require_h=True)
    decisions = generate(graph,mapping,atoms,near,donor_basis)
    plan = plan_from_decisions(decisions)
    return edit_candidate(session,stage/'model.res',plan)[0], decisions


def scalar(directory, label, number):
    """Native e.s.d. is mandatory; do not estimate it from the fit improvement."""
    matches=re.findall(r'(?m)^\s*\d+\s+([-.\d]+)\s+([.\d]+)\s+[-.\d]+\s+'+
                       label+r'\s+'+str(number)+r'\s*$', (directory/'model.lst').read_text('latin1'))
    if not matches:
        raise ValueError('Missing parameter e.s.d. for '+label)
    value,su=map(float,matches[-1])
    if not (0<su and 3*su<value<1-3*su):
        raise ValueError('Unresolved fraction for '+label)
    return dict(value=value,su=su)


def valid(row, control):
    m=row['metrics']
    return bool(not row['flags'] and row['occupancy_ok'] and m['NPD_atoms']==0
                and m['unique']==control['unique'] and m['unique']>0 and m['isotropic_nonH_atoms']==0
                and all(isinstance(x,(float,int)) and math.isfinite(x) for x in
                        [row['dmin'],row['dmax'],m['R1_observed'],m['wR2'],m['GooF'],m['last_abs_max_shift_esd']])
                and m['last_abs_max_shift_esd']<=.01)


def geometry(directory, graph, mapping, split=()):
    """Verify the covalent graph in each conformation. Check H counts by parent and PART."""
    from structure_diagnostics import res_records
    from disorder_native import children
    from hydrogen_plan import hydrogen_scope
    parsed=res_records(directory/'model.res')
    atoms=children(parsed)
    st=gemmi.read_small_structure(str(directory/'model.cif'))
    sites={s.label.upper():s for s in st.sites}
    if len(sites)!=len(st.sites) or any(not math.isfinite(s.u_iso) or s.u_iso<=0 for s in st.sites):
        raise ValueError('Invalid or ambiguous site parameters')
    expected={a['id']:a for a in graph['atoms']}
    alt={k:(a+'B' if a in split else a) for k,a in mapping.items()}
    if set(expected)!=set(mapping) or set(mapping.values())|set(alt.values())!=set(atoms):
        raise ValueError('Heavy-atom inventory changed')
    pop=sum(s.occ for s in st.sites if s.element.name=='H')
    if not math.isfinite(pop) or abs(pop-hydrogen_scope(graph)[0])>.01:
        raise ValueError('Hydrogen population changed')
    bonds={frozenset((a,b)) for a,b,_ in graph['bonds']}
    results=[]
    for m in ([mapping,alt] if split else [mapping]):
        rows=[]
        for key,label in m.items():
            a=sites[label]
            if a.element.name.upper()!=expected[key]['element'].upper() or len(atoms[label])!=expected[key]['hydrogens']:
                raise ValueError('Parent, element or H count mismatch: '+label)
            if any(abs(sites[h['label'].upper()].occ-a.occ)>.001 for h in atoms[label]):
                raise ValueError('Hydrogen occupancy mismatch: '+label)
            if label==mapping[key]:
                occ=a.occ + (sites[alt[key]].occ if label in split else 0)
                if not math.isfinite(occ) or abs(occ-1)>.001:
                    raise ValueError('Site population differs from 1: '+label)
        from itertools import combinations
        for a,b in combinations(m,2):
            sa,sb=sites[m[a]],sites[m[b]]
            length=st.cell.orthogonalize(sa.fract-sb.fract).length()
            if frozenset((a,b)) in bonds:
                if not 1.10<length<sa.element.covalent_r+sb.element.covalent_r+.20:
                    raise ValueError('Unexpected covalent length: '+m[a]+' '+m[b])
                rows.append([m[a],m[b],round(length,4)])
            elif length<1.78:
                raise ValueError('Unexpected short nonbonded contact: '+m[a]+' '+m[b])
        results.append(rows)
    return dict(weighted_H=round(pop,4),conformers=results)


def single_formula(text, account, graph):
    """Only change the reported unit if its integral composition reproduces UNIT."""
    from hydrogen_plan import hydrogen_scope
    if not graph.get('allow_equivalent_formula_units') or sum(a['formal_charge'] for a in graph['atoms']):
        raise ValueError('Single graph needs a verified neutral formula')
    mult=account['general_multiplicity']
    counts=Counter(a['element'].upper() for a in graph['atoms'])
    counts['H']=hydrogen_scope(graph)[0]
    actual=account['modeled_unit_cell_composition']
    if (account['unit_discrepancies'] or any(abs(actual.get(k,0)-2*mult*counts[k])>.01
                                            for k in set(counts)|set(actual))):
        raise ValueError('Two copies do not account for the full unit cell')
    zerr=re.findall(r'(?mi)^ZERR[ \t]+(\S+)',text)
    if len(zerr)!=1 or float(zerr[0]) not in {mult,2*mult}:
        raise ValueError('Ambiguous ZERR for two independent units')
    text=re.sub(r'(?mi)^ZERR[ \t]+\S+','ZERR '+str(2*mult),text)
    return re.sub(r'(?mi)^BOND[ \t]*$', 'BOND $H',text)


def finish(directory, output, control, software, updates, log, unit):
    """Follow weight suggestions only after choosing a stable fixed-weight comparison."""
    from disorder_native import update_text
    current=directory
    for i in range(updates):
        text=update_text((current/'model.res').read_text('latin1'),14,weights=True)
        if unit is not None:
            text=single_formula(text,audit(current/'model.res',gemmi),unit)
        out=output/('weights_'+str(i+1))
        row=refine(current,out,text,software,'Bounded weight update on retained candidate')
        log.append(row)
        if not valid(row,control) or row['metrics']['R1_observed']>control['R1_observed']+.003:
            break
        current=out
    if current==directory:
        raise ValueError('No verified continuation for the chemical formula')
    return current


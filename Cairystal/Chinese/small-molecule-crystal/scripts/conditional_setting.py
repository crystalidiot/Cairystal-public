"""Same-composition H-bearing subgroup controls for provisional local work only."""
from pathlib import Path
from decimal import Decimal, InvalidOperation
import math
import time

import gemmi
from audit_occupancy import audit
from crystal_runtime import records, sha
from crystal_session import logical_text
from hypothesis_native import refine
from symmetry_control import instructions, choose_subgroup
from symmetry_evidence import observations, fcf_map, intersection, absences, forbidden_fit


def verify_weights(folder, expected):
    """The INS must match exactly. SHELXL may round its six-place RES echo."""
    try:
        basis=tuple(map(Decimal,expected))
        if not basis or not all(w.is_finite() for w in basis):
            raise ValueError('Invalid parent WGHT')
        for filename,tolerance in [('model.ins',Decimal(0)),('model.res',Decimal('0.000001'))]:
            rows=records((folder/filename).read_text('latin1'))
            [weight]=[r for r in rows if r[0].upper()=='WGHT']
            actual=tuple(map(Decimal,weight[1:]))
            if len(actual)!=len(basis) or any(not x.is_finite() or abs(x-y)>tolerance
                                               for x,y in zip(actual,basis)):
                raise ValueError('Different WGHT in '+filename)
    except InvalidOperation as exc:
        raise ValueError('Invalid WGHT during subgroup comparison') from exc


def eligible(issues, comparison, source):
    """Only an otherwise clean model with one stable parent and bounded alternatives."""
    if comparison.get('errors') or comparison.get('skipped_nonpositive_sigma')!=0:
        return False
    models=comparison['models']
    stable=[m for m in models if not m['problems']]
    if (len(stable)!=1 or stable[0]['stage']!=source or stable[0]['origin']!='initial'
            or len(models)<2 or not all('npd' in m['problems'] for m in models if m!=stable[0])):
        return False
    status=comparison['status']
    screen=stable[0]['absence']
    if issues==['unobserved_absences']:
        return (status=='missing_absence_coverage' and comparison['working_source']==source
                and screen['measured_rows']==0)
    if issues!=['symmetry'] or status!='conflicting_absences':
        return False
    # Internal limits on doing extra work, never a rejection rule for measured rows.
    return (0<screen['rows_gt5']<=.005*screen['measured_rows']
            and 0<len(screen['strong'])<=2
            and all(5<r['max_z']<8 and r['above_5sigma']==1 and
                    0<(r['relative_to_positive_median'] or 1)<.05 for r in screen['strong']))


def control_input(parent_folder, paired, group, target, shift, chosen):
    """Expand both copies with identical riding geometry and the selected WGHT."""
    ins,basis=instructions(parent_folder,group,target,shift)
    rows=records(ins)
    template=records((paired/'model.res').read_text('latin1'))
    [weight]=[r for r in template if r[0]=='WGHT']
    [unit]=[r for r in template if r[0]=='UNIT']
    def sfac(lines):
        [symbols]=[r[1:] for r in lines if r[0]=='SFAC']
        return [s.upper() for s in symbols]
    if sfac(rows)!=sfac(template) or chosen['plan']['element_changes']:
        raise ValueError('An unchanged scattering list and parent assignment are required')
    labels={k.upper():v for k,v in basis['site_labels'].items()}
    fix=[]
    parents={}
    for k,item in chosen['groups'].items():
        if item['hfix'] not in (13,23,43,93):
            raise ValueError('Only simple non-rotating riding groups in this control')
        for label in labels[k]:
            fix.append(['HFIX',str(item['hfix']),label])
            parents[label.upper()]=item['count']
    if float(unit[sfac(rows).index('H')+1])!=len(target.operations())*sum(parents.values()):
        raise ValueError('Inconsistent H population')
    rows=[weight if r[0]=='WGHT' else unit if r[0]=='UNIT' else r for r in rows]
    j=next(i for i,r in enumerate(rows) if r[0]=='FVAR')
    rows[j:j]=fix
    return 'TITL comparison with common H and WGHT\n'+logical_text(rows),parents,labels


def displacement(paired, out, labels, rename, shift):
    """Check each expanded site against the parent's full orbit on the same axes."""
    parent=gemmi.read_small_structure(str(paired/'model.cif'))
    other=gemmi.read_small_structure(str(out/'model.cif'))
    original={s.label.upper():s for s in parent.sites}
    expanded={s.label.upper():s for s in other.sites if s.element.name!='H'}
    if set(expanded)!={k.upper() for pair in labels.values() for k in pair}:
        raise ValueError('Missing or additional subgroup atom')
    distances=[]
    for key,pair in labels.items():
        origin=original[rename[key]]
        for label in pair:
            site=expanded[label.upper()]
            if site.element!=origin.element:
                raise ValueError('Unexpected element in subgroup')
            point=gemmi.Fractional(*shift.inverse().apply_to_xyz(list(site.fract)))
            distances.append(min(parent.cell.find_nearest_pbc_image(point,
                gemmi.Fractional(*op.apply_to_xyz(list(origin.fract))),0).dist()
                for op in parent.spacegroup.operations()))
    return max(distances)


def decide(common, trials, forecasts, strong):
    """Reject preference if the original observations discriminate in favour of a rival."""
    if (not trials or common.get('status')!='compared' or common['signed_indices']<100
            or common['raw_rows']<.85*common['input_rows']):
        return False
    fits=common['models']
    err=fits['parent']['relative_error']
    if not 0<err<.20:
        return False
    for row in trials:
        alternate=fits[row['stage']]['relative_error']
        if (not 0<alternate or err-alternate>min(.002,.02*err) or not row['checked']):
            return False
        if row['stable'] and (not row['equivalent_fit'] or not 0<=row['max_distance_A']<.10):
            return False
        if strong:
            estimates=[f for f in forecasts if f['alternative']==row['stage']]
            if (len(estimates)!=1 or estimates[0]['covered']!=strong
                    or len(estimates[0]['peaks'])!=strong
                    # Test the size of the calculated contribution itself. A tiny
                    # predicted peak can move an observed 5.1 sigma just below five.
                    or any(not (0<=p['scaled_Fc2']<p['sigma'] and p['delta_over_input_sigma']>3)
                           for p in estimates[0]['peaks'])):
                return False
    return True


def followup(issues, comparison, key, decision):
    """Exactly one diagnostic after composition and riding sites have been checked."""
    if ('symmetry' not in issues or {'refinement','open_sites','other_AB','fragment_review'}&set(issues)
            or comparison.get('errors') or comparison.get('skipped_nonpositive_sigma')!=0
            or comparison.get('status') not in ('conflicting_absences','competing_stable')
            or not (decision.get('fragments') or {}).get('all_fragments_close')
            or decision.get('non_metadata_AB') or decision.get('fragment_error')):
        return False
    rows=[m for m in comparison['models'] if m['stage']==key]
    return (len(rows)==1 and not rows[0]['problems'] and rows[0]['origin']=='initial'
            and 1<=rows[0]['absence']['families_gt5']<=100)


def screen(folder, report, decision, competition, software):
    """Run bounded provisional checks or one diagnostic only. No adoption or reflection edits."""
    from disorder_native import children
    from structure_diagnostics import res_records
    start=time.perf_counter()
    record=Path(competition['record'])
    if record!=folder.parent/'symmetry_trials/comparison.json' or sha(record)!=competition['sha256']:
        raise ValueError('Changed symmetry record')
    from crystal_pipeline import read
    comparison=read(record)
    key=report['source']
    if comparison.get('status')!=competition['status']:
        raise ValueError('Inconsistent symmetry status')
    diagnostic=not eligible(decision['issues'],comparison,key)
    if diagnostic and not followup(decision['issues'],comparison,key,decision):
        return None
    paired=Path(report['after']['paired'])
    base=Path(report['control']['path'])
    chosen=next(r for r in report['trials'] if r['name']==report['provisional'])
    parent=gemmi.find_spacegroup_by_name(report['space_group'])
    if (parent.number!=14 or parent.qualifier not in {'b1','b2','b3'} or
            (not diagnostic and any(v['hfix'] not in (13,23,43,93) for v in chosen['groups'].values()))):
        return None
    if diagnostic and (sha(paired/'model.res')!=report['after']['source_sha256']
                       or sha(paired/'model.cif')!=report['after']['cif_sha256']):
        raise ValueError('Assembled model changed before symmetry diagnostic')
    if any(sha(base/k)!=h for k,h in report['control']['hashes'].items()):
        raise ValueError('Source changed after the parent refinement')
    data=observations(paired/'model.hkl',comparison['hkl_sha256'])
    evidence=absences(data,parent)
    missing=decision['issues']==['unobserved_absences']
    if evidence!=next(r['absence'] for r in comparison['models'] if r['stage']==key):
        raise ValueError('Mismatched extinction evidence')
    targets=([choose_subgroup(parent,{'by_zone':{zone:{'rows_gt5':1}}}) for zone in ('h0l','0k0')]
             +[(gemmi.SpaceGroup('P -1'),gemmi.Op())] if missing else [choose_subgroup(parent,evidence)])
    if not all(targets):
        return None
    work=folder/'matched_settings'
    work.mkdir()
    maps={'parent':fcf_map(paired/'model.fcf',parent)}
    rows=[]
    m=report['metrics']
    original=audit(paired/'model.res',gemmi)['modeled_unit_cell_composition']
    for target,shift in targets:
        if diagnostic:
            ins,basis=instructions(paired,parent,target,shift,riding=True)
            parents=basis['hydrogen_counts']
            labels=basis['site_labels']
            rename={k:k.upper() for k in labels}
        else:
            ins,parents,labels=control_input(base,paired,parent,target,shift,chosen)
            rename=chosen['plan']['rename']
        label='subgroup_'+str(target.number)
        out=work/label
        result=refine(paired if diagnostic else base,out,ins,software,
                      'Same composition, H parentage, observations and weights. Local setting test.')
        if diagnostic:
            verify_weights(out,basis['weights'])
        retry=None
        from convergence_trend import ONLY_REASON
        if (result['flags']==[ONLY_REASON] and result['metrics']['NPD_atoms']==0
                and (not diagnostic or .01<result['metrics']['last_abs_max_shift_esd']<=.5)):
            from disorder_native import update_text
            retry=result
            ins=update_text((out/'model.res').read_text('latin1'),30 if diagnostic else 10,weights=False)
            if diagnostic:
                continuation=records(ins)
                [weight]=[r for r in continuation if r[0].upper()=='WGHT']
                weight[1:]=basis['weights']
                ins='TITL same weight continuation\n'+logical_text(continuation)
            out=work/(label+'_settle')
            result=refine(Path(retry['path']),out,ins,software,'One bounded shift check. Same WGHT and observations.')
            if diagnostic:
                verify_weights(out,basis['weights'])
        refined=audit(out/'model.res',gemmi)
        stats=result['metrics']
        by=children(res_records(out/'model.res'))
        checks=(result['hkl_sha256']==data['sha256'] and result['occupancy_ok']
                and refined['modeled_unit_cell_composition']==original
                and gemmi.find_spacegroup_by_name(refined['space_group'])==target
                and {k:len(v) for k,v in by.items() if v}==parents
                and stats['isotropic_nonH_atoms']==0 and stats['unique']>result['nparams']>0
                and not stats['duplicate_atom_labels'] and not set(result['flags'])-{
                    ONLY_REASON,'Non-positive-definite displacement parameters; do not accept on R1 improvement'}
                and all(isinstance(stats[k],(int,float)) and math.isfinite(stats[k]) for k in
                        ('NPD_atoms','last_abs_max_shift_esd','R1_observed','isotropic_nonH_atoms')))
        stable=checks and not result['flags'] and stats['NPD_atoms']==0 and stats['last_abs_max_shift_esd']<=.01
        rows.append(dict(stage=label,group=target.xhm(),stable=stable,checked=checks,
                         max_distance_A=displacement(paired,out,labels,rename,shift),
                         before_continuation=retry,
                         problems=[] if stable else result['flags'] or ['unstable'],
                         equivalent_fit=abs(stats['R1_observed']-m['R1_observed'])<=.002,
                         path=str(out),metrics=stats,parameters=result['nparams'],sha256=result['model_sha256']))
        maps[label]=fcf_map(out/'model.fcf',target)
    common=intersection(data,maps)
    forecasts=forbidden_fit(dict(stage='parent',absence=evidence),rows,maps,common)
    if diagnostic:
        from absence_followup import trace
        detail=trace(work/'reflections.csv',data,parent,evidence,rows[0],common,maps[rows[0]['stage']])
        return dict(selected_source=None,diagnostic_only=True,local_only=True,controls=rows,
                    common=common,predictions=forecasts,hkl_sha256=data['sha256'],basis=basis,trace=detail,
                    elapsed=round(time.perf_counter()-start,3),space_group_confirmed=False)
    preferred=decide(common,rows,forecasts,evidence['families_gt5'])
    return dict(selected_source=key if preferred else None,local_only=True,pending=decision['issues'][:],
                controls=rows,common=common,predictions=forecasts,hkl_sha256=data['sha256'],
                elapsed=round(time.perf_counter()-start,3),space_group_confirmed=False)

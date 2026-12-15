"""An isolated, provisional same-data comparison when the input has no molecular graph."""
import math
import re
import time
from pathlib import Path
import gemmi
import numpy as np

from audit_occupancy import audit
from chemistry_handoff import short_labels
from crystal_pipeline import checked, identifier, read
from crystal_runtime import records, sha, write_json
from crystal_session import edit_candidate, logical_text
from disorder_native import children
from hypothesis_native import refine, valid, finish
from hypothesis_trials import validate
from pipeline_intake import unlinked
from refinement_gate import assess
from riding_evidence import propose
from structure_diagnostics import res_records


def shortlist(candidates,small_source=None):
    """One numerically stable starting point, never a space-group assignment."""
    viable=[]
    for c in candidates:
        m=c.get('metrics') or {}
        if (m.get('NPD_atoms')==0 and m.get('isotropic_nonH_atoms')==0
                and not m.get('duplicate_atom_labels') and c.get('hydrogen_sites')==0
                and (5 if small_source and c.get('stage')==small_source else 6)<=(c.get('atom_sites') or 0)<=80
                and 0<(m.get('R1_observed') or 1)<.09
                and isinstance(m.get('last_abs_max_shift_esd'),(float,int))
                and 0<=m['last_abs_max_shift_esd']<=.20
                and (c.get('initial_review') or {}).get('sha256')):
            viable.append(c)
    if len(viable)==1:
        return viable[0]


def absence_screen(source,sg):
    """Measured rows only; missing or merged-away zones cannot confirm an extinction."""
    indices=[];sig=[]
    for line in (source/'model.hkl').read_text('latin1').splitlines():
        if not line.strip():
            continue
        hkl=[int(line[i:i+4]) for i in (0,4,8)]
        if hkl==[0,0,0]:
            break
        sigma=float(line[20:28])
        if sigma>0:
            indices.append(hkl)
            sig.append(float(line[12:20])/sigma)
    if not indices or not np.isfinite(sig).all():
        raise ValueError('Unusable observations for absence check')
    h=np.asarray(indices,dtype=np.int32)
    absent=sg.operations().systematic_absences(h)
    z=np.asarray(sig)
    strong=np.flatnonzero(absent & (z>5))
    top=strong[np.argsort(-z[strong])[:6]]
    return dict(measured_absent_rows=int(absent.sum()),above_3sigma=int((absent & (z>3)).sum()),
                above_5sigma=len(strong),examples=[dict(hkl=h[i].tolist(),z=round(float(z[i]),2)) for i in top],
                confirmed_space_group=False)


def h_plan(account,groups,changes,cycles=12):
    model=[dict(a,element=changes.get(a['label'].upper(),a['element'])) for a in account['atoms']]
    names=short_labels(model)
    # The ordinary riding plan also computes UNIT. Replace 43 with a placed H before SHELXL.
    return dict(rename=names,element_changes=changes,cycles=cycles,
                hydrogens=[f"HFIX {43 if info['hfix']==3 else info['hfix']} {names[k]}" for k,info in groups.items()],
                riding_h_counts={names[k]:v['count'] for k,v in groups.items()})


def place_observed(ins,groups,plan,cell):
    targets={plan['rename'][k]:p['peak'] for k,p in groups.items() if p['hfix']==3}
    if not targets:
        return ins
    rows=records(ins)
    htype=next(r[1:].index('H')+1 for r in rows if r[0]=='SFAC')
    out=[]
    for r in rows:
        if r[0]=='HFIX' and r[-1] in targets:
            continue
        out.append(r)
        if r[0] in targets:
            peak=targets[r[0]]
            vec=gemmi.Position(*peak['vector_cart'])*(.88/peak['distance'])
            frac=gemmi.Fractional(*map(float,r[2:5]))+cell.fractionalize(vec)
            out.extend([['AFIX','3'],['HX'+r[0][1:],str(htype),*[f'{x:.7f}' for x in frac],
                         '11.00000','-1.2'],['AFIX','0']])
    return 'TITL Provisional directed N-H trial\n'+logical_text(out)


def ring_variants(out,previous,labels,base_groups,base_changes):
    """Neutral ring N is refined first. Look for N-H in its own difference map."""
    changes=dict(base_changes,**{n:'N' for n in labels})
    neutral={k:v for k,v in base_groups.items() if k not in labels}
    if previous is None:
        return ('ring_N',neutral,changes)
    if not previous.get('hydrogen') or not previous.get('occupancy_ok') or previous.get('flags'):
        return None
    directory=out/'ring_N'
    probes=propose(directory,audit(directory/'model.res',gemmi))['groups']
    for n in labels:
        p=probes.get(previous['plan']['rename'][n])
        if p and p['element']=='N' and p['peak'] and p['peak']['height']>=.4:
            neutral[n]=dict(p,peak_source='ring_N')
    if any(n in neutral for n in labels):
        return ('ring_NH',neutral,changes)


def common_weight(out,trials):
    """Only for a pair of near-converged H variants. Never compare wR2 across weights."""
    from convergence_trend import ONLY_REASON
    if [t['name'] for t in trials]!=['carbon','donors']:
        return None
    for t in trials:
        m=t.get('metrics') or {}
        if (not t.get('hydrogen') or not t.get('occupancy_ok') or t.get('flags')!=[ONLY_REASON]
                or m.get('NPD_atoms')!=0 or not .01<m['last_abs_max_shift_esd']<=.10):
            return None
    text=(out/'donors/model.res').read_text('latin1').partition('\nEND')[2]
    weights=re.findall(r'(?mi)^WGHT[ \t]+(.+)$',text)
    if len(weights)!=1:
        return None
    tokens=weights[0].split()
    if len(tokens)!=2 or not (0<=float(tokens[0])<=.2 and 0<=float(tokens[1])<=10):
        return None
    return ' '.join(tokens)


def peak_vector(cell,peak,operation=None):
    """Put a difference vector in the parent's saved Cartesian frame, without translation."""
    v=peak['vector_cart']
    if not operation:
        return v
    op=gemmi.Op(operation)
    f=cell.fractionalize(gemmi.Position(*v))
    xyz=op.apply_to_xyz(list(f))
    origin=op.apply_to_xyz([0,0,0])
    return list(cell.orthogonalize(gemmi.Fractional(*[a-b for a,b in zip(xyz,origin)])))


def verify_h(directory,plan,original,groups,operations=None):
    """Check by parent label after relabelling, including attached H position and site population."""
    by=children(res_records(directory/'model.res'))
    st=gemmi.read_small_structure(str(directory/'model.cif'))
    atoms={s.label.upper():s for s in st.sites}
    counts=plan['riding_h_counts']
    if ({n:len(seq) for n,seq in by.items() if seq}!=counts
        or set(by)!=set(plan['rename'].values()) or len(atoms)!=len(by)+sum(counts.values())):
        raise ValueError('Unexpected atom inventory or hydrogen parentage')
    evidence={}
    for a in original['atoms']:
        k=a['label'].upper()
        name=plan['rename'][k]
        operation=(operations or {}).get(name)
        site=atoms[name]
        target=plan['element_changes'].get(k,a['element'])
        if site.element.name.upper()!=target.upper() or not abs(site.occ-1)<.001 or not site.u_iso>0:
            raise ValueError('Unexpected element/occupancy or displacement: '+k)
        vectors=[]
        for h in by[name]:
            child=atoms[h['label'].upper()]
            delta=st.cell.orthogonalize(child.fract-site.fract)
            vectors.append([delta.x,delta.y,delta.z])
            if (child.element.name!='H' or not abs(child.occ-site.occ)<.001
                    or not .72<delta.length()<1.15 or not child.u_iso>0):
                raise ValueError('Unresolved H geometry at '+k)
            peak=groups[k].get('peak')
            if peak:
                err=math.dist([delta.x,delta.y,delta.z],peak_vector(st.cell,peak,operation))
                evidence[k]=dict(parent=name,peak=peak['id'],residual_distance=round(err,3))
                if err>.43:
                    raise ValueError('Donor H not aligned with difference peak at '+k)
        extra=groups.get(k,{}).get('supporting',[])
        if extra:
            from itertools import permutations
            if len(extra)!=len(vectors) or not any(
                  all(math.dist(v,peak_vector(st.cell,p,operation))<.45 for v,p in zip(order,extra))
                for order in permutations(vectors)):
                raise ValueError('Riding H deviates from supporting peaks at '+k)
    return dict(count=sum(counts.values()),donors=evidence)


def trial(root,ps,c,out,report,updates):
    from assembled_model import prepare
    software=checked(root,ps)
    source=unlinked(root/'session/stages'/identifier(c['stage']))
    review=unlinked(source/'initial_review.json')
    if sha(review)!=c['initial_review']['sha256']:
        raise ValueError('Initial review changed')
    files={unlinked(source/('model.'+ext)):sha(unlinked(source/('model.'+ext))) for ext in ['res','hkl','lst','cif','ins','fcf']}
    hashes=read(review)['source_hashes']
    if (any(hashes['model.'+e]!=files[source/('model.'+e)] for e in ('res','lst','cif'))
            or files[source/'model.hkl']!=ps['intake']['inputs']['hkl']['sha256']):
        raise ValueError('Mismatched source or derived reflection list')
    text=(source/'model.res').read_text('latin1')
    rows=records(text)
    if ([r[1:] for r in rows if r[0].upper()=='HKLF']!=[['4']]
        or any(r[0].upper() in {'TWIN','BASF','ABIN','OMIT','AFIX','HFIX','RESI','PART','FRAG','SHEL','SWAT'} for r in rows)):
        raise ValueError('Only plain, unsplit HKLF 4 controls are eligible')
    account=audit(source/'model.res',gemmi)
    if account['unit_discrepancies'] or account['overlapping_orbit_groups']:
        raise ValueError('Check original UNIT and orbits first')
    structure=gemmi.read_small_structure(str(source/'model.cif'))
    sg=structure.spacegroup
    if sg is None or sg!=gemmi.find_spacegroup_by_name(c['space_group']):
        raise ValueError('Space group setting needs review')
    absence=report['absence_screen']=absence_screen(source,sg)
    if absence['above_5sigma']:
        report['symmetry_warning']='Observed systematic absence violations. Trial confined to this setting. Check zones, merging and competing groups before adoption.'
    proposal=report['proposal']=propose(source,account)
    groups=proposal['groups']
    if not any(v['element']=='C' for v in groups.values()):
        raise ValueError('No supported carbon hydrogen geometry')
    extended={k:v for k,v in groups.items() if v.get('extension')}
    carbon={k:v for k,v in groups.items() if not v['peak'] and k not in extended}
    base={k:v for k,v in groups.items() if k not in extended}
    variants=[('carbon',carbon,{})]
    if len(carbon)!=len(base):
        variants.append(('donors',base,{}))
    if not carbon:
        variants=[('supported',groups,{})]
    alt=proposal.get('oxygen_contrast')
    if alt and 'O' in ps['intake']['elements']:
        variants.append(('oxygen',base,{alt['label']:'O'}))
    report['control']=dict(path=str(source),metrics=c['metrics'],hashes={p.name:h for p,h in files.items()})
    keys=[r['site'] for r in proposal['ring_contrasts']] if 'N' in ps['intake']['elements'] else []
    if not 1<=len(keys)<=2:
        keys=[]
    current=None
    def comparisons():
        yield from variants
        if extended and carbon and not alt:
            start=current['groups'] if current else base
            yield 'supported',dict(start,**extended),{}
        if current is None and updates:
            weight=common_weight(out,report['trials'])
            if weight:
                report['common_weight']=weight
                for name,sites,changes in variants:
                    yield 'shared_'+name,sites,changes
        if keys and current and 'common_weight' not in report:
            start=current
            yield ring_variants(out,None,keys,start['groups'],start['plan']['element_changes'])
            other=ring_variants(out,report['trials'][-1],keys,start['groups'],start['plan']['element_changes'])
            if other:
                yield other
        elif (current and not alt and not keys and not proposal['metal_contacts']
              and 'common_weight' not in report and len(report['retained_stages'])==1):
            from working_decision import ring_carbon_control
            try:
                option=ring_carbon_control(current,ps['intake']['elements'])
            except (ValueError,RuntimeError,OSError,KeyError,TypeError) as exc:
                report['ring_screen_error']=str(exc)
                return
            if option:
                report['ring_carbon_control']=option
                yield 'ring_C',current['groups'],{option['source']:'C'}
            elif any(n.startswith('N') for n in proposal['unassigned']):
                from donor_competition import option as donor_option, variants as donor_variants
                try:
                    control=donor_option(current,ps['intake']['elements'])
                    if control:
                        report['donor_control']=control
                        yield from donor_variants(current,control,report['trials'])
                except (ValueError,RuntimeError,KeyError,OSError,StopIteration,TypeError) as exc:
                    report['ring_screen_error']=str(exc)
    def fragment_trials():
        yield from comparisons()
        if not current or 'common_weight' in report or report.get('ring_screen_error'):
            return
        species=ps['intake']['elements']
        try:
            if current['name']=='ring_NH' and 'ZN' in {s.upper() for s in species}:
                from component_trials import exchange_plan, exchanges
                control=exchange_plan(current)
                if control:
                    report['proton_controls']=control
                    yield from exchanges(current,control)
            elif (current['name'] in {'carbon','donors','supported'} and not alt and not keys
                    and not proposal['metal_contacts'] and {'N','O'}<=set(species)
                    and sum(a['element']=='O' for a in account['atoms'])>=2):
                from component_trials import nitro_option
                control=nitro_option(current,species)
                if control:
                    report['nitro_control']=control
                    yield 'nitro_N',current['groups'],{control['source']:'N'}
        except (ValueError,KeyError,RuntimeError,OSError,TypeError,StopIteration) as exc:
            report['component_trial_error']=str(exc)
    for name,sites,changes in fragment_trials():
        plan=h_plan(account,sites,changes)
        item=dict(name=name,plan=plan,groups=sites)
        report['trials'].append(item)
        try:
            start=source
            if name.startswith('shared_'):
                from disorder_native import update_text
                start=out/name.removeprefix('shared_')
                ins=update_text((start/'model.res').read_text('latin1'),24,weights=False)
                ins,n=re.subn(r'(?m)^WGHT[ \t]+.*$','WGHT '+report['common_weight'],ins)
                if n!=1:
                    raise ValueError('Shared weight requires exactly one WGHT')
                item['shared_weight']=report['common_weight']
            else:
                ins,_=edit_candidate(root/'session',source/'model.res',plan)
                ins=place_observed(ins,sites,plan,structure.cell)
            row=refine(start,out/name,ins,software,'Same-data unconfirmed riding H comparison: '+name)
            item.update(row)
            item['hydrogen']=verify_h(out/name,plan,account,sites)
            if not valid(row,c['metrics']) or row['metrics']['R1_observed']>c['metrics']['R1_observed']+.001:
                item['held']='Convergence, displacement, reflections or fit require review'
                continue
            if name in ('aryl_NH2','aryl_O') or name.startswith('exchange_'):
                item['comparison_only']=True
                continue
            if name=='nitro_N':
                from component_trials import nitro_support
                if not nitro_support(current,item,report['nitro_control']):
                    item['held']='Insufficient joint support for nitro N'
                    continue
            if name=='aryl_OH':
                from donor_competition import supports_oh, donor_valence
                control=report['donor_control']
                if (not supports_oh(report['trials'],control)
                        or not donor_valence(item,control['source'],ps['intake']['elements'])):
                    item['held']='No consistent support against N and O controls'
                    continue
            if current and (row['metrics']['wR2']>=current['metrics']['wR2'] or
                            row['metrics']['R1_observed']>current['metrics']['R1_observed']+.0003):
                item['held']='No joint support relative to previous variant'
                continue
            if name=='ring_C':
                from working_decision import inspect_cif
                check=inspect_cif(out/name/'model.cif',plan,ps['intake']['elements'])
                if check['issue'] or row['metrics']['R1_observed']>=current['metrics']['R1_observed']:
                    item['held']='Valence or observed R does not support the N to C trial'
                    continue
            current=item
        except (KeyError,ValueError,RuntimeError,OSError) as exc:
            item['held']=str(exc)
    if report.get('common_weight'):
        updates-=1
        if sum('shared_weight' in t and 'hydrogen' in t and valid(t,c['metrics']) for t in report['trials'])!=2:
            raise ValueError('Shared-weight pair is incomplete or not converged')
    if not current:
        raise ValueError('No converged and verified trial')
    report['provisional']=current['name']
    candidate=Path(current['path'])
    if updates:
        try:
            candidate=finish(candidate,out,current['metrics'],software,min(2,updates),report['weight_steps'],None)
        except ValueError as exc:
            report['weight_review']=str(exc)
    candidate,proof=prepare(candidate,out/'assembly','model',software['shelxl'],150,None)
    result=assess(candidate,'model')
    if (result['review_reasons'] or not result['execution_complete']
         or result['metrics']['last_abs_max_shift_esd']>.01
         or result['metrics']['unique']!=c['metrics']['unique']
         or sha(candidate/'model.hkl')!=files[source/'model.hkl']):
        raise ValueError('Control and assembled data, or convergence, need review')
    operations=read(out/'assembly/plan.json')['operations']
    report['hydrogen']=verify_h(candidate,current['plan'],account,current['groups'],operations)
    if current['name']=='aryl_OH':
        report['donor_control']['fragment_checked_after_assembly']=donor_valence(
            dict(current,path=str(candidate)),report['donor_control']['source'],ps['intake']['elements'])
        if not report['donor_control']['fragment_checked_after_assembly']:
            raise ValueError('Assembled O-H fragment needs a new valence review')
    report['assembly_moved']=proof.get('sites_relocated',0)
    report['metrics']=result['metrics']
    report['before']=validate(out/'before',source,ps,software,None,'riding','Unconfirmed hydrogen-free control from initial solution.')
    report['after']=validate(out/'after',candidate,ps,software,None,'riding',
        'Provisional model without an independent chemical graph. Riding H from geometry and selected positive difference peaks. Verify assignments, protonation, charge and symmetry before use.')
    report['open_sites']=open_sites(proposal,current,report['after']['AB'])
    checked(root,ps)
    if any(sha(p)!=h for p,h in files.items()):
        raise ValueError('Source changed during comparison')
    report.update(status='candidate_for_review',source_unchanged=True)


def open_sites(proposal,current,alerts):
    """Explicitly flag possible missing atoms even when the final R1 decreases."""
    unresolved=[(n,current['plan']['rename'][n]) for n in proposal['unassigned']
                if n.startswith('C') and n not in current['plan']['element_changes']]
    unresolved.extend((n,current['plan']['rename'][n]) for n,p in proposal.get('groups',{}).items()
                      if p.get('extension') and p.get('element','C')=='C' and n not in current.get('groups',{})
                      and n not in current['plan']['element_changes'])
    issues=[x['code'] for x in alerts if x['code'] in {'097','213','220','242','315','430','306','420'}]
    nh=[n for n,p in proposal.get('groups',{}).items()
        if p.get('extension')=='amide_NH2' and n not in current.get('groups',{})]
    return dict(carbon_parents=unresolved,site_alerts=issues,partial=bool(unresolved or issues or nh),
                **({'unresolved_amide':nh} if nh else {}))


def compare(root,ps,options,competition=None):
    candidates=ps.get('candidates',[])
    competition=competition or {}
    preferred=competition.get('working_source')
    c=shortlist(candidates,preferred)
    if (not c and not competition and len(candidates)==1 and not options.get('selected_source')
            and ps.get('experimental_metadata_ledger') and {'C','H'}<=set(options.get('elements',[]))):
        from chain_axis_trial import eligible, trial as split_trial
        if eligible(candidates[0]):
            return split_trial(root,ps,candidates[0])
    if not c and preferred:
        c=shortlist([a for a in candidates if a['stage']==preferred],preferred)
    if preferred and c and c['stage']!=preferred:
        return None
    if not c or not ps.get('experimental_metadata_ledger') or options.get('selected_source'):
        return None
    out=root/'first_model_trial'
    out.mkdir(exist_ok=False)
    start=time.perf_counter()
    report=dict(status='needs_review',source=c['stage'],space_group=c['space_group'],
                retained_stages=[dict(stage=x['stage'],group=x['space_group'],metrics=x['metrics']) for x in candidates],
                selection_basis='Only one initial model cleared the numerical trial screen. Symmetry remains unconfirmed.',
                trials=[],weight_steps=[],model_adopted=False,scientific_acceptance=False,official_upload=False)
    if competition:
        report['symmetry_trials']=competition
        if preferred:
            report['selection_basis']='Preferred for local chemistry trials only, after common-index, geometry and convergence screens. Verify the retained alternatives and absence coverage.'
    try:
        trial(root,ps,c,out,report,options['max_weight_updates'])
    except (ValueError,KeyError,RuntimeError,OSError,TypeError,IndexError) as exc:
        report['reason']=str(exc)
    report['seconds']=round(time.perf_counter()-start,3)
    path=out/'comparison.json'
    write_json(path,report)
    summary={k:report.get(k) for k in ('status','source','space_group','reason','seconds','hydrogen','metrics','symmetry_warning','absence_screen')}
    if report['status']=='candidate_for_review':
        summary.update(variant=report['provisional'],open_sites=report['open_sites'],local_counts=report['after']['counts'],
                       alerts=[a['code']+a['level'] for a in report['after']['AB']])
    return dict(summary,record=str(path),sha256=sha(path),
                candidate=report['after']['paired'] if report['status']=='candidate_for_review' else None)

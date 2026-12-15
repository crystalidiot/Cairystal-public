"""Bounded checks on the assembled trial. Never a signature for final delivery."""
from collections import Counter
from pathlib import Path
import math
import time

from crystal_runtime import sha, write_json


# Internal triage, not formal bond orders or an experimental charge determination.
PI_LIMIT = {'CC':1.46, 'CN':1.43, 'CO':1.31, 'NN':1.39, 'NO':1.30}
VALENCE = {'C':4, 'N':3, 'O':2, 'F':1, 'Cl':1, 'Br':1, 'I':1}
METADATA = {'183','184','185','197','198','699'}


def valence(elements, hydrogens, bonds, budget=512, *, fixed=None, total_charge=0):
    """Ask whether ONE consistent simple valence pattern exists, including ring closure."""
    # Do not choose between resonance forms or invent a missing hydrogen.
    degree=Counter(hydrogens)
    adjacent={k:set() for k in elements}
    pi={k:set() for k in elements}
    for a,b,d in bonds:
        if a==b or a in adjacent[b] or not math.isfinite(d) or d<1.12:
            return dict(issue='contact',sites=[a,b])
        degree[a]+=1
        degree[b]+=1
        adjacent[a].add(b)
        adjacent[b].add(a)
        pair=''.join(sorted([elements[a],elements[b]]))
        if d<=PI_LIMIT.get(pair,0):
            pi[a].add(b)
            pi[b].add(a)
    if not elements or set(elements.values())-VALENCE.keys() or hydrogens.keys()-elements.keys():
        return dict(issue='chemistry_scope')
    charge=dict(fixed or {})
    if any(k not in elements or (elements[k],v) not in {('N',1),('O',-1)} for k,v in charge.items()):
        return dict(issue='charge_scope')
    unsaturated=set()
    for k,el in elements.items():
        if el=='N' and degree[k]==4 and not hydrogens.get(k) and all(elements[j]=='C' for j in adjacent[k]):
            charge[k]=1
        elif el in ('Cl','Br','I') and degree[k]==0:
            charge[k]=-1
        need=VALENCE[el]+charge.get(k,0)-degree[k]
        if need not in (0,1) or (need and not pi[k]):
            return dict(issue='valence',sites=[k],degree=degree[k])
        if need:
            unsaturated.add(k)
    if sum(charge.values())!=total_charge:
        return dict(issue='charge',formal_charge=charge)
    # Separated organic molecules need a host/guest or repeat check.
    seen=set()
    components=0
    for k,el in elements.items():
        if k in seen or charge.get(k)==-1:
            continue
        components+=1
        todo=[k]
        while todo:
            n=todo.pop()
            if n not in seen:
                seen.add(n)
                todo.extend(adjacent[n]-seen)
    if components!=1:
        return dict(issue='components',count=components)
    visits=0
    def match(rest):
        nonlocal visits
        visits+=1
        if visits>budget:
            raise OverflowError
        if not rest:
            return []
        a=min(rest,key=lambda v:(len(pi[v]&rest),v))
        for b in sorted(pi[a]&rest):
            pairs=match(rest-{a,b})
            if pairs is not None:
                return [(a,b)]+pairs
        return None
    try:
        witness=match(unsaturated)
    except OverflowError:
        return dict(issue='comparison_budget')
    if witness is None:
        return dict(issue='valence',sites=sorted(unsaturated))
    return dict(issue=None,formal_charge=charge,one_possible_pi_matching=witness,
                degree=dict(degree),search_nodes=visits)


def inspect_cif(path, plan, species):
    """Rebuild connectivity from final coordinates, independently of the H proposal."""
    import gemmi
    from structure_diagnostics import nearest_images
    block=gemmi.cif.read_file(str(path)).sole_block()
    st=gemmi.read_small_structure(str(path))
    ops=st.spacegroup.operations()
    sites={s.label.upper():s for s in st.sites}
    counts=Counter(s.element.name for s in sites.values())
    if (len(sites)!=len(st.sites) or set(counts)-set(species) or set(counts)-VALENCE.keys()-{'H'}
            or any(not abs(s.occ-1)<1e-4 or not s.u_iso>0 for s in sites.values())):
        return dict(issue='chemistry_scope',inventory=dict(counts))
    heavy={k:x for k,x in sites.items() if x.element.name!='H'}
    elements={k:x.element.name for k,x in heavy.items()}
    bonds=[]
    h=Counter()
    for name,x in heavy.items():
        f=list(x.fract)
        if st.cell.is_special_position(x.fract,.25):
            return dict(issue='special_position',sites=[name])
        for other,y in sites.items():
            if other in heavy and other<name:
                continue
            cut=x.element.covalent_r+y.element.covalent_r+.25 if other in heavy else 1.16
            for hit in nearest_images(st.cell,ops,f,list(y.fract),cut):
                if hit['symmetry']!='x,y,z' or any(hit['translation']):
                    return dict(issue='symmetry_contact',sites=[name,other])
                d=hit['distance']
                if other in heavy:
                    bonds.append((name,other,d))
                else:
                    h[name]+=1
    if h!=Counter(plan['riding_h_counts']) or sum(h.values())!=counts['H']:
        return dict(issue='parentage',counts=dict(h))
    check=valence(elements,h,bonds)
    check.update(inventory=dict(counts),bonds=bonds,hydrogens=dict(h))
    peaks=[gemmi.cif.as_number(block.find_value('_refine_diff_density_'+k)) for k in ('min','max')]
    check['density']=[x if math.isfinite(x) else None for x in peaks]
    if not check['issue'] and not (-1<=peaks[0]<=0<=peaks[1]<=1):
        check['issue']='residual'
    return check


def ring_carbon_control(current, species):
    """Only a unique valence repair at a substituted six-ring junction can get one N→C trial."""
    import gemmi
    if current['plan']['element_changes'] or not {'N','C'}<=set(species):
        return None
    path=Path(current['path'])/'model.cif'
    data=inspect_cif(path,current['plan'],species)
    if data['issue']!='valence' or not data.get('bonds'):
        return None
    st=gemmi.read_small_structure(str(path))
    atoms={x.label.upper():x for x in st.sites if x.element.name!='H'}
    elements={k:x.element.name for k,x in atoms.items()}
    if Counter(elements.values())['N']<2:
        return None
    edges={k:{} for k in elements}
    for a,b,d in data['bonds']:
        edges[a][b]=edges[b][a]=d
    def ring(path):
        k=path[-1]
        if len(path)==6:
            return 1.31<=edges[k].get(path[0],0)<=1.45
        return any(ring(path+[n]) for n,d in edges[k].items()
                   if n not in path and elements[n]=='C' and 1.31<=d<=1.45)
    choices=[]
    for orig,k in current['plan']['rename'].items():
        nn=edges[k]
        if (elements[k]!='N' or len(nn)!=3 or data['hydrogens'].get(k)
                or not all(elements[j]=='C' for j in nn) or not ring([k])):
            continue
        a,b,c=sorted(nn.values())
        if not (1.36<=a<=b<=1.45 and 1.45<c<=1.56):
            continue
        ratio=atoms[k].u_iso/(sum(atoms[j].u_iso for j in nn)/3)
        if ratio<1.12:
            continue
        possible=valence(dict(elements,**{k:'C'}),data['hydrogens'],data['bonds'])
        if possible['issue'] is None:
            choices.append(dict(source=orig,previous_label=k,distances=[a,b,c],
                                relative_U=round(ratio,3),control=current['name']))
    return choices[0] if len(choices)==1 else None


def symmetry_check(screen, hkl, sg_name):
    """A single flagged row triggers one raw-data recheck. No exclusions or SG changes."""
    n=screen['above_5sigma']
    if n==0:
        return dict(scope='no_strong_rows',rows=n)
    if n!=1 or len(screen['examples'])!=1:
        return dict(scope='review',rows=n)
    import gemmi
    import statistics
    ops=gemmi.find_spacegroup_by_name(sg_name).operations()
    target=screen['examples'][0]['hkl']
    equiv={tuple(op.apply_to_hkl(target)) for op in ops}
    equiv|={tuple(-x for x in t) for t in equiv}
    allowed=[]
    repeated=[]
    for line in hkl.read_text('latin1').splitlines():
        if not line.strip():
            continue
        idx=tuple(int(line[i:i+4]) for i in (0,4,8))
        if idx==(0,0,0):
            break
        I,sig=float(line[12:20]),float(line[20:28])
        if sig<=0:
            continue
        if idx in equiv:
            repeated.append((I,sig))
        elif I>0 and not ops.is_systematically_absent(idx):
            allowed.append(I)
    median=statistics.median(allowed) if allowed else None
    # This screen only controls preparation of a local preview. A weak row is still a violation.
    weak=(len(repeated)==1 and len(allowed)>=100 and ops.is_systematically_absent(target)
          and 5<repeated[0][0]/repeated[0][1]<8
          and 0<repeated[0][0]<.1*median)
    return dict(scope='isolated_warning' if weak else 'review',rows=n,hkl=target,
                observations=repeated,median_positive_allowed=median)


def classify_alerts(after):
    alerts=after['AB']
    if (any(a['level'] not in ('A','B') for a in alerts) or
            any(after['counts'][level]!=sum(a['level']==level for a in alerts) for level in ('A','B'))):
        raise ValueError('Inconsistent PLATON evidence')
    missing={a['code'] for a in alerts if a['type']==1 and a['code'] in METADATA}
    if {'197','198'}<=missing:
        missing.add('196')
    return [a['code']+a['level'] for a in alerts if a['code'] not in missing or a['type']!=1]


def assess(report, sources, species, competition=None):
    """Automatically resolve only the local modelling step. Record every pending question."""
    after=report['after']
    folder=Path(after['paired'])
    cif=folder/'model.cif'
    hkl=folder/'model.hkl'
    if (not report['source_unchanged'] or sha(cif)!=after['cif_sha256'] or
            sha(hkl)!=report['control']['hashes']['model.hkl']):
        raise ValueError('Working model or observations changed')
    issues=[]
    symmetry=symmetry_check(report['absence_screen'],hkl,report['space_group'])
    competition=competition or {}
    preference=competition.get('working_source')
    trusted=(preference==report['source'] and competition.get('status') in
             {'working_preference','missing_absence_coverage'}
             and {s['stage'] for s in sources}=={m['stage'] for m in competition.get('models',[])}
             and {s['stage'] for s in sources}=={m['stage'] for m in report['retained_stages']})
    if trusted:
        sources=[s for s in sources if s['stage']==preference]
        if competition['status']=='missing_absence_coverage':
            issues.append('unobserved_absences')
    if (len(sources)!=1 or (len(report['retained_stages'])!=1 and not trusted) or
            sources[0]['stage']!=report['source'] or sources[0]['space_group']!=report['space_group']):
        issues.append('competing_models')
    if competition and not trusted and len(report['retained_stages'])==1:
        issues.append('symmetry')
    if any(s.get('status')!='screened_requires_chemical_review' or s.get('finding_count')!=0 for s in sources):
        issues.append('initial_findings')
    if any((s.get('repeated_host') or {}).get('status')=='review_before_guest' for s in sources):
        issues.append('repeated_host')
    if symmetry['scope']=='review' and 'symmetry' not in issues:
        issues.append('symmetry')
    if report['open_sites']['partial']:
        issues.append('open_sites')
    other=classify_alerts(after)
    if other:
        issues.append('other_AB')
    m=report['metrics']
    if (report.get('weight_review') or not 0<m['R1_observed']<.06 or not 0<m['wR2']<.18
            or not .8<=m['GooF']<=1.25 or not 0<=m['last_abs_max_shift_esd']<=.01
            or m['NPD_atoms']!=0 or m['isotropic_nonH_atoms']!=0
            or m['unique']!=report['control']['metrics']['unique']):
        issues.append('refinement')
    proposal=report['proposal']
    if (proposal['metal_contacts'] or proposal['oxygen_contrast'] or proposal['ring_contrasts']
            or report.get('ring_screen_error') or report.get('ring_carbon_control')):
        issues.append('element_or_metal')
    if any(v!='no unambiguous riding proposal' for v in proposal['unassigned'].values()):
        issues.append('special_or_ambiguous')
    if proposal.get('inversion_bridges'):
        issues.append('inversion_bridge_review')
    [chosen]=[x for x in report['trials'] if x['name']==report['provisional']]
    if chosen.get('held') or chosen['plan']['element_changes'] or any(
            site not in chosen['groups'] and p.get('peak') for site,p in proposal['groups'].items()):
        issues.append('assignment')
    if any(d['residual_distance']>.30 for d in report['hydrogen']['donors'].values()):
        issues.append('donor')
    chemistry=inspect_cif(cif,chosen['plan'],species)
    if chemistry['issue']:
        issues.append(chemistry['issue'])
    return dict(issues=issues,chemistry=chemistry,symmetry=symmetry,non_metadata_AB=other,
                cif_sha256=sha(cif),scientific_acceptance=False,official_upload=False,
                space_group_confirmed=False,model_adopted=False)


def evaluate(folder,report,sources,options,competition=None):
    """Execute at most once before the checkpoint is sealed. No official submission here."""
    start=time.perf_counter()
    decision=assess(report,sources,options['elements'],competition)
    from component_decision import revisit
    try:
        revisit(decision,report,sources,competition)
    except (ValueError,OSError,KeyError,RuntimeError,TypeError,StopIteration) as exc:
        decision['fragment_error']=str(exc)
        decision['issues'].append('fragment_review')
    if competition:
        decision['symmetry_trials']=competition
        if ('symmetry' in decision['issues'] or decision['issues']==['unobserved_absences']) and competition.get('status') in (
                'missing_absence_coverage','conflicting_absences','competing_stable'):
            from conditional_setting import screen
            from crystal_pipeline import checked,read
            root=folder.parent
            software=checked(root,read(root/'pipeline.json'))
            try:
                result=screen(folder,report,decision,competition,software)
            except (ValueError,RuntimeError,OSError,KeyError,TypeError,StopIteration) as exc:
                # Preserve the parent and every open question if the optional comparison fails.
                decision['setting_error']=str(exc)[:300]
                result=None
            if result:
                decision['matched_settings']=result
                if result.get('diagnostic_only'):
                    detail=result['trace']
                    decision['absence_check']={k:detail[k] for k in
                        ('group','outcome','families','repeated','above5','covered','still_gt5')}
                elif result['selected_source']==report['source']:
                    decision['pending_review']=decision['issues']
                    decision['issues']=[]
    if any(code[:3] in {'919','934'} for code in decision['non_metadata_AB']):
        from reflection_audit import audit
        decision['reflection_audit']=audit(Path(report['after']['paired']),'model')
    if not decision['issues']:
        from bilingual_report import build_reports
        work=folder/'provisional_tables'
        work.mkdir()
        cif=Path(report['after']['paired'])/'model.cif'
        t=time.perf_counter()
        tables=build_reports(cif,None,None,work,None)
        if tables['cif_sha256']!=decision['cif_sha256']:
            raise ValueError('Tables and evidence refer to different CIFs')
        decision.update(tables=tables,table_seconds=round(time.perf_counter()-t,3))
    path=folder/'decision.json'
    decision.update(seconds=round(time.perf_counter()-start,3),record=str(path))
    write_json(path,decision)
    return dict(record=str(path),sha256=sha(path),issues=decision['issues'],
                symmetry=decision['symmetry']['scope'],other_AB=decision['non_metadata_AB'],
                pending_review=decision.get('pending_review',[]),
                local_source=decision.get('local_source') or decision.get('matched_settings',{}).get('selected_source'),
                proton_supported=decision.get('proton_controls',{}).get('supported'),
                low_angle_gap=(decision.get('low_angle_evidence') or {}).get('count'),
                fragment_check=fragment_brief(decision),absence_check=decision.get('absence_check'),
                setting_error=decision.get('setting_error'),
                weighted_gt10=decision.get('reflection_audit',{}).get('weighted_gt10_count'),
                variants=len(report['trials']),
                changes=next(t['plan']['element_changes'] for t in report['trials'] if t['name']==report['provisional']),
                sites=decision['chemistry'].get('sites',[])[:5],
                tables={k:v['path'] for k,v in decision.get('tables',{}).get('outputs',{}).items()},
                seconds=decision['seconds'])


def route(probe,options):
    """One action, ordered by scientific dependency. Local drafts confer no external approval."""
    d=probe.get('decision') or {}
    issues=d.get('issues',[])
    if not d or d.get('error') or 'issues' not in d or not probe.get('candidate'):
        return 'inspect_trial'
    if probe.get('kind')=='chain_axes':
        return 'review_chain_split' if d.get('split_check') and 'partial_chain' in issues else 'inspect_trial'
    if 'competing_models' in issues or 'symmetry' in issues:
        detail=d.get('absence_check') or {}
        if d.get('setting_error') or detail.get('outcome') in ('invalid_control','incomplete_coverage'):
            return 'inspect_setting_control'
        if detail.get('outcome')=='unstable_control':
            return 'inspect_unstable_subgroup'
        if detail.get('outcome')=='check_frames':
            return 'check_raw_frames'
        if detail.get('outcome')=='compare_settings':
            return 'compare_stable_settings'
        status=(probe.get('symmetry_trials') or {}).get('status')
        if status=='competing_stable':
            return 'compare_stable_settings'
        if status=='conflicting_absences':
            return 'inspect_absence_families'
        return 'compare_symmetry'
    if 'unobserved_absences' in issues:
        return 'check_absence_coverage'
    if 'repeated_host' in issues:
        return 'check_repeated_host'
    if 'open_sites' in issues:
        return 'check_open_sites'
    if any(v in issues for v in ('assignment','valence','charge','chemistry_scope','element_or_metal')):
        return 'check_assignment'
    if issues:
        return 'inspect_evidence'
    pending=d.get('pending_review')
    if pending:
        salt=pending in (['salt_charge_and_protons'],['salt_charge_and_protons','low_angle_gap'])
        if salt and (not d.get('proton_supported') or (
                'low_angle_gap' in pending and (not d.get('low_angle_gap') or d.get('other_AB')!=['910B']))
                or ('low_angle_gap' not in pending and d.get('other_AB'))):
            return 'inspect_trial'
        if ((not salt and pending not in (['unobserved_absences'],['symmetry'])) or not d.get('local_source')
                or d['local_source']!=probe.get('source')
                or d.get('symmetry')!=('review' if pending==['symmetry'] else 'no_strong_rows')):
            return 'inspect_trial'
    if (set(d.get('tables',{}))!={'zh','en'} or not d.get('sha256')
            or not pending and d.get('symmetry') not in {'no_strong_rows','isolated_warning'}):
        return 'inspect_trial'
    if options.get('deliver') is not False:
        return 'review_before_delivery'
    return 'working_model_ready'


GUIDANCE={
    'review_chain_split':'已对照单位置与互补分支。氢未补全，核对两支的键级、短接触和占有率，不能直接交付。',
    'inspect_setting_control':'同组成降对称对照不完整，保留原模型，查看 decision.json。',
    'inspect_unstable_subgroup':'同组成降对称模型不稳定。保留原模型，核对原始帧和对称性。',
    'check_raw_frames':'降对称后全部强违例仍偏离超过 5σ。按清单检查原始帧和积分。',
    'compare_stable_settings':'多个空间群模型可收敛。复核共同反射拟合、禁戒反射和结构差异。',
    'inspect_absence_families':'稳定模型仍有消光违例。按等价反射组核对原始强度和测量条件。',
    'check_absence_coverage':'已做本地试算。缺少禁戒区观测，不能据此确认空间群。',
    'compare_symmetry':'先对照消光、原始强度和候选空间群。',
    'check_repeated_host':'先核对重复主体的元素、连接和氢数。',
    'check_open_sites':'先检查未闭合位点、差值峰和相关警告。',
    'check_assignment':'核对元素备选、价态和电荷，再检查氢位置。',
    'inspect_evidence':'按疑点核对精修、差值峰和本地警告。',
    'inspect_trial':'查看本次试算的失败步骤，保留已有模型。',
    'review_before_delivery':'已有工作模型和表格草稿。交付前复核对称性和化学证据。',
    'working_model_ready':'本地工作模型和表格草稿已生成，尚未确认结构或提交官网。'}


def review_note(probe):
    pending=(probe.get('decision') or {}).get('pending_review',[])
    if 'salt_charge_and_protons' in pending:
        text='按 Zn(II) 和四卤配位试算，需核实电荷和质子化。'
        if 'low_angle_gap' in pending:
            text+='原始 HKL 缺少 '+str(probe['decision']['low_angle_gap'])+' 个低角独立指标，保留 910 B。'
        return text
    if 'unobserved_absences' in pending:
        return 'HKL 缺少禁戒区记录，使用前需核实空间群。'
    if 'symmetry' in pending:
        return '保留弱消光违例，使用前需检查原始帧和空间群。'
    return ''


def fragment_brief(decision):
    parts=decision.get('fragments') or {}
    if not parts.get('all_fragments_close'):
        return None
    if parts.get('zinc'):
        return dict(Zn_II_assumed=True,proton_trials=len(decision.get('proton_controls',{}).get('alternatives',[])))
    if parts.get('copper'):
        return dict(Cu_II_assumed=True,bridges=len(parts['copper']['bridges']),
                    cell_charge=parts['copper']['cell_balance'])
    return dict(components=len(parts['components']),matched_pairs=len(parts['equivalent_pairs']),
                nitro_candidates=[x['center'] for x in parts['nitro']])


def short_view(root,result,probe):
    """Relative paths use the run root; the full comparison stays in the sealed checkpoint."""
    d=probe.get('decision') or {}
    trial=probe.get('candidate')
    action=probe['route']
    view=dict(case_id=result['specimen']['case_id'],status=result['status'],
              next=action,note=GUIDANCE[action],official_counts=None,result=str(root/'result.json'),
              local_AB=probe.get('local_counts'),alerts=probe.get('alerts'),
              space_group=probe.get('space_group'),R1=(probe.get('metrics') or {}).get('R1_observed'),
              H=(probe.get('hydrogen') or {}).get('count'),
              above_5sigma=(probe.get('absence_screen') or {}).get('above_5sigma'))
    if trial:
        view['candidate']='pipeline/first_model_trial/after/paired'
    if d.get('record'):
        view['evidence']='pipeline/first_model_trial/decision.json'
    if d.get('tables'):
        view['drafts']='pipeline/first_model_trial/provisional_tables'
    for key in ('issues','changes','sites','weighted_gt10','symmetry','other_AB','fragment_check','absence_check','setting_error','split_check'):
        if d.get(key) or (key=='weighted_gt10' and d.get(key)==0):
            view[key]=d[key]
    if (probe.get('open_sites') or {}).get('carbon_parents'):
        view['open_C']=probe['open_sites']['carbon_parents'][:5]
    if d.get('error') or probe.get('reason'):
        view['error']=(d.get('error') or probe['reason'])[:240]
    if result.get('handoff'):
        view['handoff']='handoff.json'
    if d.get('symmetry')=='isolated_warning':
        view['note']+='保留单条消光违例，使用前核实空间群。'
    if d.get('pending_review'):
        view['pending_review']=d['pending_review']
        view['local_source']=d['local_source']
        view['note']+=review_note(probe)
    return view

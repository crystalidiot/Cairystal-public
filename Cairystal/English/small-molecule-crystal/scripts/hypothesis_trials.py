"""Bounded comparisons for two unresolved patterns. Never adopt, upload or change raw data."""
import re
import shutil
import time

import gemmi

from crystal_runtime import local_validation, sha, write_json
from hypothesis_native import finish, geometry, scalar


def route(result):
    if result.get('status')!='needs_review' or not result.get('effective_graph_sha256'):
        return None
    detail=result.get('assignment_review') or {}
    trials=result['trials']
    if not trials or any(not t.get('execution_complete') or t.get('disposition') for t in trials):
        return None
    if 2<=len(trials)<=4 and 2<=detail.get('site_count',0)<=6 and all(
            t.get('screening')=='common_fit_review' for t in trials):
        return 'axis_exchange'
    if len(trials)==1 and trials[0].get('combined_H'):
        hole=detail.get('hole') or {}
        name=hole.get('nearest')
        if (name and name in detail.get('split_hints',[]) and
                (detail.get('parameter') or '').split()[-1:]==[name] and
                hole.get('distance_A',999)<.85 and hole.get('e_A3',0)<-.45):
            return 'peer_fragment'
    return None


def measured_hand(block,source):
    """Restricted to chiral fragments with two consistent precise native determinations."""
    token=block.find_value('_refine_ls_abs_structure_Flack') or ''
    text=(source/'model.lst').read_text('latin1')
    classic=re.search(r'Flack x =\s*([-+.\d]+\(\d+\)) by classical fit',text)
    if not classic or 'quotients' not in (block.find_value('_refine_ls_abs_structure_details') or ''):
        return None
    group=gemmi.find_spacegroup_by_name(gemmi.cif.as_string(block.find_value('_space_group_name_H-M_alt') or ''))
    if not group or not group.is_sohncke():
        return None
    for item in [token,classic[1]]:
        natural=re.fullmatch(r'([-+]?\d+\.(\d+))\((\d+)\)',item)
        if not natural:
            return None
        value=float(natural[1])
        su=int(natural[3])*10**(-len(natural[2]))
        if not 0<su<.04 or abs(value)>2*su:
            return None
    return dict(quotient=token,classical=classic[1],method='ad')


def validate(folder,source,state,software,graph,kind,description):
    from experiment_metadata_state import synchronize
    from sample_metadata import paired_fields,synchronize as fill
    from scientific_report_rules import moiety
    from crystal_runtime import paired_bundle
    folder.mkdir()
    dest=folder/'paired'
    sync=synchronize(state['experimental_metadata_ledger'],source/'model.cif',source/'model.res',
                     source/'model.hkl',folder/'experimental')
    if sync['conflicts_retained'] or sync['native_refinement_required']:
        raise ValueError('Unresolved experimental metadata conflict')
    dest.mkdir()
    for ext in ['hkl','res','ins','lst','fcf']:
        shutil.copyfile(source/('model.'+ext),dest/('model.'+ext))
    cif=dest/'model.cif'
    shutil.copyfile(sync['output'],cif)
    record=state.get('session_measurement_binding') or {}
    if record:
        fields,binding=paired_fields(state['data_directory'],dest/'model.hkl')
        if not binding or any(record.get(k)!=binding.get(k) for k in ('hkl_sha256','input_sha256','source_sha256')):
            raise ValueError('Same-experiment data changed')
        fill(cif,fields)
    doc=gemmi.cif.read_file(str(cif))
    block=doc.sole_block()
    hand=None
    if kind=='peer_fragment' and block.find_value('_chemical_absolute_configuration') in ('?',None):
        hand=measured_hand(block,source)
        if hand:
            block.set_pair('_chemical_absolute_configuration','ad')
    if graph is not None and block.find_value('_chemical_formula_moiety') in ('?',None):
        block.set_pair('_chemical_formula_moiety',gemmi.cif.quote(moiety(graph)))
    tag='_publ_section_exptl_refinement'
    prior=block.find_value(tag)
    if prior and prior not in ('.','?'):
        description=gemmi.cif.as_string(prior)+'\n'+description
    block.set_pair(tag,gemmi.cif.quote(description))
    doc.write_file(str(cif))
    paired_bundle(dest,'model')
    check=local_validation(software['platon'],dest,folder/'platon','model',120)
    if not check['validation_complete']:
        raise ValueError('Local validation incomplete. Inspect '+str(folder/'platon'))
    return dict(paired=str(dest),absolute_structure=hand,metadata_issues=sync['temperature']['issues'],
        counts=check['validated_counts'],AB=[a for a in check['alerts']['alerts'] if a['level'] in ('A','B')],
        source_sha256=sha(source/'model.res'),cif_sha256=sha(cif))


def run(root,state,folder,graph,result,basis):
    from assembled_model import prepare
    from crystal_pipeline import checked,read,identifier
    from refinement_gate import assess
    from peer_fragment import terminal,check_copy,acceptable
    kind=route(result)
    if not kind or not state.get('experimental_metadata_ledger'):
        return None
    start=time.perf_counter()
    out=folder/'hypotheses'
    out.mkdir()
    report=dict(route=kind,scientific_acceptance=False,model_adopted=False,official_upload=False,
                trials=[],weight_steps=[],status='needs_review')
    try:
        software=checked(root,state)
        stages=root/'session/stages'
        trials=result['trials']
        sources=[stages/identifier(t['stage']) for t in trials]
        fingerprints={p:sha(p) for source in sources for p in source.glob('model.*') if p.is_file()}
        if (len({sha(s/'model.hkl') for s in sources})!=1 or
                sha(folder/'effective_graph.json')!=result['effective_graph_sha256'] or
                sha(folder/'assignment_review.json')!=result['assignment_review']['sha256']):
            raise ValueError('Trial inputs changed')
        opts=dict(state,session_measurement_binding=read(root/'session/session.json')['metadata'].get('diffraction_temperature_source'))
        if kind=='peer_fragment':
            import peer_fragment
            hint=result['assignment_review']['hole']['nearest']
            directory,mapping,split=peer_fragment.compare(sources[0],graph,trials[0],hint,out,software,report)
            description=('Two complementary orientations were tested using rigid rotations of the other independent '
                'fragment as seeds. Matched 1,2 and 1,3 distances were restrained by SADI, with local SIMU. '
                'One population variable was refined. The local residual density needs further review.')
            baseline=sources[0]
        else:
            import axis_exchange
            directory,mapping,split=axis_exchange.compare(stages,graph,trials,
                read(folder/'assignment_review.json'),out,software,report,basis)
            baseline=out/('hydrogen_'+report['assignment'])
            description=('Diagnostic two-domain HKLF 4 fit suggested by residual intensity correlations. '
                'The reciprocal metric is approximate. Full overlap has not been established. Inspect raw frames '
                'and integration before interpreting the BASF scale or using the model for publication.')
        report['fixed_weight']=str(directory)
        report['baseline_model']=str(baseline)
        control=read(directory/'comparison.json')['metrics']
        unit=read(folder/'chemical_graph.json')
        if result.get('composition_trial',{}).get('copies')!=2 or len(unit['atoms'])*2!=len(graph['atoms']):
            raise ValueError('Unverified formula unit expansion')
        chosen=finish(directory,out,control,software,2 if split else 3,report['weight_steps'],unit)
        physical='FVAR' if split else 'BASF'
        parameter=scalar(directory,physical,2 if split else 1)
        chosen,proof=prepare(chosen,out/'assembly','model',software['shelxl'],150,None)
        m=assess(chosen,'model')
        if (m['review_reasons'] or not m['execution_complete'] or m['metrics']['unique']!=control['unique']
                or sha(chosen/'model.hkl')!=sha(sources[0]/'model.hkl')):
            raise ValueError('Assembled model failed the same-data or convergence check')
        report['assembly_moved']=proof.get('sites_relocated',0)
        report['geometry']=geometry(chosen,graph,mapping,split)
        report['fraction']=scalar(chosen,physical,2 if split else 1)
        if abs(report['fraction']['value']-parameter['value'])>.04:
            raise ValueError('Population is unstable after weight updates')
        if split:
            shape=report['final_shape']=check_copy(chosen,*terminal(graph,mapping,hint))
            if not acceptable(shape):
                raise ValueError('Unstable split geometry after assembly')
        else:
            sites=next(t['sites'] for t in read(folder/'assignment_review.json')['trials'] if t['id']==report['assignment'])
            report['ring_check']=axis_exchange.ring_evidence(chosen,sites)
            if not all(a['plausible'] for a in report['ring_check']):
                raise ValueError('Unstable CN assignment after assembly')
        report['metrics']=m['metrics']
        report['before']=validate(out/'before',baseline,opts,software,graph,kind,'Control model before diagnostic comparison.')
        report['after']=validate(out/'after',chosen,opts,software,unit,kind,description)
        checked(root,state)
        if any(sha(p)!=h for p,h in fingerprints.items()):
            raise ValueError('Source changed during comparison')
        report.update(status='candidate_for_review',source_unchanged=True)
    except (ValueError,RuntimeError,KeyError,OSError,TypeError,IndexError) as exc:
        report['reason']=str(exc)
    report['seconds']=round(time.perf_counter()-start,3)
    journal=out/'comparison.json'
    write_json(journal,report)
    return dict(route=kind,status=report['status'],record=str(journal),sha256=sha(journal),
        candidate=(report.get('after') or {}).get('paired') if report['status']=='candidate_for_review' else None,
        seconds=report['seconds'],reason=report.get('reason'),scientific_acceptance=False)

"""Revisit fragment questions on the saved model. Never promotes a final structure."""
from pathlib import Path
import math

from component_trials import low_angle, verify_exchanges
from molecular_parts import analyse


def can_preview_salt(decision,report,parts,competition):
    """Allow only a checked, explicitly conditional salt draft. Leave all warnings in the record."""
    controls=report.get('proton_controls',{})
    if (not parts.get('zinc') or not controls.get('supported') or
            not parts.get('all_fragments_close') or parts['zinc']!=controls['assumptions'] or
            report['provisional']!=controls['control'] or
            competition.get('status')!='working_preference' or competition.get('working_source')!=report['source']
            or decision['symmetry']['scope']!='no_strong_rows' or not report['absence_screen']['measured_absent_rows']):
        return False
    if set(decision['issues'])-{'element_or_metal','assignment','chemistry_scope','donor','other_AB'}:
        return False
    if decision['non_metadata_AB']:
        if (decision['non_metadata_AB']!=['910B'] or not decision.get('low_angle_evidence')
                or decision['low_angle_evidence']['count']>.01*report['metrics']['unique']):
            return False
    donors=report['hydrogen']['donors']
    if set(donors)!=set(controls['donors']) or any(not 0<=d['residual_distance']<.36 for d in donors.values()):
        return False
    chosen=next(r for r in report['trials'] if r['name']==report['provisional'])
    changes=chosen['plan']['element_changes']
    if not changes or set(changes)-set(donors) or set(changes.values())!={'N'}:
        return False
    if any(chosen['groups'][k].get('peak') is None for k in donors):
        return False
    ranges=parts.get('density',[])
    return len(ranges)==2 and -1<=ranges[0]<=0<=ranges[1]<=1


def revisit(decision,report,sources,competition):
    """Keep correspondence findings in the stage that produced them, and rerun on this candidate."""
    issues=decision['issues']
    if report.get('component_trial_error'):
        issues.append('component_trial_error')
    if report.get('nitro_control') and report['provisional']!='nitro_N':
        issues.append('unresolved_oxygen_pair')
    folder=Path(report['after']['paired'])
    if '910B' in decision['non_metadata_AB']:
        alerts=[a for a in report['after']['AB'] if a['code']=='910']
        if len(alerts)==1:
            decision['low_angle_evidence']=low_angle(folder,alerts[0])
    if not set(issues)&{'components','chemistry_scope','repeated_host','inversion_bridge_review','symmetry_contact'} and not (
            report.get('nitro_control') or report.get('proton_controls')):
        return
    chosen=next(r for r in report['trials'] if r['name']==report['provisional'])
    path=folder/'model.cif'
    parts=analyse(path,chosen['plan'])
    decision['fragments']=parts
    if not parts.get('all_fragments_close'):
        return
    from repeated_host import inspect_block
    import gemmi
    block=gemmi.cif.read_file(str(path)).sole_block()
    density=[gemmi.cif.as_number(block.find_value('_refine_diff_density_'+k) or '?') for k in ('min','max')]
    if all(math.isfinite(x) for x in density):
        parts['density']=density
    before=[s['stage'] for s in sources if (s.get('repeated_host') or {}).get('status')=='review_before_guest']
    screen=inspect_block(block) or {}
    parts['initial_host_concerns']=before
    parts['assembled_host_screen']=screen.get('status','no_matching_signature')
    if 'repeated_host' in issues and screen.get('status')!='review_before_guest':
        if before and report['source'] not in before:
            issues.remove('repeated_host')
            parts['host_scope']='other_settings_only'
        elif (screen.get('status')=='consistent_screen' and parts['equivalent_pairs'] and
              report.get('donor_control',{}).get('fragment_checked_after_assembly')):
            # Require a final explicit correspondence for every screened copy.
            families=screen.get('groups') or []
            pairs=parts['equivalent_pairs']
            matched=all(any({frozenset(m),frozenset(m.values())}==
                            {frozenset(x.upper() for x in a),frozenset(x.upper() for x in b)}
                            for m in pairs) for family in families for a,b in zip(family,family[1:]))
            if families and matched:
                issues.remove('repeated_host')
                parts['host_scope']='matched_after_edit'
    if 'components' in issues:
        # Closure alone cannot identify a guest or determine the overall stoichiometry.
        issues[issues.index('components')]='component_identity'
    if report.get('proton_controls'):
        control=dict(report['proton_controls'])
        decision['proton_controls']=control
        control['supported']=verify_exchanges(report['trials'],control)
        if can_preview_salt(decision,dict(report,proton_controls=control),parts,competition or {}):
            decision['pending_review']=['salt_charge_and_protons']
            if decision['non_metadata_AB']:
                decision['pending_review'].append('low_angle_gap')
            decision['reviewed_for_draft_only']=issues[:]
            decision['local_source']=report['source']
            decision['issues']=[]

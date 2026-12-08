"""Defer low-priority C/N/O contrasts, never certify an elemental assignment.

Signed density comes from a zero-cycle native LIST 6 export, not a Q-peak list.
An unsupported/failed diagnostic returns the exhaustive comparison list.
"""
from pathlib import Path
import json, math, shutil, statistics, time

from crystal_runtime import records, run_command, sha, write_json


def settings():
    return json.loads((Path(__file__).parent.parent/'assets/light-atom-screening.json').read_text('utf-8'))


def finite(x):
    return not isinstance(x, bool) and isinstance(x, (int, float)) and math.isfinite(x)


def filter_proposals(proposals, review, density, atom_details, config, forced=()):
    """Pure screening rule. Missing, ambiguous or abnormal evidence retains a site."""
    forced={x.upper() for x in forced}
    by={s['label'].upper():s for s in review.get('sites',[])}
    maps={r['label'].upper():r for r in density.get('regions',[])}
    details={a['label'].upper():a for a in atom_details}
    sigma=density.get('grid_rms');site_decisions={};skippable=set()
    for label in sorted({x.upper() for p in proposals for x in p['element_changes']}):
        s=by.get(label);d=maps.get(label);a=details.get(label);reasons=[]
        ratio=None;cutoff=None
        if label in forced:reasons.append('forced_comparison')
        if not s or not d or not a:reasons.append('missing_local_evidence')
        else:
            reasons+=list(s.get('flags',[]))
            if s.get('alternative_contact_geometry'):
                reasons.append('alternative_neighbors_require_conformer_review')
            if s.get('chemical_context')!='ordinary_or_unclassified':reasons.append('special_chemical_context')
            if a.get('adp_type')!='ANI' or a.get('non_positive_definite') is not False:reasons.append('ADP_not_valid_anisotropic')
            axis=a.get('principal_rms_axis_ratio')
            if not finite(axis) or axis>config['principal_rms_axis_ratio_max']:reasons.append('elongated_or_missing_ADP')
            neighbors=s.get('geometric_contacts',[])
            u=s.get('Ueq');us=[n.get('Ueq') for n in neighbors if n.get('element') in {'C','N','O'} and finite(n.get('Ueq')) and n['Ueq']>0]
            if not finite(u) or u<=0 or not us:reasons.append('missing_comparable_ADP')
            else:
                ratio=u/statistics.median(us)
                if not config['relative_Ueq_min']<=ratio<=config['relative_Ueq_max']:reasons.append('relative_ADP_outside_screen')
            if not neighbors:reasons.append('isolated_identity_unresolved')
            for n in neighbors:
                dist=n.get('distance')
                if not finite(dist) or (n.get('element') in {'C','N','O'} and not 1.12<=dist<=1.65):
                    reasons.append('bond_geometry_requires_review');break
            if any(not finite(v.get('angle_deg')) or v['angle_deg']<70 for v in s.get('contact_angles_not_bond_orders',[])):
                reasons.append('contact_angle_requires_review')
            if not finite(sigma) or not 0<sigma<=config['map_rms_max_e_A3']:reasons.append('map_noise_missing_or_high')
            else:
                cutoff=min(config['density_abs_max_e_A3'],config['density_sigma_multiple']*sigma)
                if not all(finite(d.get(k)) for k in ['density_at_atom','local_max','local_min']):reasons.append('signed_density_missing')
                else:
                    if max(abs(d['local_max']),abs(d['local_min']))>cutoff:reasons.append('local_signed_density_outside_screen')
                    if abs(d['density_at_atom'])>min(cutoff,config['density_atom_abs_max_e_A3']):reasons.append('density_at_atom_outside_screen')
        reasons=list(dict.fromkeys(reasons))
        if not reasons:skippable.add(label)
        site_decisions[label]={'decision':'defer_low_priority_contrasts' if not reasons else 'compare',
            'reasons':reasons or ['ordinary contacts, ADP and signed density pass the provisional screening bounds'],
            'relative_Ueq':ratio,'density_cutoff_e_A3':cutoff,'density':d,
            'chemical_identity_confirmed':False,'protonation_decided':False}
    selected=[];deferred=[]
    for p in proposals:
        # Correlated group hypotheses (e.g. oxoanions) are never suppressed by a one-site check.
        if len(p['element_changes'])==1 and not p['id'].startswith('oxo_') and next(iter(p['element_changes'])).upper() in skippable:
            deferred.append(p)
        else:selected.append(p)
    return selected, {'status':'screened','sites':site_decisions,'deferred_proposals':deferred,
                      'proposed':len(proposals),'scheduled':len(selected),'deferred':len(deferred),
                      'meaning':'Lower priority for this unchanged candidate only; not independent chemical validation.'}


def export_map_input(text):
    """Keep atoms, data, weights and all active scientific controls unchanged."""
    from crystal_session import logical_text
    rows=records(text)
    unsupported={'TWIN','BASF','ABIN','SWAT','EXTI','BLOC','XNPD','EADP','EXYZ','SIMU','DELU','RIGU','ISOR','DFIX','DANG','SADI','SAME','FLAT'}
    if any(r[0].upper() in unsupported or r[0].startswith(('+','@')) for r in rows):
        raise ValueError('Coupled/modified scattering or restrained models retain exhaustive comparison')
    if next(r[1] for r in rows if r[0].upper()=='HKLF')!='4':raise ValueError('LIST6 screening requires ordinary HKLF4')
    output=[]
    for row in rows:
        if row[0].upper() in {'L.S.','CGLS','LIST','ACTA','FMAP','PLAN','ANIS'}:continue
        if row[0].upper()=='HKLF':output += [['L.S.','0'],['LIST','6'],['FMAP','2'],['PLAN','100']]
        output.append(row)
    return 'TITL zero-cycle CNO diagnostic; not a refinement candidate\n'+logical_text(output)


def screen(stage, proposals, allowed, executable, output, forced=()):
    """Calculate exact current evidence once; on failure keep every contrast."""
    import gemmi
    from initial_model_review import review as make_review
    from structure_diagnostics import structure, res_records
    from refinement_gate import assess
    stage=Path(stage);out=Path(output);out.mkdir(parents=True,exist_ok=False)
    begin=time.perf_counter();cfg=settings();hashes={e:sha(stage/('model.'+e)) for e in ['res','cif','hkl']}
    result={'status':'fallback_exhaustive','config':cfg,'source_hashes':hashes,'reads_only_current_stage':True}
    selected=proposals
    try:
        from local_difference_map import calculate
        b,cell,ops,atoms,_=structure(stage/'model.cif',stage/'model.res')
        labels={a['label'].upper() for a in atoms}
        if not set(x.upper() for x in forced)<=labels:raise ValueError('Forced comparison labels absent from current model')
        sg=gemmi.find_spacegroup_by_ops(gemmi.GroupOps(ops))
        if sg is None or not sg.is_centrosymmetric():raise ValueError('Signed-map early exit currently validated for centrosymmetric settings only')
        if any(gemmi.Element(a['element']).atomic_number>18 for a in atoms):raise ValueError('Heavy-atom structures retain exhaustive comparison in this release')
        gate=assess(stage,'model');m=gate['metrics']
        if not gate['execution_complete'] or not finite(m.get('R1_observed')) or m['R1_observed']>cfg['R1_max']:
            raise ValueError('Baseline execution/fit is not ready for early exit')
        shift=m.get('last_abs_max_shift_esd')
        if not finite(shift) or shift>cfg['max_shift_esd'] or m.get('NPD_atoms')!=0:raise ValueError('Baseline convergence/ADP requires comparison')
        wavelength=gemmi.cif.as_number(b.find_value('_diffrn_radiation_wavelength') or '?')
        theta=gemmi.cif.as_number(b.find_value('_diffrn_reflns_theta_max') or '?')
        completeness=gemmi.cif.as_number(b.find_value('_diffrn_measured_fraction_theta_max') or '?')
        if not math.isfinite(wavelength) or not math.isfinite(theta) or not 0<theta<90 or wavelength<=0:raise ValueError('Resolution metadata unavailable')
        dmin=wavelength/(2*math.sin(math.radians(theta)))
        if dmin>cfg['d_min_max_A'] or not math.isfinite(completeness) or completeness<cfg['completeness_min']:raise ValueError('Resolution/completeness insufficient for this shortcut')
        reviewed=make_review(stage,'model',allowed)
        from initial_decisions import occupancy_holds
        if occupancy_holds(reviewed) or any(f['code'] in {'element_outside_input','cif_res_pairing_unresolved','non_positive_ADP'} for f in reviewed['findings']):
            raise ValueError('Pairing/occupancy/element evidence requires review')
        export=out/'list6';export.mkdir()
        (export/'map.ins').write_text(export_map_input((stage/'model.res').read_text('latin1')),'ascii')
        shutil.copy2(stage/'model.hkl',export/'map.hkl')
        command=run_command([str(executable),'map','-t1','-b2000'],export,export/'process.log',60)
        result['map_export_command']=command
        if command['process_state']!='finished' or command['returncode']!=0:
            raise ValueError(f"LIST 6 export {command['process_state']} (exit {command['returncode']}); see {command['log']}")
        if sha(export/'map.hkl')!=hashes['hkl']:raise ValueError('Diagnostic reflections changed')
        original_atoms=res_records(stage/'model.res')['atoms'];exported_atoms=res_records(export/'map.res')['atoms']
        if original_atoms!=exported_atoms:raise ValueError('Zero-cycle export changed model parameters')
        selected_labels=sorted({x.upper() for p in proposals for x in p['element_changes']})
        density=calculate(export/'map.fcf',out/'density',stage/'model.cif',stage/'model.res',selected_labels,radius=cfg['radius_A'],step=cfg['step_A'])
        comparisons=density['SHELXL_peak_comparison']
        within=[abs(p['difference'])<=max(cfg['native_peak_abs_tolerance'],cfg['native_peak_relative_tolerance']*abs(p['SHELXL_peak'])) for p in comparisons]
        underestimated=[p['difference'] < -max(cfg['native_peak_abs_tolerance'],cfg['native_peak_relative_tolerance']*abs(p['SHELXL_peak'])) for p in comparisons]
        if len(comparisons)<3 or sum(within)<.8*len(comparisons) or any(underestimated):
            raise ValueError('Native peak/map scaling agreement not established')
        selected,diagnostic=filter_proposals(proposals,reviewed,density,atoms,cfg,forced)
        result.update(diagnostic,map_record=str(out/'density/map_summary.json'),d_min_A=dmin,completeness=completeness)
        write_json(out/'geometry_review.json',reviewed)
    except (ValueError,RuntimeError,OSError,KeyError,TypeError,ImportError) as exc:
        result.update(status='fallback_exhaustive',reason=str(exc),proposed=len(proposals),scheduled=len(proposals),deferred=0)
        selected=proposals
    finally:
        result.update(seconds=time.perf_counter()-begin,source_unchanged=all(sha(stage/('model.'+e))==h for e,h in hashes.items()))
        if not result['source_unchanged']:raise ValueError('Baseline files changed during screening')
        write_json(out/'screening.json',result)
    return selected,result

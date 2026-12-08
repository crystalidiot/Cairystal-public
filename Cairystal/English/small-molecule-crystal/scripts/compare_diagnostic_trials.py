"""Compare explicit trial records without selecting or accepting a structure.

Use a newly run unchanged continuation as control. Preserve every AB occurrence.
Output is compact evidence, not a solver, diagnosis, or final-model decision.
"""
from pathlib import Path
from collections import defaultdict
import argparse,hashlib,json,re

METADATA_CODES={'035','183','184','185','196','197','198','699','881'}

def outlier_count(alert):
 if str(alert['code'])!='934':return None
 matched=re.fullmatch(r'Number of \(Iobs-Icalc\)/Sigma\(W\) > 10 Outliers\s+\.+\s+(\d+)\s+Check', ' '.join(str(alert['text']).split()), re.I)
 return int(matched[1]) if matched else None

def alert_key(a):
 text=' '.join(str(a['text']).split())
 # Mask only the documented numeric payload of recognized messages.
 # Labels (including PART suffixes), symmetry context and unknown wording stay.
 if str(a['code']) in {'213','214','234'} and a.get('atom_labels'):
  text=re.sub(r'(\.{3,}\s*)[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?',r'\1<value>',text,count=1)
 if outlier_count(a) is not None:
  text=re.sub(r'\d+(?=\s+Check$)','<count>',text,flags=re.I)
 context={k:a[k] for k in ('part','residue','symmetry','symmetry_code','atom_labels') if k in a}
 return (str(a['code']),str(a['level']),a.get('type'),text,json.dumps(context,sort_keys=True))

def changes(before,after):
 b=defaultdict(list);a=defaultdict(list)
 for alert in before:b[alert_key(alert)].append(alert)
 for alert in after:a[alert_key(alert)].append(alert)
 result={'removed':[],'added':[],'unchanged':[],'value_changed':[]}
 for key in dict.fromkeys([*b,*a]):
  old=list(b[key]);new=list(a[key])
  # Pair exact occurrences first, so duplicates with shifted values retain counts.
  for item in list(old):
   if item in new:result['unchanged'].append(item);old.remove(item);new.remove(item)
  while old and new:
   prior=old.pop(0);current=new.pop(0)
   result['unchanged'].append(current)
   result['value_changed'].append({'before':prior,'after':current})
  result['removed'].extend(old);result['added'].extend(new)
 return result

def counts(alerts):
 if alerts is None:return None
 return {g:{level:sum(a['level']==level and ((str(a['code']) in METADATA_CODES)==(g=='metadata')) for a in alerts) for level in 'AB'} for g in ['metadata','other']}

def comparison_basis(control, trial):
 """Identify which evidence makes a same-condition fit comparison possible."""
 old=control.get('comparison_context');new=trial.get('comparison_context')
 old=old if isinstance(old,dict) else {};new=new if isinstance(new,dict) else {}
 differences=[]
 if not all(isinstance(ctx.get('hkl_sha256'),str) and ctx['hkl_sha256'].strip() for ctx in (old,new)):
  differences.append('missing_hkl_sha256')
 def cards(ctx):
  rows=ctx.get('frozen_controls')
  if isinstance(rows,list) and all(isinstance(row,list) and row and isinstance(row[0],str) for row in rows):
   return rows
  differences.append('missing_or_invalid_frozen_controls')
  return []
 a,b=cards(old),cards(new)
 if old.get('hkl_sha256')!=new.get('hkl_sha256'):differences.append('hkl_sha256')
 for context,rows in ((old,a),(new,b)):
  if any(row[0].upper()=='ABIN' for row in rows) and not re.fullmatch(r'[a-fA-F0-9]{64}',str(context.get('fab_sha256') or '')):
   differences.append('missing_active_FAB_digest')
 if a!=b:
  changed=[card for card in sorted({row[0].upper() for row in a+b if row})
           if [r for r in a if r and r[0].upper()==card]!=[r for r in b if r and r[0].upper()==card]]
  differences.extend(changed or ['control_order'])
 for key in sorted((old.keys()|new.keys())-{'hkl_sha256','frozen_controls'}):
  if old.get(key)!=new.get(key):differences.append(key)
 if any(r.get('same_fitted_data') is False for r in (control,trial)):differences.append('fitted_selection')
 old_n=(control.get('metrics') or {}).get('unique');new_n=(trial.get('metrics') or {}).get('unique')
 if old_n is not None and new_n is not None and old_n!=new_n:differences.append('fitted_count')
 return {'matched':not differences,'differences':list(dict.fromkeys(differences))}

def discriminating_check(row):
 """Pick one follow-up from observed conflicts. This is guidance, not a new trial."""
 flags=set(row['flags']);delta=row['comparison']['R1_observed']['delta']
 evidence=[]
 if delta is not None and delta<0:evidence.append('lower_R1')
 if row['model_complexity']['parameter_delta'] is not None and row['model_complexity']['parameter_delta']>0:evidence.append('more_parameters')
 if row['restraints']['control'] is not None and row['restraints']['trial'] is not None and row['restraints']['trial']>row['restraints']['control']:
  evidence.append('more_restraints')
 if any(str(a['code']) not in METADATA_CODES for a in row['AB_changes']['removed']):evidence.append('structural_alert_removed')
 if not row['comparison_context_verified']:action='inspect_changed_conditions_before_comparing_fit'
 elif flags & {'split_atom_moved_to_special_position','final_split_symmetry_audit_failed','H_parent_PART_or_population_mismatch'}:
  action='audit_site_multiplicity_PART_and_population_before_restarting'
 elif flags & {'minor_population_unresolved_or_at_boundary','alternate_components_collapsed'}:
  action='compare_unsplit_site_and_check_local_omit_density'
 elif 'non_positive_definite_ADP' in flags:action='compare_simpler_ADP_at_affected_site'
 elif 'convergence_requires_review' in flags:action='inspect_native_shifts_and_parameter_correlations'
 elif flags & {'geometry_restraints_conflict_with_refined_model','geometry_outside_declared_hypothesis','short_bond_in_disorder_component'}:
  action='inspect_local_geometry_and_test_one_restraint_against_control'
 elif flags & {'residual_max_worsened','residual_min_worsened'}:
  action='locate_signed_residual_relative_to_changed_fragment'
 elif 'lower_R1' in evidence and ('more_parameters' in evidence or 'more_restraints' in evidence):
  action='compare_local_density_and_geometry_to_simpler_control'
 else:action='review_existing_chemistry_and_stop_if_no_discriminating_test'
 return {'observed_tradeoffs':evidence,'next_test':action,'model_adopted':False}

def compare(control,trial):
 out={k:trial.get(k) for k in ['name','kind','status','hypothesis','evidence','plan','diagnostic','elapsed_s','errors','source_unchanged','model_sha256','chemical_review']}
 alerts=trial.get('AB') if trial.get('status')=='completed' else None
 out.update(model_adopted=False,classification='needs_review',metrics=trial.get('metrics'),AB=alerts,AB_counts=counts(alerts),flags=[])
 if trial.get('status')!='completed':
  out['classification']={'completed_map':'map_only','skipped_identical_configuration':'identical_configuration_not_rerun'}.get(trial.get('status'),'execution_failed')
  return out
 if control.get('status')!='completed':raise ValueError('Completed contemporaneous control required')
 if trial.get('diagnostic') and any('split_fragment' in edit for edit in trial.get('edits',[])):
  from disorder_bond_review import trial_review
  out['bond_review']=trial_review(Path(trial['diagnostic']).parent/'paired','case')
  if out['bond_review']['findings']:out['flags'].append('short_bond_in_disorder_component')
  if out['bond_review']['status']=='unavailable':out['flags'].append('disorder_bond_review_unavailable')
 out['comparison_basis']=comparison_basis(control,trial)
 out['comparison_context_verified']=out['comparison_basis']['matched']
 if not out['comparison_context_verified']:out['flags'].append('reflection_weight_temperature_or_setting_comparison_unverified')
 before=control.get('metrics',{});after=trial.get('metrics',{});deltas={}
 for key in ['R1_observed','wR2','GooF','NPD_atoms','last_abs_max_shift_esd','unique']:
  a=before.get(key);b=after.get(key);deltas[key]={'control':a,'trial':b,'delta':None if a is None or b is None else b-a}
 if not isinstance(alerts,list) or not isinstance(control.get('AB'),list):
  out.update(comparison=deltas,AB_changes=None)
  out['flags'].append('validated_AB_evidence_missing');out['classification']='validation_evidence_incomplete'
  out['evidence_followup']={'observed_tradeoffs':[],'next_test':'recover_local_validation_for_completed_models','model_adopted':False}
  return out
 out.update(comparison=deltas,AB_changes=changes(control.get('AB',[]),trial.get('AB',[])),
   density={'control':control.get('difference_density'),'trial':trial.get('difference_density')},
   parameters={'control':control.get('parameters'),'trial':trial.get('parameters')},
   restraints={'control':control.get('restraints'),'trial':trial.get('restraints')},
   geometry=trial.get('geometry_results',[]),occupancy_warnings=trial.get('occupancy_warnings',[]))
 if trial.get('same_fitted_data') is False:out['flags'].append('explicit_resolution_sensitivity_different_fitted_data')
 if after.get('unique')!=before.get('unique'):out['flags'].append('reflection_count_changed')
 if after.get('NPD_atoms') not in (0,None):out['flags'].append('non_positive_definite_ADP')
 shift=after.get('last_abs_max_shift_esd')
 if shift is None or shift>.01:out['flags'].append('convergence_requires_review')
 if any(not g['within_declared_range'] for g in out['geometry']):out['flags'].append('geometry_outside_declared_hypothesis')
 dr=deltas['R1_observed']['delta']
 if dr is not None and dr>.001:out['flags'].append('R1_increased_more_than_screening_margin')
 if out['occupancy_warnings']:out['flags'].append('occupancy_or_UNIT_accounting_review')
 out['restraint_tension']=trial.get('restraint_tension')
 out['hydrogen_geometry']=trial.get('hydrogen_geometry')
 if out['hydrogen_geometry'] and any(h['very_short_contacts_below_0_8_A'] for h in out['hydrogen_geometry']['after']['hydrogens']):out['flags'].append('new_H_geometry_requires_clash_review')
 if out['restraint_tension'] and out['restraint_tension'].get('needs_review'):
  out['flags'].append('geometry_restraints_conflict_with_refined_model')
 if not out['restraint_tension'] or out['restraint_tension'].get('needs_review') is None:
  out['restraint_geometry_assessment']='not_established_by_listing'
 else:out['restraint_geometry_assessment']='screened_listed_conflicts_only'
 out['ADP_summary']={'control':control.get('ADP_summary'),'trial':trial.get('ADP_summary')}
 bd=control.get('difference_density') or {};ad=trial.get('difference_density') or {}
 for side in ['max','min']:
  old=bd.get(side);new=ad.get(side)
  if old is not None and new is not None and abs(new)-abs(old)>max(.05,.2*abs(old)):
   out['flags'].append('residual_'+side+'_worsened')
 p0=control.get('parameters');p1=trial.get('parameters');n=after.get('unique')
 out['model_complexity']={'parameter_delta':p1-p0 if p0 is not None and p1 is not None else None,
  'observations_per_parameter':n/p1 if n is not None and p1 else None,
  'note':'Added parameters and restraints are reported; lower R alone does not justify a split. No significance test or automatic winner claimed.'}
 new_model_ab=[a for a in out['AB_changes']['added'] if str(a['code']) not in METADATA_CODES]
 if new_model_ab:out['flags'].append('new_nonmetadata_AB')
 if any(outlier_count(v['before']) is not None and outlier_count(v['after'])>outlier_count(v['before']) for v in out['AB_changes']['value_changed']):
  out['flags'].append('more_intensity_outliers_at_same_severity')
 gone_model_ab=[a for a in out['AB_changes']['removed'] if str(a['code']) not in METADATA_CODES]
 if out['flags']:out['classification']='not_supported_without_further_review'
 elif gone_model_ab:out['classification']='alert_reduced_scientific_review_required'
 elif trial.get('kind')=='baseline':out['classification']='unchanged_continuation_control'
 else:out['classification']='no_demonstrated_alert_improvement'
 out['policy']='Screening flags are not proof of a wrong model; no final model is accepted automatically. Metadata alerts remain retained.'
 out['evidence_followup']=discriminating_check(out)
 return out

def run(control_file,result_files,output,chemical_reviews=None):
 control=json.loads(Path(control_file).read_text(encoding='utf-8'));rows=[];inputs={}
 reviews=json.loads(Path(chemical_reviews).read_text(encoding='utf-8-sig')) if chemical_reviews else {}
 if not isinstance(reviews,dict):raise ValueError('Chemical reviews must map trial names to evidence records')
 matched=set()
 if chemical_reviews:inputs[str(chemical_reviews)]=hashlib.sha256(Path(chemical_reviews).read_bytes()).hexdigest()
 for file in result_files:
  p=Path(file);inputs[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();data=json.loads(p.read_text(encoding='utf-8'))
  trials=data.get('cases',[data])
  for trial in trials:
   if trial.get('name') in reviews:
    from model_priority import bind_review
    trial=bind_review(trial,reviews[trial['name']]);matched.add(trial['name'])
   rows.append(compare(control,trial))
 if set(reviews)-matched:raise ValueError('Chemical review names did not match supplied trials: '+str(sorted(set(reviews)-matched)))
 from ab_auto import rank_rows
 rows=rank_rows(rows)
 out={'schema':1,'control':str(control_file),'input_hashes':inputs,'cases':rows,'model_adopted':False}
 p=Path(output)
 if p.exists():raise FileExistsError(str(p))
 p.write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8');return out

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--control',required=True);p.add_argument('--results',nargs='+',required=True);p.add_argument('--output',required=True);p.add_argument('--chemical-reviews')
 a=p.parse_args();v=run(a.control,a.results,a.output,a.chemical_reviews);print(json.dumps({'trials':len(v['cases']),'output':a.output},ensure_ascii=False))

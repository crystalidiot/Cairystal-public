"""Independent population starts for an existing complementary two-PART model.

This tests a supplied disorder hypothesis, not whether disorder exists. Supported
groups are balanced, full general sites sharing one SOF-only FVAR.
"""
import argparse,collections,hashlib,itertools,json,math,re
from pathlib import Path
import gemmi
from structure_diagnostics import res_records,newjson
from audit_occupancy import audit as occupancy_audit

def context(base,index):
    if type(index)!=int or not 2<=index<=99:raise ValueError('Explicit FVAR index 2..99 required')
    path=Path(base)/'case.res';parsed=res_records(path)
    values=[float(x) for row in parsed['rows'] if row[0].upper()=='FVAR' for x in row[1:]]
    if index>len(values) or not all(math.isfinite(x) for x in values):raise ValueError('Missing or invalid FVAR')
    if any(r[0].upper() in {'SUMP','SWAT','ABIN','TWIN','BASF'} or r[0].startswith('+') for r in parsed['rows']):raise ValueError('Coupled/global population controls require explicit specialist trials')
    if any((r[0].upper()=='PART' and len(r)>2) or (r[0].upper()=='AFIX' and len(r)>3) for r in parsed['rows']):raise ValueError('PART/AFIX population overrides need an explicit accounting route')
    def ref(v):return int(abs(v)//10) if abs(v)>=15 else None
    selected=[]
    for atom in parsed['atoms']:
        # A variable used in coordinates or ADPs is not an occupancy-only trial.
        if any(ref(float(v))==index for v in atom['row'][2:5]+atom['row'][6:]):raise ValueError('Target FVAR also controls a coordinate or ADP')
        if ref(atom['encoded_sof'])==index:
            if abs(abs(atom['encoded_sof'])-(index*10+1))>1e-7 or atom['part']<=0:raise ValueError('Only full general complementary SOF +/- (10*n+1) in positive PARTs supported')
            selected.append(atom)
    if not selected:raise ValueError('FVAR has no atom SOF references')
    if not any(a['element'].upper()!='H' for a in selected):raise ValueError('At least one non-H site in each population group required')
    if len({a['label'].upper() for a in parsed['atoms']})!=len(parsed['atoms']):raise ValueError('Unique atom labels required for cross-run comparison')
    positive=[a for a in selected if a['encoded_sof']>0];negative=[a for a in selected if a['encoded_sof']<0]
    if not positive or not negative:raise ValueError('Both complementary components required')
    pa={a['part'] for a in positive};pb={a['part'] for a in negative}
    if len(pa)!=1 or len(pb)!=1 or pa==pb:raise ValueError('Two distinct PARTs required')
    if collections.Counter(a['element'] for a in positive)!=collections.Counter(a['element'] for a in negative):raise ValueError('Components have unequal element counts; UNIT would depend on population')
    account=occupancy_audit(path,gemmi);labels={a['label'].upper() for a in selected}
    for a in account['atoms']:
        if a['label'].upper() in labels and a['geometric_site_multiplicity']!=a['general_multiplicity']:raise ValueError('Special-position population needs a separate route')
    return dict(index=index,current_value=values[index-1],values=values,
        heavy_site_identity={a['label'].upper():(a['element'].upper(),a['part'],1 if a['encoded_sof']>0 else -1)
                             for a in selected if a['element'].upper() not in {'H','D'}},
        atoms=[a['label'] for a in selected],heavy_atoms=[a['label'] for a in selected if a['element'].upper()!='H'],parts=[next(iter(pa)),next(iter(pb))])

def edit(base,request):
    if set(request)!={'fvar_index','value','basis'} or not isinstance(request['basis'],str) or not request['basis'].strip():raise ValueError('Explicit index, start value and basis required')
    value=request['value']
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or not .1<=value<=.9:raise ValueError('Interior population start in 0.1..0.9 required')
    c=context(base,request['fvar_index']);source=(Path(base)/'case.res').read_text('latin1')
    # Normalise FVAR cards only. Leave all atom records, restraints and HKL intact.
    from audit_occupancy import logical_lines
    values=list(c['values']);values[c['index']-1]=value;out=[];inserted=False;ended=False
    for line in logical_lines(source):
        fields=line.split();key=fields[0].upper()
        if not ended and key=='FVAR':
            if not inserted:out.append('FVAR '+' '.join(f'{v:.9g}' for v in values));inserted=True
            continue
        out.append(line)
        if key=='END':ended=True
    return '\n'.join(out)+'\n',[dict(population_start=dict(c,new_value=value,basis=request['basis']),raw_HKL_changed=False)]

def start_signature(directory,index):
    """Compare the effective starting instructions with only the selected FVAR masked."""
    from crystal_runtime import records,sha
    rows=records((directory/'case.ins').read_text('latin1'))
    instructions=[];values=[]
    for row in rows:
        if row[0].upper()=='FVAR':
            values.extend(float(v) for v in row[1:])
        else:
            instructions.append(row)
    if not 2<=index<=len(values) or not all(math.isfinite(v) for v in values):
        raise ValueError('Missing or nonfinite starting FVAR')
    start=values[index-1]
    values[index-1]=None
    content=json.dumps([instructions,values],separators=(',',':')).encode()
    return start,(sha(directory/'case.hkl'),hashlib.sha256(content).hexdigest())


def coordinate_spread(models):
    worst={};rms=[];parts=collections.defaultdict(list);reasons=[]
    for (name,cell,sites,identity),(other,other_cell,other_sites,other_identity) in itertools.combinations(models,2):
        if identity!=other_identity or sites.keys()!=other_sites.keys():
            reasons.append('atom_identity_changed')
            continue
        if cell.parameters!=other_cell.parameters:
            reasons.append('final_cells_differ')
            continue
        by_part=collections.defaultdict(list)
        for label,xyz in sites.items():
            part=identity[label][1]
            dist=cell.find_nearest_pbc_image(gemmi.Fractional(*xyz),gemmi.Fractional(*other_sites[label]),0).dist()
            by_part[part].append(dist*dist)
            if label not in worst or dist>worst[label]['distance_A']:
                worst[label]=dict(atom=label,part=part,distance_A=dist,trials=[name,other])
        squared=[value for group in by_part.values() for value in group]
        if squared:
            rms.append(math.sqrt(sum(squared)/len(squared)))
        for part,group in by_part.items():
            parts[part].append(math.sqrt(sum(group)/len(group)))
    return (max(rms,default=None),{str(part):max(v) for part,v in parts.items()},
            sorted(worst.values(),key=lambda v:(-v['distance_A'],v['atom']))[:5],reasons)


def next_test(reasons):
    reasons=set(reasons)
    if reasons & {'start_provenance_unavailable','starting_instructions_or_HKL_differ','start_range_too_narrow','fewer_than_three_distinct_starts'}:
        return 'repeat_matched_distinct_starts'
    if reasons & {'atom_identity_changed','final_cells_differ','incomplete_final_population_or_geometry'}:
        return 'check_site_identity_and_setting'
    if reasons & {'trial_failed_or_skipped','not_all_trials_numerically_converged'}:
        return 'inspect_native_convergence_before_interpreting_spread'
    if 'population_at_boundary_or_outside_physical_range' in reasons:
        return 'compare_simpler_site_with_local_density'
    if 'population_start_dependence_or_incomplete_test' in reasons:
        return 'inspect_population_ADP_correlations_and_restraint_sensitivity'
    if reasons & {'coordinate_start_dependence_or_incomplete_test','local_site_start_dependence'}:
        return 'inspect_reported_sites_for_label_exchange_or_competing_pose'
    if 'start_dependent_nonmetadata_AB' in reasons:return 'inspect_start_dependent_local_alerts'
    if 'validation_incomplete' in reasons:return 'recover_local_validation_for_completed_models'
    if reasons:
        return 'inspect_reported_sites_for_label_exchange_or_competing_pose'
    return 'stop_restarting_review_local_density_and_chemistry'


def varying_alerts(rows):
    """Compare occurrences by code, level and assigned sites; retain original text in each trial."""
    from compare_diagnostic_trials import METADATA_CODES
    observed=[]
    for row in rows:
        if not isinstance(row.get('AB'),list):
            return None
        keys=collections.Counter()
        for alert in row['AB']:
            code=str(alert['code'])
            if code in METADATA_CODES or alert['level'] not in ('A','B'):continue
            scope={k:alert[k] for k in ('type','part','residue','symmetry','symmetry_code') if k in alert}
            key=(code,alert['level'],tuple(sorted(alert.get('atom_labels') or [])),json.dumps(scope,sort_keys=True))
            keys[key]+=1
        observed.append((row['name'],keys))
    changes=[]
    for key in sorted(set().union(*(keys for _,keys in observed))):
        counts={name:keys[key] for name,keys in observed}
        if len(set(counts.values()))>1:
            changes.append(dict(code=key[0],level=key[1],atoms=list(key[2]),scope=json.loads(key[3]),occurrences=counts))
    return changes


def summarize(results,output,index):
    rows=[];populations=[];coordinates=[];reasons=[];out=Path(output)
    starts=[];signatures=[]
    for result in results:
        entry=dict(name=result['name'],status=result['status'],final_population=None,numerically_converged=False)
        if result['status']=='completed':
            try:
                start,signature=start_signature(out/result['name']/'native',index)
                starts.append(start);signatures.append(signature)
                entry.update(start_population=start,hkl_sha256=signature[0],other_starting_instructions_sha256=signature[1])
            except (ValueError,OSError) as exc:
                entry.update(start_population=None,start_error=str(exc))
                reasons.append('start_provenance_unavailable')
            try:
                paired=out/result['name']/'paired';c=context(paired,index)
                blocks=[b for b in gemmi.cif.read_file(str(paired/'case.cif')) if b.find_values('_atom_site_label')]
                if len(blocks)!=1:raise ValueError('Expected one structural CIF block')
                b=blocks[0]
                cell=gemmi.UnitCell(*[gemmi.cif.as_number(b.find_value('_cell_'+x)) for x in ['length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma']])
                amap={gemmi.cif.as_string(r[0]).upper():[gemmi.cif.as_number(x) for x in list(r)[1:]] for r in b.find(['_atom_site_label','_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z'])}
                xyz={n:amap[n] for n in c['heavy_site_identity']}
                if not xyz:raise ValueError('No non-hydrogen target sites')
                if any(not math.isfinite(v) for x in xyz.values() for v in x):raise ValueError('Unknown coordinate')
                entry.update(final_population=c['current_value'],numerically_converged=result.get('gate')=='numerically_converged_requires_chemical_validation',metrics=result.get('metrics'),AB=result.get('AB'))
                populations.append(c['current_value']);coordinates.append((result['name'],cell,xyz,c['heavy_site_identity']))
            except Exception as exc:entry['error']=str(exc);reasons.append('incomplete_final_population_or_geometry')
        else:reasons.append('trial_failed_or_skipped')
        if not entry['numerically_converged']:reasons.append('not_all_trials_numerically_converged')
        rows.append(entry)
    spread=max(populations)-min(populations) if len(populations)==len(results) and len(results)>=3 else None
    start_span=max(starts)-min(starts) if starts else None
    if len(set(starts))<3:reasons.append('fewer_than_three_distinct_starts')
    if start_span is not None and start_span<=.02:reasons.append('start_range_too_narrow')
    if len(set(signatures))>1:reasons.append('starting_instructions_or_HKL_differ')
    max_rms,part_rms,worst,geometry_reasons=coordinate_spread(coordinates)
    reasons.extend(geometry_reasons)
    if any(p<.05 or p>.95 for p in populations):reasons.append('population_at_boundary_or_outside_physical_range')
    if spread is None or spread>.02:reasons.append('population_start_dependence_or_incomplete_test')
    if max_rms is None or max_rms>.1:reasons.append('coordinate_start_dependence_or_incomplete_test')
    if worst and worst[0]['distance_A']>.1:reasons.append('local_site_start_dependence')
    repeatable=not reasons
    alert_changes=varying_alerts(rows)
    if alert_changes is None:reasons.append('validation_incomplete')
    elif alert_changes:reasons.append('start_dependent_nonmetadata_AB')
    return dict(status='screen_stable_requires_model_review' if not reasons else 'needs_review',trials=rows,
        numerical_repeatability_screen_passed=repeatable,variable_nonmetadata_alerts=alert_changes,
        distinct_start_count=len(set(starts)),start_span=start_span,matched_starts_verified=len(signatures)==len(results) and len(set(signatures))==1,
        population_range=spread,max_same_label_pairwise_RMSD_A=max_rms,maximum_RMSD_by_PART_A=part_rms,
        largest_site_displacements=worst,next_test=next_test(reasons),
        screen_thresholds={'population_range':.02,'minimum_start_span_exclusive':.02,'RMSD_A':.1,'site_displacement_A':.1},reasons=sorted(set(reasons)),
        model_adopted=False,limitations=['Stability does not prove the disorder model is correct or uniquely determined.',
        'Only lattice translations and the same atom labels are compared; a swapped component is flagged for review, not automatically relabelled.',
        'Matched starting instructions and observations are checked from native inputs; spread is conditional on those controls. The distances are sensitivity screens, not coordinate uncertainties.'])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',required=True);p.add_argument('--fvar-index',required=True,type=int);p.add_argument('--output',required=True)
    a=p.parse_args();v=context(a.directory,a.fvar_index);v.update(status='supported_existing_population_group',model_modified=False,next='Use repair-plan occupancy_stability with explicit starts and evidence.');newjson(a.output,v);print(json.dumps(v))
if __name__=='__main__':main()

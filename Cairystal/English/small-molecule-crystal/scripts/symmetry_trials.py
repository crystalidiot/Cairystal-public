"""Evidence for the next local modelling step. This module cannot select a final structure."""
import math
from pathlib import Path
import time
import gemmi
from audit_occupancy import audit
from crystal_pipeline import checked, identifier, read
from crystal_runtime import records,sha,write_json
from pipeline_intake import unlinked
from refinement_gate import assess
from structure_diagnostics import nearest_images
from symmetry_control import choose_subgroup,instructions
from symmetry_evidence import observations,absences,fcf_map,intersection,forbidden_fit


def geometry(structure,account):
    """Check the H-free heavy-atom environment. Absent hydrogens are not valence errors."""
    ops=structure.spacegroup.operations()
    sites=list(structure.sites)
    if len(sites)>180:
        raise ValueError('Larger structures require a separate connectivity analysis')
    short=[]
    crowded=[]
    isolated=[]
    for i,a in enumerate(sites):
        neighbors=[]
        contacts=0
        for j,b in enumerate(sites):
            r=a.element.covalent_r+b.element.covalent_r
            for hit in nearest_images(structure.cell,ops,list(a.fract),list(b.fract),r+.30):
                contacts+=1
                d=hit['distance']
                if j>=i and d<.76*r:
                    short.append([a.label,b.label,round(d,4)])
                if not b.element.is_metal:
                    neighbors.append(b.label)
        if not contacts and not a.element.is_metal:
            isolated.append(a.label)
        if a.element.name in ('C','N','O') and len(neighbors)>{'C':4,'N':4,'O':3}[a.element.name]:
            crowded.append(a.label)
    return dict(very_short=short,overcoordinated=crowded,isolated_for_review=isolated,
                contents_per_cell=account['modeled_unit_cell_composition'],
                special=[a['label'] for a in account['atoms']
                         if a['geometric_site_multiplicity']!=a['general_multiplicity']])


def measure(folder,stage,sg,data,origin):
    if sha(folder/'model.hkl')!=data['sha256']:
        raise ValueError('Changed or transformed reflections')
    text=(folder/'model.res').read_text('latin1')
    rows=records(text)
    if ([r[1:] for r in rows if r[0].upper()=='HKLF']!=[['4']]
            or any(r[0].upper() in {'TWIN','BASF','PART','AFIX','HFIX','RESI','OMIT','ABIN','SHEL','SWAT','MERG'} for r in rows)):
        raise ValueError('Only ordinary unmasked, unsplit HKLF 4 models before H are comparable')
    st=gemmi.read_small_structure(str(folder/'model.cif'))
    acc=audit(folder/'model.res',gemmi)
    if (not sg or sg!=st.spacegroup or gemmi.find_spacegroup_by_name(acc['space_group'])!=sg
            or not st.cell.is_compatible_with_spacegroup(sg,.01)
            or any(x.element.name in ('H','D') for x in st.sites)):
        raise ValueError('Setting, cell or atom inventory needs review')
    gate=assess(folder,'model')
    m=gate['metrics']
    if not gate['execution_complete']:
        raise ValueError('Incomplete SHELXL control')
    reasons=[]
    if m['NPD_atoms']!=0:reasons.append('npd')
    if m['last_abs_max_shift_esd'] is None or not 0<=m['last_abs_max_shift_esd']<=.01:
        reasons.append('shift')
    if m['isotropic_nonH_atoms']!=0 or m['duplicate_atom_labels']:
        reasons.append('site_model')
    if (acc['unit_discrepancies'] or acc['overlapping_orbit_groups']
            or any(abs(x['inferred_cif_occupancy']-1)>.001 for x in acc['atoms'])):
        reasons.append('occupancy')
    if gate['review_reasons'] and not reasons:reasons.append('refinement')
    chem=geometry(st,acc)
    if chem['very_short'] or chem['overcoordinated']:
        reasons.append('geometry')
    block=gemmi.cif.read_file(str(folder/'model.cif')).sole_block()
    def value(tag):
        x=gemmi.cif.as_number(block.find_value(tag) or '?')
        return x if math.isfinite(x) else None
    nparams=value('_refine_ls_number_parameters')
    if (not nparams or not m['unique'] or m['unique']<=nparams or
            not 0<(m.get('R1_observed') or 1)<.12):
        reasons.append('data_or_fit')
    entry=dict(stage=stage,group=sg.xhm(),setting=sg.qualifier,origin=origin,
               path=str(folder),cell=list(st.cell.parameters),space_group_confirmed=False,
               metrics=m,flags=gate['review_reasons'],problems=reasons,
               parameters=nparams,chemistry=chem,absence=absences(data,sg),
               density=[value('_refine_diff_density_min'),value('_refine_diff_density_max')],
               hashes={ext:sha(folder/('model.'+ext)) for ext in ('res','cif','fcf','hkl','lst','ins')})
    return entry,fcf_map(folder/'model.fcf',sg)


def verdict(rows,common,errors):
    """Prefer a working model only on independent checks. Do not infer missing absences."""
    stable=[r for r in rows if not r['problems']]
    if errors or len(rows)<2 or common['status']!='compared' or len({r['group'] for r in rows})<2:
        return 'incomplete',None
    if len(stable)>1:
        return 'competing_stable',None
    if not stable:
        return 'no_stable_model',None
    best=stable[0]
    if best['absence']['rows_gt5']:
        return 'conflicting_absences',None
    if (best['origin']!='initial' or any(not set(r['problems']).intersection({'npd','shift','occupancy','geometry'})
                                        for r in rows if r!=best)):
        return 'needs_review',None
    if common['raw_rows']<.50*common['input_rows']:
        return 'limited_overlap',None
    # A material common-index mismatch is a warning, never a ranking by R1.
    fits=common['models']
    if fits[best['stage']]['relative_error']>min(v['relative_error'] for v in fits.values())+.02:
        return 'conflicting_fit',None
    status='working_preference' if best['absence']['measured_rows'] else 'missing_absence_coverage'
    return status,best['stage']


def run(root,ps):
    """Reuse native stages. At most one expanded subgroup and one shift retry per stage."""
    from hypothesis_native import refine
    from disorder_native import update_text
    t0=time.perf_counter()
    candidates=ps['candidates']
    inputs=ps['intake']['inputs']
    source=inputs['hkl']
    data=observations(unlinked(source['path']),source['sha256'])
    if not candidates or len(candidates)>6:
        return None
    if len(candidates)==1:
        parent=gemmi.find_spacegroup_by_name(candidates[0]['space_group'])
        if not parent or parent.number!=14:
            return None
        observed=absences(data,parent)
        if observed['rows_gt5']<2 and not any(s['max_z']>=8 for s in observed['strong']):
            return None
    out=root/'symmetry_trials'
    out.mkdir()
    software=checked(root,ps)
    rows=[];maps={};attempts=[];errors=[]
    def add(folder,stage,sg,origin):
        row,lookup=measure(folder,stage,sg,data,origin)
        if rows and any(abs(a-b)>1e-4 for a,b in zip(rows[0]['cell'],row['cell'])):
            raise ValueError('Settings use distinct cells')
        if (row['problems']==['shift'] and (row['metrics']['last_abs_max_shift_esd'] or 100)<=1):
            retry=out/(stage+'_settle')
            ins=update_text((folder/'model.res').read_text('latin1'),10,weights=False)
            attempts.append(dict(stage=stage,action='settle',folder=str(retry)))
            trial=refine(folder,retry,ins,software,'Bounded continuation with unchanged assignment, weights and HKL')
            attempts[-1].update(seconds=trial['elapsed'])
            more,matched=measure(retry,stage,sg,data,origin)
            more['before_continuation']=row
            row,lookup=more,matched
        rows.append(row)
        maps[stage]=lookup
    for c in candidates:
        stage=identifier(c['stage'])
        try:
            folder=unlinked(root/'session/stages'/stage)
            review=folder/'initial_review.json'
            if sha(review)!=c['initial_review']['sha256']:
                raise ValueError('Initial review mismatch')
            hashes=read(review)['source_hashes']
            if any(sha(folder/k)!=hashes[k] for k in ('model.cif','model.res','model.lst')):
                raise ValueError('Initial stage mismatch')
            add(folder,stage,gemmi.find_spacegroup_by_name(c['space_group']),'initial')
        except (KeyError,ValueError,RuntimeError,OSError,TypeError) as exc:
            errors.append(dict(stage=stage,error=str(exc)))
    if len(candidates)==1 and len(rows)==1:
        try:
            folder=Path(rows[0]['path'])
            target,shift=choose_subgroup(parent,observed)
            ins,basis=instructions(folder,parent,target,shift)
            control=out/'lower'
            attempts.append(dict(stage='lower',action='subgroup',folder=str(control),basis=basis))
            trial=refine(folder,control,ins,software,'Index-two control on original HKL. H-free current sites only.')
            attempts[-1].update(seconds=trial['elapsed'])
            add(control,'lower',target,'generated')
            if rows[-1]['chemistry']['contents_per_cell']!=basis['cell_contents']:
                raise ValueError('Subgroup changed unit-cell inventory')
        except (KeyError,ValueError,RuntimeError,OSError,TypeError) as exc:
            errors.append(dict(stage='lower',error=str(exc)))
    common=intersection(data,maps)
    status,preferred=verdict(rows,common,errors)
    if rows:
        anchor=next((r for r in rows if r['stage']==preferred),rows[0])
        base=anchor['chemistry']['contents_per_cell']
        for r in rows:
            content=r['chemistry']['contents_per_cell']
            r['chemistry']['cell_delta_vs_'+anchor['stage']]={e:content.get(e,0)-base.get(e,0)
                for e in sorted(set(base)|set(content)) if content.get(e,0)!=base.get(e,0)}
    if sha(source['path'])!=data['sha256']:
        raise ValueError('Source changed during symmetry comparison')
    predictions=[p for r in rows if r['absence']['strong'] for p in forbidden_fit(r,rows,maps,common)]
    report=dict(schema=1,status=status,working_source=preferred,hkl_sha256=data['sha256'],
                predictions=predictions,
                reflections=len(data['h']),skipped_nonpositive_sigma=data['skipped'],terminator=data['end'],
                models=rows,attempts=attempts,errors=errors,common=common,seconds=round(time.perf_counter()-t0,3),
                adopted=False,space_group_confirmed=False,official_upload=False,omit_applied=False,
                scope='Current-run H-free comparisons only. Counts describe recorded rows and symmetry families. Missing zones are unknown. A failed local trial does not exclude its space group.')
    path=out/'comparison.json'
    write_json(path,report)
    return dict(status=status,working_source=preferred,record=str(path),sha256=sha(path),
                seconds=report['seconds'],trials=len(attempts),
                models=[dict(stage=r['stage'],group=r['group'],problems=r['problems'],
                    rows=r['absence']['measured_rows'],gt5=r['absence']['rows_gt5'],
                    families_gt5=r['absence']['families_gt5'],repeated=r['absence']['repeated_gt3'],
                    zones=[k for k,v in r['absence']['by_zone'].items() if v.get('rows_gt5')]) for r in rows])

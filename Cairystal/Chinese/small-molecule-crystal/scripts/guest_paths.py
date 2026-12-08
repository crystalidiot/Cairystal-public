"""Compare inversion-centred alkanes and map-supported extensions of a partial guest.

All trials retain the source reflection set and weights. The selected output is
a diagnostic candidate; an unsupported extension leaves the working model intact.
"""
from collections import Counter
from itertools import permutations
import json
import math
from pathlib import Path
import re
import shutil
import time

import gemmi
import numpy as np

from crystal_runtime import (local_validation, paired_bundle, records, run_command,
                             sha, write_json)
from crystal_session import logical_text
from refinement_gate import assess
from structure_diagnostics import structure


def image_near(cell, reference, xyz):
    shift = cell.find_nearest_pbc_image(gemmi.Fractional(*reference), gemmi.Fractional(*xyz), 0).pbc_shift
    return np.asarray(xyz) + np.array(shift)


class WorkingModel:
    def __init__(self, directory, stem='case'):
        self.directory = Path(directory)
        self.res = self.directory / (stem + '.res')
        self.block, self.cell, self.ops, sites, self.parsed = structure(self.res.with_suffix('.cif'), self.res)
        self.cart = np.asarray(self.cell.orth.mat)
        self.atoms = {a['res_label'].upper(): a for a in sites if a['res_label']}
        labels = [a['label'].upper() for a in self.parsed['atoms']]
        if len(labels) != len(set(labels)) or len(self.atoms) != len(sites):
            raise ValueError('Non-unique or unmatched atom labels; use a residue-qualified editor.')
        self.rows = records(self.res.read_text('latin1'))
        if any(r[0].upper() in ('TWIN','BASF','ABIN','BLOC','XNPD') or r[0].startswith('+') for r in self.rows):
            raise ValueError('This guest comparison needs an unmasked single-domain model.')
        self.at = {k: np.asarray(v['xyz']) for k,v in self.atoms.items()}
        self.heavy = {k for k,v in self.atoms.items() if v['element'].upper() not in ('H','D')}
        from common_disorder import h_groups
        self.h, _ = h_groups(self.parsed)

    def length(self, a, b):
        return float(np.linalg.norm(self.cart @ (a - b)))

    def ordered(self, group):
        return [k for k in self.atoms if k in group]


def carbon_names(model, count):
    # Keep names within SHELX's four-character portable convention.
    # Reserve potential derived riding hydrogen names as well.
    used = set(model.atoms)
    out = []
    for chars in permutations('KLMNPQRSTUVWXZ0123456789', 2):
        suffix = ''.join(chars)
        if ('C'+suffix not in used and not any('H'+suffix+s in used for s in ('','A','B','C'))):
            out.append('C'+suffix)
            if len(out)==count:return out
    raise ValueError('No unused carbon and riding-H labels')


def atom_row(name, index, xyz, sof, uiso):
    return [name, str(index), *(f'{v:.7f}' for v in xyz), f'{sof:.6f}', f'{uiso:.5f}']


def edited_text(model, *, remove=(), insert=(), controls=(), extra_fvar=None, at=None):
    """Replace whole riding groups, or insert an extension in its owner's actual PART."""
    removing=set(remove)
    removed=removing | {h['label'].upper() for k in removing for h in model.h[k]}
    by={a['label'].upper():a for a in model.parsed['atoms']}
    references={'DFIX','DANG','EADP','EXYZ','SAME','SADI','FLAT','RIGU','SIMU','DELU','ISOR',
                'FREE','BIND','HTAB','CONN','SUMP','HFIX','CHIV','BUMP','NCSY','MPLA','RTAB'}
    rows=[];skipping=False
    for raw in model.rows:
        row=list(raw);key=row[0].upper()
        if removing and key.split('_')[0] in references:
            # Range expressions or wildcards may silently depend on atom order.
            if any(t.upper().split('_')[0] in removed or t in ('>','<') or '*' in t for t in row[1:]):
                raise ValueError('Existing restraint depends on replaced sites: '+' '.join(row))
        if key in by and by[key]['element'].upper()!='H':skipping=key in removing
        if key in removed or (skipping and key=='AFIX'):continue
        if key=='FVAR':
            rows.extend(controls)
            if extra_fvar is not None:row.append(str(extra_fvar))
        if key=='HKLF' and at is None and insert:rows.extend([['AFIX','0'],['RESI','0'],['PART','0'],*insert])
        rows.append(row)
        if key==at:
            if model.h[at] or by[at]['afix']!=0:
                raise ValueError('Extension needs an open, unhydrogenated end.')
            rows.extend(insert)
    return rows


def instructions(rows, cycles):
    out=[]
    for r in rows:
        k=r[0].upper()
        if k in ('L.S.','CGLS','LIST','ACTA','FMAP','PLAN'):continue
        if k=='FVAR':out.append(['L.S.',str(cycles)])
        if k=='HKLF':out.extend([['LIST','4'],['ACTA'],['FMAP','2'],['PLAN','100']])
        out.append(r)
    return 'TITL Cairystal guest diagnostic\n'+logical_text(out)


def native(base, out, rows, tools, cycles=20, map_only=False):
    from native_resources import effective
    out.mkdir(parents=True,exist_ok=False)
    text=instructions(rows,cycles)
    if map_only:text=text.replace('LIST 4\nACTA\n','LIST 6\n')
    (out/'case.ins').write_text(text,encoding='ascii')
    shutil.copy2(base/'case.hkl',out/'case.hkl')
    r=effective()
    cmd=[tools['shelxl'],'case',f"-t{r['threads']}",f"-b{r['matrix_parameters']}"]
    process=run_command(cmd,out,out/'shelxl.log',180)
    write_json(out/'command.json',process)
    gate=assess(out,'case')
    if map_only and (out/'case.fcf').is_file() and process.get('returncode')==0:return {}
    if not gate['execution_complete'] or not (out/'case.cif').is_file():
        log=(out/'shelxl.log').read_text('latin1',errors='replace')
        hints=[s.strip() for s in log.splitlines() if '**' in s and any(k in s.upper() for k in ('BAD AFIX','BAD HFIX','TERMINAT','SINGULAR','INVALID','UNRECOGN'))]
        raise ValueError('SHELXL did not finish: '+' | '.join(hints[-3:] or gate.get('failures',[]))+'; '+str(out/'shelxl.log'))
    return gate['metrics']


def settled(base,directory,rows,tools,cycles=20):
    metrics=native(base,directory,rows,tools,cycles)
    shift=metrics.get('last_abs_max_shift_esd')
    if shift is not None and shift>.1 and metrics.get('NPD_atoms')==0:
        rows=records((directory/'case.res').read_text('latin1'))
        directory=directory.with_name(directory.name+'_continued')
        metrics=native(base,directory,rows,tools,30)
    return directory,metrics


from guest_prior import guest_prior


def proposals(model, prior):
    from guest_inversion import find as inversions
    from guest_tail import find as tails
    inv=inversions(model)
    tail=tails(model,prior) if prior else []
    return inv + tail


def mainline_guest(root,state,source,stage,out):
    from crystal_pipeline import checked,read
    entry=state.get('intake',{}).get('inputs',{}).get('cell_json')
    sheet=dict(read(Path(entry['path'])) if entry else {})
    sheet.update(state.get('guest_evidence',{}))
    try:
        prior=guest_prior(sheet)
        # Ordinary acentric jobs without a guest prior need no guest graph or native run.
        if not prior and not re.search(r'(?mi)^\s*LATT\s+\+?[1-7]\s*$',(stage/'model.res').read_text('latin1')):
            return None
        model=WorkingModel(stage,'model')
        sites=proposals(model,prior)
        if not sites:return None
    except (ValueError,RuntimeError,KeyError) as exc:
        if sheet.get('guest_chain'):
            return dict(status='needs_review',source_stage=source,reason=str(exc),model_adopted=False,AI_calls=0)
        return None
    from repeated_host import host_first
    host=host_first(stage)
    if host and host['status']=='review_before_guest':
        return dict(status='review_before_guest',source_stage=source,reason=host['action'],
                    repeated_host=host,model_adopted=False,AI_calls=0)
    tools=checked(root,state)
    r=run(stage,out,tools,prior,stem='model',sites=sites)
    return dict(status=r['status'],source_stage=source,path=str(out/'result.json'),reason=r.get('error') or r.get('reason'),
                working_candidates=r.get('review_models',[]),conditional_models=r.get('conditional_models',[]),model_adopted=False,AI_calls=0)


def evaluate(model, plan):
    """Evaluate the within-conformer bonds, including the bond across inversion."""
    all_lengths=[];min_nonbond=math.inf;max_u=0.;occupancies=[];chains=[];angles=[]
    closest_external=math.inf;min_u=math.inf
    involved={k for branch in plan['branches'] for k in branch['names']}
    for branch in plan['branches']:
        names=branch['names'];positions=[]
        for lab in names:
            p=model.at[lab]
            positions.append(p if not positions else image_near(model.cell,positions[-1],p))
        if 'inversion_translation' in branch:
            # Names are ordered from the terminal methyl to the central atom.
            opposite=branch['inversion_translation']-np.array(positions)[::-1]
            opposite+=np.rint(image_near(model.cell,positions[-1],opposite[0])-opposite[0])
            positions+=list(opposite)
        lengths=[model.length(a,b) for a,b in zip(positions,positions[1:])]
        chains.append(lengths)
        all_lengths.extend(lengths[branch.get('skip_bonds',0):])
        for a,b,c in zip(positions,positions[1:],positions[2:]):
            u=model.cart@(a-b);v=model.cart@(c-b)
            angles.append(math.degrees(math.acos(float(np.clip(u@v/max(1e-12,np.linalg.norm(u)*np.linalg.norm(v)),-1,1)))))
        for i,a in enumerate(positions):
            for b in positions[i+2:]:min_nonbond=min(min_nonbond,model.length(a,b))
        for k in branch.get('new',names):
            max_u=max(max_u,model.atoms[k]['Ueq'])
            min_u=min(min_u,model.atoms[k]['Ueq'])
            occupancies.append(model.atoms[k]['occupancy'])
            for other in model.heavy-involved:
                for op in model.ops:
                    pos=image_near(model.cell,model.at[k],op.apply_to_xyz(model.at[other]))
                    closest_external=min(closest_external,model.length(model.at[k],pos))
    distinct=None
    if len(plan['branches'])==2:
        a,b=plan['branches']
        distances=[model.length(model.at[k],image_near(model.cell,model.at[k],model.at[l])) for k,l in zip(a['names'],b['names'])]
        distinct=max(distances)
    return dict(chains_A=chains,local_lengths_A=all_lengths,min_nonbond_A=min_nonbond if math.isfinite(min_nonbond) else None,
                minimum_new_Ueq=min_u,maximum_new_Ueq=max_u,new_occupancy_range=[min(occupancies),max(occupancies)],angles_deg=angles,
                max_conformer_separation_A=distinct,closest_external_A=closest_external if math.isfinite(closest_external) else None)


def qualified(meas, metrics, control_r):
    occ_min,occ_max=meas['new_occupancy_range']
    return (metrics.get('NPD_atoms')==0 and metrics.get('last_abs_max_shift_esd') is not None
            and metrics['last_abs_max_shift_esd']<=.1 and metrics['R1_observed']<=control_r+.001
            and .05<=occ_min and occ_max<=1.001 and 0<meas['minimum_new_Ueq'] and meas['maximum_new_Ueq']<=.30
            and (meas['closest_external_A'] is None or meas['closest_external_A']>=2.45)
            and (meas['max_conformer_separation_A'] is None or meas['max_conformer_separation_A']>=.35)
            and all(92<=v<=135 for v in meas['angles_deg'])
            and (meas['min_nonbond_A'] is None or meas['min_nonbond_A']>=2.05)
            and all(1.42<=v<=1.63 for v in meas['local_lengths_A']))


def trial(base, out, model, plan, tools, control_r):
    r={'name':plan['name'],'branches':plan['branches'],'source':plan['evidence'],'status':'failed',
       'model_adopted':False}
    out.mkdir()
    try:
        start,native_metrics=settled(base,out/'restrained',plan['rows'],tools)
        m=WorkingModel(start)
        r.update(restrained_metrics=native_metrics,restrained_geometry=evaluate(m,plan),restrained_model=str(start/'case.cif'))
        # Remove only the distance restraints newly introduced in this candidate.
        # Keep occupancy links and the original data, weighting and geometry controls.
        def signature(row):
            def token(t):
                try:return float(t)
                except ValueError:return t.upper()
            return tuple(token(t) for t in row)
        discard=Counter(signature(row) for row in plan['release'])
        keep=[];soft=[]
        for row in m.rows:
            key=signature(row)
            if discard[key]:
                discard[key]-=1
                soft.append([*row[:2],str(2*float(row[2])),*row[3:]])
            else:
                keep.append(row);soft.append(row)
        if any(discard.values()):raise ValueError('Native output changed diagnostic restraint records; manual release required.')
        free,metrics=settled(base,out/'released',keep,tools,cycles=24)
        m=WorkingModel(free);test=evaluate(m,plan)
        stayed=max(abs(a-b) for a,b in zip(test['local_lengths_A'],r['restrained_geometry']['local_lengths_A']))<=.10
        passed=qualified(test,metrics,control_r) and stayed
        r.update(status='survived_release' if passed else 'unsupported_after_release',released_metrics=metrics,
                 released_geometry=test,within_0_10_A_on_release=stayed,model=str(free/'case.cif'))
        if not passed and plan['evidence']['route']=='inversion_centred_alkane':
            softdir,weak=settled(base,out/'relaxed',soft,tools,cycles=28)
            w=evaluate(WorkingModel(softdir),plan)
            r.update(relaxed_metrics=weak,relaxed_geometry=w)
            if qualified(w,weak,control_r) and max(abs(a-b) for a,b in zip(w['local_lengths_A'],r['restrained_geometry']['local_lengths_A']))<=.10:
                r.update(status='restraint_dependent_candidate',model=str(softdir/'case.cif'))
    except (OSError,ValueError,KeyError,RuntimeError) as exc:r['error']=str(exc)
    write_json(out/'trial.json',r)
    return r


def same_solution(a,b):
    if a.heavy!=b.heavy:return False
    for k in a.heavy:
        x,y=a.atoms[k],b.atoms[k]
        if (x['element'],x['part'])!=(y['element'],y['part']):return False
        if abs(x['occupancy']-y['occupancy'])>.01 or abs(x['Ueq']-y['Ueq'])>.005:return False
        if a.length(a.at[k],image_near(a.cell,a.at[k],b.at[k]))>.03:return False
    return True


def validate_trial(tools,branch,out):
    try:
        audit=paired_bundle(branch,'case',partial_guest_trial=True)
        val=local_validation(tools['platon'],branch,out,'case',120)
        return dict(local_AB=val.get('validated_counts'),validation_complete=val.get('validation_complete'),
                    UNIT_discrepancies=audit['occupancy']['unit_discrepancies'],validation_dir=str(out))
    except (OSError,ValueError,RuntimeError) as exc:
        return dict(local_AB=None,validation_complete=False,validation_error=str(exc))


def finish_ordered_site(base,model_path,record,tools,control_r):
    """Compare anisotropic refinement only for a supported full-occupancy ordered addition."""
    branch=Path(model_path).parent
    m=WorkingModel(branch)
    labels=[k for b in record['branches'] for k in b.get('new',[])]
    if (record['status']!='survived_release' or not labels or record.get('UNIT_discrepancies')!={}
            or not record.get('validation_complete') or any(m.atoms[k]['part']!=0 or
                abs(m.atoms[k]['occupancy']-1)>.001 or m.atoms[k]['cartesian_tensor'] is not None for k in labels)):
        return None
    result={'selected':False,'isotropic_model':model_path}
    try:
        rows=edited_text(m,controls=[['ANIS',*labels]])
        where,metrics=settled(base,branch.parent/'ordered_anisotropic',rows,tools,cycles=16)
        a=WorkingModel(where);geom=evaluate(a,record)
        movement=max(m.length(m.at[k],image_near(m.cell,m.at[k],a.at[k])) for k in labels)
        tensors=[a.atoms[k]['cartesian_tensor'] for k in labels]
        positive=all(t is not None and np.linalg.eigvalsh(t)[0]>0 for t in tensors)
        result.update(model=str(where/'case.cif'),metrics=metrics,geometry=geom,positive_definite=positive,
                      max_site_move_A=movement)
        if positive and movement<=.10 and qualified(geom,metrics,min(control_r,record['released_metrics']['R1_observed'])):
            check=validate_trial(tools,where,branch.parent/'anisotropic_validation')
            result.update(check)
            def ab_codes(folder):
                report=json.loads((Path(folder)/'local_validation.json').read_text('utf-8-sig'))
                return Counter((s['level'],s['code']) for s in report['alerts']['alerts'] if s['level'] in ('A','B'))
            if check.get('validation_complete') and check.get('UNIT_discrepancies')=={}:
                result['selected']=not (ab_codes(check['validation_dir'])-ab_codes(record['validation_dir']))
    except (OSError,ValueError,KeyError,RuntimeError) as exc:result['error']=str(exc)
    return result


def run(base,out,tools,prior=None,stem='case',sites=None):
    base=Path(base).resolve();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=False);t=time.perf_counter()
    result=dict(status='no_supported_guest',seconds=None,trials=[],sites=[],AI_calls=0,model_adopted=False)
    try:
        model=WorkingModel(base,stem)
        sites=proposals(model,prior) if sites is None else sites
        result['sites']=[s['evidence'] for s in sites]
        if sites:
            audit=paired_bundle(base,stem,partial_guest_trial=True)
            result['source_hashes']=audit['source_sha256']
            result['source_UNIT_discrepancies']=audit['occupancy']['unit_discrepancies']
            result['source_declared_shared_carbons']=audit['occupancy']['overlapping_orbit_groups']
            src=out/'source';src.mkdir()
            for ext,path in audit['files'].items():shutil.copyfile(path,src/('case.'+ext))
            # Match native settings; refresh peaks on the actual control after convergence.
            control=out/'control';control_metrics=native(src,control,model.rows,tools,24)
            if control_metrics.get('last_abs_max_shift_esd') is None or control_metrics['last_abs_max_shift_esd']>.1:
                again=out/'control_continued'
                control_metrics=native(src,again,records((control/'case.res').read_text('latin1')),tools,30);control=again
                shift=control_metrics.get('last_abs_max_shift_esd')
                if shift is not None and .1<shift<=.5 and control_metrics.get('NPD_atoms')==0:
                    again=out/'control_final'
                    control_metrics=native(src,again,records((control/'case.res').read_text('latin1')),tools,45);control=again
            result.update(control_metrics=control_metrics,control=str(control/'case.cif'))
            if control_metrics.get('last_abs_max_shift_esd') is None or control_metrics['last_abs_max_shift_esd']>.1 or control_metrics.get('NPD_atoms')!=0:
                raise ValueError('Control refinement unstable; compare the underlying model first.')
            model=WorkingModel(control)
            result['control_validation']=validate_trial(tools,control,out/'control_validation')
            valid=proposals(model,prior)
            requested={s['key'] for s in sites}
            grid=None
            for i,site in enumerate(s for s in valid if s['key'] in requested):
                from chain_scope import density_grid
                if site['kind']=='inversion':
                    from guest_inversion import plans
                    map_dir=out/f'omit_guest_{i+1}'
                    native(src,map_dir,edited_text(model,remove=site['names']),tools,0,True)
                    site['grid']=density_grid(map_dir/'case.fcf')
                else:
                    from guest_tail import plans
                    if grid is None:
                        map_dir=out/'residual_map'
                        native(src,map_dir,model.rows,tools,0,True)
                        grid=density_grid(map_dir/'case.fcf')
                    site['grid']=grid
                for plan in plans(model,site):
                    record=trial(src,out/(str(i+1)+'_'+plan['name']),model,plan,tools,control_metrics['R1_observed'])
                    result['trials'].append(record)
            survivors=[r for r in result['trials'] if r['status']=='survived_release']
            conditional=[r for r in result['trials'] if r['status']=='restraint_dependent_candidate']
            result['status']='candidates_for_review' if survivors else 'restraint_dependent_candidates' if conditional else 'retain_control'
            if result['status']=='retain_control' and result['trials']:
                result['reason']='No trial maintained supported geometry, displacement parameters and convergence on release or relaxation.'
            if result['trials'] and all(r['status']=='failed' for r in result['trials']):
                result.update(status='needs_review',reason='Every numerical comparison failed; inspect the trial logs.')
            if not result['trials'] and valid:result['reason']='No connected density path survived geometric screening for the requested site.'
            if not valid:result['reason']='The original candidate site did not persist after control refinement.'
            for group,key in [(survivors,'review_models'),(conditional,'conditional_models')]:
                unique=[];models=[]
                for r in group:
                    branch=Path(r['model']).parent
                    candidate=WorkingModel(branch)
                    match=next((path for path,previous in unique if same_solution(candidate,previous)),None)
                    if match:
                        r['converged_to_same_sites_as']=match
                    else:
                        unique.append((r['model'],candidate))
                        r.update(validate_trial(tools,branch,branch.parent/'validation'))
                        ani=finish_ordered_site(src,r['model'],r,tools,control_metrics['R1_observed'])
                        if ani:r['ordered_anisotropic']=ani
                        models.append(ani['model'] if ani and ani['selected'] else r['model'])
                    write_json(branch.parent/'trial.json',r)
                result[key]=models
            if any(sha(p)!=audit['source_sha256'][k] for k,p in audit['files'].items()):
                raise ValueError('Source changed during comparison.')
            result['source_unchanged']=True
    except (OSError,ValueError,KeyError,RuntimeError) as exc:result.update(status='needs_review',error=str(exc))
    result['seconds']=round(time.perf_counter()-t,3)
    write_json(out/'result.json',result)
    return result

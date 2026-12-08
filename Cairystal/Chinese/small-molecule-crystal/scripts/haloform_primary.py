"""Local, fixed-host CHX3 identity and occupancy controls on a measured guest-omit map."""
from itertools import combinations, permutations
from pathlib import Path
import numpy as np

from crystal_runtime import paired_bundle, sha, write_json
from guest_paths import WorkingModel, atom_row, edited_text, image_near, native
from site_fragment_fit import site_rotations
from site_map import run as fit_map


def halogen(guest):
    names = {'chloroform':'Cl', 'chcl3':'Cl', '三氯甲烷':'Cl', '氯仿':'Cl',
             'bromoform':'Br', 'chbr3':'Br', '三溴甲烷':'Br'}
    return names.get(str(guest).strip().casefold())


def recipe(model, site, element):
    center = site['center']
    tips = [label for distance,label in site['nearby_sites']]
    known = [k for k in tips if model.atoms[k]['element'].upper() == element.upper()]
    if len(tips)!=3 or len(known)<2 or model.atoms[center]['element'].upper()!='C':
        raise ValueError('Expected a carbon with three isolated neighbours including two matching halogens.')
    group = [center,*tips]
    if any(len(site_rotations(model.cell,model.ops,model.at[k],.001))!=1 for k in group):
        raise ValueError('Resolve the actual special-site multiplicity before a general-position guest comparison.')
    def distance(a,b):
        return min(model.length(model.at[a],image_near(model.cell,model.at[a],op.apply_to_xyz(model.at[b]))) for op in model.ops)
    lengths = [distance(center,k) for k in known]
    if any(d < (1.66 if element=='Cl' else 1.81) or d > (1.90 if element=='Cl' else 2.07) for d in lengths):
        raise ValueError('The provisional carbon-halogen distances require individual assessment.')
    for k in tips:
        if any(distance(k,other)<1.65 for other in model.heavy-set(group)):
            raise ValueError('Guest touches another covalently bonded site; review the omit set.')
    # An ideal tetrahedron scaled only by the two or three current C-X bonds.
    side = float(np.median(lengths))
    corners = np.array([[1,1,1],[1,-1,-1],[-1,1,-1]]) * side / np.sqrt(3)
    template=dict(el=['C']+[element]*3,h=[1,0,0,0],edges=[[0,i] for i in (1,2,3)],
                  conformers=[[ [0.,0.,0.], *corners.tolist() ]])
    return dict(centers=[center],remove=group,template=template,
                site_basis='Three isolated neighbours; general position checked for all four sites.',
                chemical_basis=f'Supplied CH{element}3 identity; template length from current provisional C-X sites.')


def fixed_host(model, rows, host):
    isotropized=[]
    for row in rows:
        key=row[0].upper()
        if key not in host:
            continue
        site=model.atoms[key]
        tensor=site['cartesian_tensor']
        if tensor is not None and np.linalg.eigvalsh(tensor)[0]<=.001:
            isotropized.append(key)
            row[6:]=[str(max(.02,site['Ueq']))]
        indices=[2,3,4,*range(6,len(row))]
        if any(abs(float(row[j]))>=5 for j in indices):
            raise ValueError('Encoded host coordinates or ADPs need separate treatment.')
        for j in indices:
            row[j]=f'{10+float(row[j]):.7f}'
    return sorted(isotropized)


def run(base, stem, out, tools, site, guest):
    element=halogen(guest)
    if not element:
        raise ValueError('Supply the guest identity explicitly for this local comparison.')
    base,out=Path(base),Path(out)
    audit=paired_bundle(base,stem)
    model=WorkingModel(base,stem)
    rows=model.rows
    if (len(model.atoms)!=len(model.heavy) or any(a['part'] or a['residue']!='0' for a in model.atoms.values())
            or any(row[0].upper() in ('AFIX','EADP','EXYZ','SUMP') for row in rows)
            or len(next(row for row in rows if row[0]=='FVAR'))!=2):
        raise ValueError('This initial guest comparison requires a hydrogen-free model with no active disorder variables or dependent atoms.')
    sheet=recipe(model,site,element)
    sfac=next([v.upper() for v in r[1:]] for r in rows if r[0]=='SFAC')
    if not {'C','H',element.upper()}<=set(sfac):
        raise ValueError('The supplied element list does not support this guest.')
    out.mkdir(parents=True,exist_ok=False)
    write_json(out/'recipe.json',sheet)
    report=dict(status='local_density_unresolved',source_sha256=audit['source_sha256'],site=site,
                guest=guest,trials=[],model_adopted=False,
                scope='Local guest comparison with a common fixed host; release and review the host before delivery.')
    from host_copy_review import inspect as inspect_host
    report['host_copy_review']=inspect_host(model,sheet['remove'])
    evidence=fit_map(base,stem,out/'map',tools,sheet)
    poses=evidence['poses'][site['center']]
    if not poses:
        write_json(out/'result.json',report)
        return report
    report['status']='fitting_primary'
    pose=np.asarray(poses[0]['cartesian'])
    host=model.heavy-set(sheet['remove'])
    # Relate the unordered map tips to the provisional scatterers around this ASU center.
    center=model.at[site['center']]
    old_tips=sheet['remove'][1:]
    observed={}
    for k in old_tips:
        images=[image_near(model.cell,center,op.apply_to_xyz(model.at[k])) for op in model.ops]
        observed[k]=model.cart@min(images,key=lambda xyz:model.length(center,xyz))
    order=min(permutations(old_tips),key=lambda group:sum(np.sum((pose[i]-observed[k])**2) for i,k in enumerate(group,1)))
    provisional=['C',*[model.atoms[k]['element'] for k in order]]
    expected=sheet['template']['el']
    assignment_error=max(np.linalg.norm(pose[i]-observed[k]) for i,k in enumerate(order,1))
    contrasts=[]
    if (assignment_error<.65 and [e.upper() for e in provisional]!=[e.upper() for e in expected]
            and all(e.upper() in ('C','N','O',element.upper()) for e in provisional)):
        contrasts.append(('provisional_scattering',1.,11,provisional))
    contrasts.extend([('full',1.,11,expected),('free',.75,21,expected)])
    report['map_to_provisional_max_distance_A']=float(assignment_error)
    for suffix in 'GJKLMNPQSTUVWYZ':
        labels=['C1'+suffix,*[element.upper()+str(j)+suffix for j in (2,3,4)]]
        hydrogen='H1'+suffix
        possible={e.upper()+str(i)+suffix for _,_,_,els in contrasts for i,e in enumerate(els,1)}
        if not (possible|{hydrogen}).intersection(model.atoms):break
    else:raise ValueError('No available local atom labels.')
    sheet.update(major_labels=labels)
    write_json(out/'secondary_recipe.json',sheet)
    shift=pose[1:]-pose[0]
    vector=-(shift/np.linalg.norm(shift,axis=1)[:,None]).sum(axis=0)
    hydrogen_xyz=pose[0]+.98*vector/np.linalg.norm(vector)
    unit={e:sum(a['unit_cell_contribution'] for a in audit['occupancy']['atoms']
                if a['element'].upper()==e and a['label'].upper() in host) for e in sfac}
    size=len(model.ops)
    for name,q,sof,elements in contrasts:
        dest=out/name
        labels=[e.upper()+str(i)+suffix for i,e in enumerate(elements,1)]
        restraints=[]
        for j in (1,2,3):
            restraints.append(['DFIX',f'{np.linalg.norm(shift[j-1]):.4f}', '.030',labels[0],labels[j]])
        for i,j in combinations((1,2,3),2):
            restraints.append(['DANG',f'{np.linalg.norm(pose[i]-pose[j]):.4f}', '.060',labels[i],labels[j]])
        restraints.extend([['ANIS',*labels],['SIMU','.04','.08','2.5',*labels],['ISOR','.05','.10',*labels]])
        group=[]
        for i,(label,el) in enumerate(zip(labels,elements)):
            group.append(atom_row(label,sfac.index(el.upper())+1,np.linalg.solve(model.cart,pose[i]),sof,.07))
            if i==0:
                group.extend([['AFIX','3'],atom_row(hydrogen,sfac.index('H')+1,np.linalg.solve(model.cart,hydrogen_xyz),sof,-1.2),['AFIX','0']])
        trial=edited_text(model,remove=sheet['remove'],insert=group,controls=restraints,extra_fvar=q if name=='free' else None)
        counts=dict(unit)
        for e in elements+['H']:counts[e.upper()]+=size*q
        next(r for r in trial if r[0]=='UNIT')[1:]=[f'{counts[e]:.7g}' for e in sfac]
        report['host_sites_fixed']=len(host)
        report['host_converted_to_fixed_Uiso']=fixed_host(model,trial,host)
        item=dict(directory=str(dest),model=name,elements=elements)
        try:
            item['metrics']=native(out/'map/source',dest,trial,tools,48)
            fitted=WorkingModel(dest)
            item['q']=fitted.atoms[labels[0]]['occupancy']
            item['C_X_A']=[fitted.length(fitted.at[labels[0]],fitted.at[k]) for k in labels[1:]]
            item['guest_Ueq']=[fitted.atoms[k]['Ueq'] for k in labels]
        except (ValueError,OSError,KeyError) as exc:
            item['error']=str(exc)
        report['trials'].append(item)
        write_json(out/'result.json',report)
    free=report['trials'][-1]
    metrics=free.get('metrics',{})
    shift_esd=metrics.get('last_abs_max_shift_esd')
    if (metrics.get('NPD_atoms')==0 and shift_esd is not None and shift_esd<=.1 and .1<free.get('q',0)<.95
            and all(.005<u<.20 for u in free['guest_Ueq']) and 'metrics' in report['trials'][-2]
            and max(abs(d-np.linalg.norm(shift[i])) for i,d in enumerate(free['C_X_A']))<.12):
        report['status']='partial_major_for_residual_test'
        report['secondary_input']=dict(baseline=str(out/'free'),stem='case',recipe=str(out/'secondary_recipe.json'))
    else:
        report['status']='review_primary_controls'
    if any(sha(v)!=audit['source_sha256'][k] for k,v in audit['files'].items()):
        raise ValueError('Source changed during guest comparison.')
    write_json(out/'result.json',report)
    return report


def handoff(root, branches, guest, profile):
    """Test one unambiguous pocket in one candidate setting, leaving every setting available."""
    if not halogen(guest):
        return None
    from crystal_pipeline import identifier, read
    from pipeline_intake import verify_profile
    for branch in branches:
        if len(branch['possible_sites'])!=1:
            continue
        site=branch['possible_sites'][0]
        stage=identifier(branch['stage'])
        directory=root/'pipeline/session/stages'/stage
        out=root/('local_haloform_'+stage)
        record=dict(stage=stage,space_group=branch['space_group'],site=site['center'],model_adopted=False)
        try:
            if out.exists():
                prior=read(out/'result.json')
                if (prior.get('guest')!=guest or prior.get('status') not in
                        ('local_density_unresolved','partial_major_for_residual_test','review_primary_controls')
                        or any(sha(directory/('model.'+ext))!=digest for ext,digest in prior['source_sha256'].items())):
                    raise ValueError('Existing guest experiment uses a different source or identity.')
                result=prior
            else:
                result=run(directory,'model',out,verify_profile(read(profile)),site,guest)
            record.update(status=result['status'],result=str(out/'result.json'),host_sites_fixed=result.get('host_sites_fixed'))
            record['host_assignment_conflicts']=sum(len(c['discordant_roles']) for c in result.get('host_copy_review',{}).get('candidates',[]))
            if result.get('secondary_input'):
                from haloform_secondary import run as compare_secondary
                secondary=out/'secondary'
                recipe_path=out/'secondary_recipe.json'
                if secondary.exists():
                    trials=read(secondary/'result.json')
                    if (trials.get('status') not in ('local_candidates','unresolved_secondary_orientation') or
                            trials.get('recipe_sha256')!=sha(recipe_path) or
                            any(sha(out/'free'/('case.'+ext))!=digest for ext,digest in trials['source_sha256'].items())):
                        raise ValueError('Existing secondary comparison is incomplete or uses different inputs; inspect its record.')
                else:
                    trials=compare_secondary(out/'free','case',secondary,verify_profile(read(profile)),read(recipe_path))
                    trials['recipe_sha256']=sha(recipe_path)
                    write_json(secondary/'result.json',trials)
                record.update(status=trials['status'],secondary_result=str(secondary/'result.json'),
                              settled_models=[dict(directory=v['directory'],shared=v['shared'],major_q=v['major_q'],
                                                   minor_q=v['minor_q']) for v in trials['trials'] if v.get('settled')])
        except (OSError,ValueError,KeyError,RuntimeError) as exc:
            record.update(status='needs_local_review',reason=str(exc))
        return record
    return None

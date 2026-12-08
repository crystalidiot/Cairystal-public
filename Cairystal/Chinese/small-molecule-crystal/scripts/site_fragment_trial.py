"""Same-data comparison of a supplied four-arm cation on a special site."""
from collections import Counter
from pathlib import Path
from itertools import combinations
import json
import math
import shutil
import time
import numpy as np

from crystal_runtime import paired_bundle, records, sha, write_json
from guest_paths import WorkingModel, atom_row, edited_text, native, image_near
from chain_scope import density_grid
from routine_finish import read_weights
from site_fragment_fit import site_rotations
from site_arms import arms, localize


def carbon_h(origin,others):
    bond=.96 if len(others)==1 else .97
    u=np.array(others)-origin
    norm=np.linalg.norm(u,axis=1)
    if np.any(norm<.5):raise ValueError('Overlapping neighbours at a riding-H parent')
    u=u/norm[:,None]
    if len(u)==2:
        d=-u.sum(axis=0);a=np.cross(*u)
        if min(np.linalg.norm(d),np.linalg.norm(a))<.1:raise ValueError('Ambiguous CH2 geometry')
        d/=np.linalg.norm(d);a/=np.linalg.norm(a)
        return [origin+bond*(d/np.sqrt(3)+s*np.sqrt(2/3)*a) for s in (-1,1)]
    if len(u)==1:
        d=u[0];a=np.cross(np.eye(3)[np.argmin(abs(d))],d);a/=np.linalg.norm(a);b=np.cross(d,a)
        return [origin+bond*(-d/3+np.sqrt(8/9)*(a*np.cos(t)+b*np.sin(t))) for t in np.arange(3)*2*np.pi/3]
    raise ValueError('Current geometry supports only methyl and methylene H')


def prepare_model(m,sheet):
    omit=[s.upper() for s in sheet['remove']];centers=[s.upper() for s in sheet['centers']]
    if len(set(omit))!=len(omit) or not set(centers)<=set(omit) or not 1<=len(set(centers))==len(centers)<=2:
        raise ValueError('Choose one or two distinct anchors among the provisional sites to replace')
    if not set(omit)<=m.heavy or any(m.h[k] or m.atoms[k]['part'] or m.atoms[k]['residue']!='0' for k in omit):
        raise ValueError('The replaceable sites must be unhydrogenated ASU sites in PART 0, RESI 0')
    if not sheet.get('chemical_basis') or not sheet.get('site_basis'):
        raise ValueError('Provide the chemical and placement hypotheses')
    if any(a['part'] or a['residue']!='0' for a in m.atoms.values()):
        raise ValueError('Existing PART/RESI requires a separately scoped edit')
    if len(m.heavy)!=len(m.atoms) or any(r[0].upper() in {'EADP','ISOR','SIMU','RIGU','AFIX','HFIX'} for r in m.rows):
        raise ValueError('Use an unhydrogenated baseline before ADP restraints or riding groups')
    st={k:len(site_rotations(m.cell,m.ops,m.at[k],.001)) for k in centers}
    if any(n not in (2,4,8) for n in st.values()):raise ValueError('Anchor is not on a supported special site')
    occupied={a['label'].upper():a for a in m.parsed['atoms']}
    if any(abs(occupied[k]['encoded_sof']-(10+1/st[k]))>.001 for k in centers):
        raise ValueError('Evidence for one molecule per site is required; anchor occupancy is not full')
    z=float(sheet.get('z',next(r[1] for r in m.rows if r[0]=='ZERR')))
    if z<1 or not z.is_integer():raise ValueError('Invalid formula-unit convention')
    return omit,centers,st,int(z)


def template(sheet):
    mol=sheet['template'];el=mol['el'];edges=mol['edges'];hs=mol['h']
    if len(el)!=9 or len(hs)!=9 or len(edges)!=8 or any(len(e)!=2 or any(type(i) is not int or not 0<=i<9 for i in e) or e[0]==e[1] for e in edges):
        raise ValueError('Expected a connected nine-site, eight-edge molecular graph')
    topo=arms(el,edges)
    if not topo:raise ValueError('Requires four two-bond arms from a common tetrahedral center')
    c,branches=topo
    if el[c]!='N' or hs[c]!=0 or any(hs[i]!=2 or el[j] not in ('C','F','Cl','Br') or hs[j]!=(3 if el[j]=='C' else 0) for i,j in branches):
        raise ValueError('Current native branch supports quaternary ammonium with CH2 and methyl or terminal halogen')
    ideal=np.array(mol['conformers'][0],dtype=float)
    if ideal.shape!=(9,3) or not np.isfinite(ideal).all():raise ValueError('Invalid isolated molecule conformer')
    return el,edges,hs,c,ideal


def run(base,stem,out,tools,sheet):
    clock=time.perf_counter();base=Path(base);out=Path(out);out.mkdir(parents=True,exist_ok=False)
    audit=paired_bundle(base,stem);src=out/'source';src.mkdir()
    for ext,path in audit['files'].items():shutil.copy2(path,src/('case.'+ext))
    m=WorkingModel(src);omit,centers,st,z=prepare_model(m,sheet)
    el,edges,hs,central,ideal=template(sheet)
    # The supplied molecular graph and conformer are molecule-local; its frame is arbitrary.
    sfac=next([v.upper() for v in r[1:]] for r in m.rows if r[0]=='SFAC')
    if not set(e.upper() for e in el)|{'H'}<=set(sfac):raise ValueError('Chemical template conflicts with the declared element list')
    nbs=[set() for _ in el]
    for i,j in edges:nbs[i].add(j);nbs[j].add(i)
    diagonals=sorted({tuple(sorted(pair)) for ns in nbs for pair in combinations(ns,2)}-set(tuple(sorted(p)) for p in edges))
    labels={key:[e.upper()+str(i+1)+chr(65+n) for i,e in enumerate(el)] for n,key in enumerate(centers)}
    newlabels={s for group in labels.values() for s in group}
    for n in range(len(centers)):
        newlabels.update('H'+str(i+1)+chr(65+n) for i in range(sum(hs)))
    if newlabels & (set(m.atoms)-set(omit)):raise ValueError('Existing atom labels conflict with fragment/H names')
    def temperature(rows):
        kelvin=sheet.get('temperature_K')
        if kelvin is None:return rows
        if not sheet.get('temperature_source') or not 0<float(kelvin)<2000:
            raise ValueError('A measured temperature in kelvin and its source are required')
        rows=[r for r in rows if r[0].upper()!='TEMP']
        rows.insert(next(i for i,r in enumerate(rows) if r[0]=='FVAR'),['TEMP',format(float(kelvin)-273.15,'.4f')])
        return rows
    host=temperature(edited_text(m,remove=omit))
    omitted=out/'omit_map';native(src,omitted,host,tools,0,map_only=True)
    grid=density_grid(omitted/'case.fcf')
    poses={k:localize(grid,m.cart@m.at[k],el,edges,ideal) for k in centers}
    report=dict(source_hashes=audit['source_sha256'],basis=sheet['chemical_basis'],site_basis=sheet['site_basis'],
                centers=st,pose_counts={k:len(v) for k,v in poses.items()},trials=[],finalists=[],model_adopted=False)
    def save(status):
        report.update(status=status,seconds=round(time.perf_counter()-clock,3))
        write_json(out/'result.json',report)
        return report
    if not all(poses.values()):return save('terminal_density_unresolved')
    counts=Counter()
    for atom in audit['occupancy']['atoms']:
        if atom['label'].upper() not in omit:counts[atom['element'].upper()]+=atom['unit_cell_contribution']
    for key in centers:
        for e in el:counts[e.upper()]+=len(m.ops)/st[key]
        counts['H']+=sum(hs)*len(m.ops)/st[key]
    def seed(choice):
        add=[];controls=[]
        for n,k in enumerate(centers):
            group=labels[k];cart=np.array(poses[k][choice[n]]['cartesian'])
            for card,sig,pairs in [('DFIX','.025',edges),('DANG','.05',diagonals)]:
                for i,j in pairs:controls.append([card,f'{np.linalg.norm(ideal[i]-ideal[j]):.5f}',sig,group[i],group[j]])
            controls.append(['EADP',*group])
            add.append(['PART',str(-n-1)])
            for i,name in enumerate(group):
                pos=np.linalg.solve(m.cart,cart[i])
                # Allow an off-axis N test before comparing the exact special position.
                if i==central:pos=pos+np.array([.003,.002,.001])
                add.append(atom_row(name,sfac.index(el[i].upper())+1,pos,10+1/st[k],.10))
        add.append(['PART','0'])
        rows=edited_text(m,remove=omit,insert=add,controls=controls)
        for r in rows:
            if r[0]=='ZERR':r[1]=str(z)
            if r[0]=='UNIT':r[1:]=[format(0 if e=='H' else counts[e],'.6g') for e in sfac]
        return temperature(rows)
    count=max(len(p) for p in poses.values())
    choices=[tuple(i%len(poses[k]) for k in centers) for i in range(count)]
    if len(centers)==2:
        choices.extend(tuple((i+(n*2))%len(poses[k]) for n,k in enumerate(centers)) for i in range(3))
    visit=set()
    for choice in choices:
        if choice in visit:continue
        visit.add(choice);dest=out/('seed_'+str(len(visit)))
        trial=dict(directory=str(dest),choice=choice);report['trials'].append(trial)
        try:trial['metrics']=native(src,dest,seed(choice),tools,18)
        except (ValueError,OSError) as exc:trial['error']=str(exc)
    save('screened')
    keymap={s:(n,k,i) for n,k in enumerate(centers) for i,s in enumerate(labels[k])}
    def refine(folder,dest,shared,ani,relax,weight,perturb=None):
        rows=records((folder/'case.res').read_text('latin1'))
        xyz={r[0]:m.cart@np.array(r[2:5],dtype=float) for r in rows if r[0] in keymap}
        if perturb:
            group,i,j,angle=perturb
            pivot=xyz[group[i]];axis=pivot-xyz[group[central]]
            axis=axis/np.linalg.norm(axis);delta=xyz[group[j]]-pivot
            theta=math.radians(angle)
            shifted=pivot+delta*math.cos(theta)+np.cross(axis,delta)*math.sin(theta)+axis*(axis@delta)*(1-math.cos(theta))
            xyz[group[j]]=shifted
            row=next(r for r in rows if r[0]==group[j])
            row[2:5]=[f'{v:.7f}' for v in np.linalg.solve(m.cart,shifted)]
        outrows=[];counter=Counter();part=0
        hydrogen_names={'H'+str(i+1)+chr(65+n) for n in range(len(centers)) for i in range(sum(hs))}
        if any(m.h[k] for k in m.heavy-set(omit)):
            raise ValueError('Existing host hydrogens need a separately scoped AFIX editor')
        for row in rows:
            r=row.copy();key=r[0].upper()
            if key in hydrogen_names or key in ('AFIX','EADP','RIGU','ISOR','SIMU'):continue
            if key=='PART':part=int(r[1])
            if key=='UNIT':r[1:]=[format(counts[e],'.6g') for e in sfac]
            if key=='WGHT' and weight:r=['WGHT',*map(str,weight)]
            if key in ('DFIX','DANG') and any(v in keymap for v in r[1:]):
                if not relax:continue
                r[2]=str(float(r[2])*relax)
            if key=='FVAR':
                for g in labels.values():
                    outrows.append(['SIMU','.04','.08','1.8',*g])
                    if ani:outrows.extend([['ANIS',*g],['RIGU','.009','.018',*g],['ISOR','.05','.10',*g]])
            if key not in keymap:outrows.append(r);continue
            n,k,i=keymap[key]
            if shared and i==central:
                # Project onto the invariant affine subspace using the anchor stabilizer.
                frac=np.array(r[2:5],dtype=float);anchor=m.at[k]
                ops=[o for o in m.ops if m.length(anchor,image_near(m.cell,anchor,o.apply_to_xyz(anchor)))<.001]
                pos=np.mean([image_near(m.cell,anchor,o.apply_to_xyz(frac)) for o in ops],axis=0)
                r[2:5]=[f'{v:.7f}' for v in pos]
                outrows.extend([['PART','0'],r,['PART',str(-n-1)]])
            else:outrows.append(r)
            if hs[i]:
                others=[xyz[labels[k][j]] for j in sorted(nbs[i])]
                hv=carbon_h(xyz[key],others)
                outrows.append(['AFIX','3'])
                for v in hv:
                    counter[k]+=1
                    outrows.append(atom_row('H'+str(counter[k])+chr(65+n),sfac.index('H')+1,
                        np.linalg.solve(m.cart,v),float(r[5]),-1.5 if hs[i]==3 else -1.2))
                outrows.append(['AFIX','0'])
        return native(folder,dest,outrows,tools,36)
    for t in report['trials']:
        if 'metrics' not in t:continue
        original=Path(t['directory']);dest=out/('iso_'+original.name)
        try:
            _,w=read_weights((original/'case.res').read_text('latin1'))
            t['with_H']=refine(original,dest,False,False,1,w)
            t['H_directory']=str(dest)
        except (OSError,ValueError) as exc:t['H_error']=str(exc)
    qualified=sorted([t for t in report['trials'] if t.get('with_H',{}).get('NPD_atoms')==0],
                     key=lambda t:t['with_H']['R1_observed'])
    for t in qualified[:6]:
        folder=Path(t['H_directory']);dest=out/('ani_'+folder.name)
        item=dict(directory=str(dest));report['finalists'].append(item)
        try:
            _,w=read_weights((folder/'case.res').read_text('latin1'))
            item['metrics']=refine(folder,dest,False,True,1,w)
        except (OSError,ValueError) as exc:item['error']=str(exc)
    good=sorted([q for q in report['finalists'] if q.get('metrics',{}).get('NPD_atoms')==0 and
                 q['metrics'].get('last_abs_max_shift_esd') is not None and q['metrics']['last_abs_max_shift_esd']<=.12],
                key=lambda q:q['metrics']['R1_observed'])
    if not good:return save('no_settled_anisotropic_candidate')
    folder=Path(good[0]['directory']);_,weight=read_weights((folder/'case.res').read_text('latin1'))
    report['controls']=[]
    for common,scale in [(False,1),(True,1),(True,2),(True,0)]:
        dest=out/f'compare_{int(common)}_{scale}'
        item=dict(shared=common,restraint_scale=scale,directory=str(dest));report['controls'].append(item)
        try:
            item['metrics']=refine(folder,dest,common,True,scale,weight)
            shift=item['metrics'].get('last_abs_max_shift_esd')
            if shift is not None and shift>.1 and item['metrics']['NPD_atoms']==0:
                continued=dest.with_name(dest.name+'_continued')
                item['first_directory']=str(dest)
                item['metrics']=native(dest,continued,records((dest/'case.res').read_text('latin1')),tools,60)
                dest=continued;item['directory']=str(dest)
            check=paired_bundle(dest,'case');fitted=WorkingModel(dest)
            deviations=[abs(fitted.length(fitted.at[g[i]],fitted.at[g[j]])-np.linalg.norm(ideal[i]-ideal[j]))
                        for g in labels.values() for i,j in edges]
            item.update(max_bond_deviation_A=float(max(deviations)),site_occupancy={k:fitted.atoms[g[central]]['occupancy'] for k,g in labels.items()},
                        unit_discrepancies=check['occupancy']['unit_discrepancies'])
        except (ValueError,OSError,KeyError) as exc:item['error']=str(exc)
    full=next((v for v in report['controls'] if v['shared'] and v['restraint_scale']==1 and not v.get('error')),None)
    branches=arms(el,edges)[1]
    report['torsion_trials']=[]
    if full and full.get('unit_discrepancies')=={}:
        reference=Path(full['directory'])
        for anchor,g in labels.items():
            for i,j in branches:
                for angle in (-45,45):
                    dest=out/f'torsion_{g[j]}_{angle}'
                    test=dict(directory=str(dest),parent=g[i],terminal=g[j],rotation_deg=angle)
                    report['torsion_trials'].append(test)
                    try:
                        test['metrics']=refine(reference,dest,True,True,1,weight,(g,i,j,angle))
                    except (OSError,ValueError,KeyError) as exc:test['error']=str(exc)
    report['source_unchanged']=all(sha(path)==audit['source_sha256'][ext] for ext,path in audit['files'].items())
    if not report['source_unchanged']:raise ValueError('Source files changed during refinement')
    from site_pose_review import assess
    report['guidance']=assess(report,labels,el,central,arms(el,edges)[1])
    if not report['guidance'].get('working_control'):
        from site_adp_control import compare as compare_terminal_adps
        tests=compare_terminal_adps(report,labels,el,branches,out,tools)
        if tests:
            report['terminal_iso_controls']=tests
            report['guidance']['next_action']='Compare the paired terminal-Uiso trials with both anisotropic controls. Review each terminal density, geometry, shift/esd and remaining uncertainty.'
            paired=(len(tests)==2 and all(not item.get('error') and item.get('unit_discrepancies')=={}
                    and item['metrics'].get('NPD_atoms')==0 and item['metrics'].get('last_abs_max_shift_esd') is not None
                    and item['metrics']['last_abs_max_shift_esd']<=.1 for item in tests)
                    and tests[0]['metrics']['unique']==tests[1]['metrics']['unique'])
            if paired:
                report['guidance']['terminal_iso_review']=[item['directory'] for item in tests]
    report['temperature_source']=sheet.get('temperature_source')
    if report['guidance'].get('terminal_iso_review'):return save('paired_terminal_iso_review')
    return save('comparison_ready' if report['guidance'].get('working_control') else 'review_incomplete_controls')

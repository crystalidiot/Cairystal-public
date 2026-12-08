"""Look for the second orientation of a partially occupied general-position CHCl3/CHBr3."""
from itertools import combinations, permutations
from pathlib import Path
import shutil
import numpy as np

from crystal_runtime import paired_bundle, write_json, sha
from guest_paths import WorkingModel, native, atom_row
from chain_scope import density_grid
from site_fragment_fit import fit, site_rotations


def match_tips(major, coords, center, tips):
    choices=[]
    for permutation in permutations(tips):
        order=list(range(4))
        for i,j in zip(tips,permutation):order[i]=j
        xyz=np.asarray(coords)[order]
        choices.append((float(np.sqrt(np.mean(np.sum((major-xyz)**2,axis=1)))),xyz))
    return min(choices,key=lambda item:item[0])


def run(base,stem,out,tools,recipe):
    base=Path(base);out=Path(out)
    audit=paired_bundle(base,stem,partial_guest_trial=True)
    m=WorkingModel(base,stem)
    mol=recipe['template'];elements=mol['el'];group=[k.upper() for k in recipe['major_labels']]
    if (not recipe.get('chemical_basis') or len(group)!=4 or len(set(group))!=4 or not set(group)<=m.heavy
        or sorted(elements) not in (['C','Cl','Cl','Cl'],['Br','Br','Br','C'])):
        raise ValueError('Supply the chemical basis, one CHCl3/CHBr3 graph and four matching heavy-atom labels in template order.')
    center=elements.index('C');tip=[j for j in range(4) if j!=center]
    if sorted(sorted(pair) for pair in mol['edges'])!=sorted(sorted((center,j)) for j in tip):
        raise ValueError('The three halogens must bond to the same central carbon.')
    if any(m.atoms[k]['element'].upper()!=e.upper() for k,e in zip(group,elements)):
        raise ValueError('The current major orientation must already have the supplied elements.')
    if any(a['part'] or a['residue']!='0' for a in m.atoms.values()):
        raise ValueError('Begin with a single partial orientation before creating PARTs.')
    if len(site_rotations(m.cell,m.ops,m.at[group[center]],.001))!=1:
        raise ValueError('For a special site compare its actual site symmetry before choosing populations.')
    fvar=next(r for r in m.rows if r[0]=='FVAR')
    atoms={a['label'].upper():a for a in m.parsed['atoms']}
    riding={k:[] for k in group}
    parent=None
    for atom in m.parsed['atoms']:
        if atom['element'].upper()!='H':
            parent=atom['label'].upper()
        elif parent in riding:
            if atom['afix'] not in (3,13) or atom['part'] or atom['residue']!='0':
                raise ValueError('Unexpected H instruction in the guest.')
            riding[parent].append(atom)
    owner=riding[group[center]]
    if len(owner)!=1 or any(riding[group[j]] for j in tip):
        raise ValueError('The current CHX3 group needs exactly one bonded riding hydrogen on its carbon.')
    hyd=owner[0]['label'].upper()
    if (len(fvar)!=3 or not .1<float(fvar[2])<.95 or
        any(abs(atoms[k]['encoded_sof']-21)>.00001 for k in group+[hyd])):
        raise ValueError('Provide one refined partial population (FVAR 2) shared by all four atoms and its H.')
    if any(abs(a['encoded_sof'])>=15 for k,a in atoms.items() if k not in group+[hyd]):
        raise ValueError('The guest population variable must be independent of the rest of the model.')
    major=np.array([m.cart@m.at[k] for k in group])
    if any(not 1.55<np.linalg.norm(major[center]-major[j])<2.15 for j in tip):
        raise ValueError('Unwrap the bonded guest into one connected Cartesian image.')
    used=set(m.atoms)
    for s in 'BCDEFGJKLMNPQRTVWXYZ':
        minor=[e.upper()+str(i+1)+s for i,e in enumerate(elements)];minor_h='H0'+s
        if not used.intersection(minor+[minor_h]):break
    else:raise ValueError('No available SHELXL atom labels.')
    out.mkdir(parents=True,exist_ok=False);src=out/'source';src.mkdir()
    shutil.copyfile(audit['files']['hkl'],src/'case.hkl')
    native(src,out/'residual_map',m.rows,tools,0,map_only=True)
    grid=density_grid(out/'residual_map/case.fcf')
    poses=fit(grid,major[center],[np.eye(3)],mol['conformers'],elements)
    seeds=[]
    for pose in poses:
        rms,xyz=match_tips(major,pose['cartesian'],center,tip)
        if rms>.35 and np.linalg.norm(xyz[center]-major[center])<1.2 and all(match_tips(old,xyz,center,tip)[0]>.22 for old in seeds):
            seeds.append(xyz)
    report=dict(source_sha256=audit['source_sha256'],chemical_basis=recipe['chemical_basis'],seeds=len(seeds),
                labels=group,minor_labels=minor,diagnostic_host=recipe.get('site_basis'),model_adopted=False,trials=[])
    sfac=next([s.upper() for s in r[1:]] for r in m.rows if r[0]=='SFAC')
    counts={el:sum(a['unit_cell_contribution'] for a in audit['occupancy']['atoms'] if a['element'].upper()==el and
                    a['label'].upper() not in group+[hyd]) for el in sfac}
    for el in elements+['H']:counts[el.upper()]+=len(m.ops)

    # PART statements are inserted only within this guest, even with non-contiguous source labels.
    ideal=np.array(mol['conformers'][0]);inv=np.linalg.inv(m.cart)
    for rank,coords in enumerate(seeds[:3],1):
        for shared in (False,True):
            names=minor.copy()
            if shared:names[center]=group[center]
            extra=[]
            for j in tip:extra.append(['DFIX',f'{np.linalg.norm(ideal[j]-ideal[center]):.4f}', '.027',names[center],names[j]])
            for i,j in combinations(tip,2):extra.append(['DANG',f'{np.linalg.norm(ideal[j]-ideal[i]):.4f}', '.055',names[i],names[j]])
            extra.extend([['SIMU','.025','.05','3.0',*names],['ISOR','.04','.08',*[names[j] for j in tip]]])
            if shared:
                extra.append(['DFIX','.98','.02',names[center],minor_h])
                for j in tip:extra.append(['DANG',f'{np.sqrt(.98**2+np.linalg.norm(ideal[j]-ideal[center])**2+2*.98*np.linalg.norm(ideal[j]-ideal[center])/3):.3f}', '.055',minor_h,names[j]])
            hcenter=major[center] if shared else coords[center]
            v=coords[tip]-hcenter;axis=-(v/np.linalg.norm(v,axis=1)[:,None]).sum(axis=0)
            if np.linalg.norm(axis)<.1:continue
            hxyz=inv@(hcenter+.98*axis/np.linalg.norm(axis))
            addition=[['PART','2']]
            for i,n in enumerate(names):
                if i==center and shared:continue
                addition.append(atom_row(n,sfac.index(elements[i].upper())+1,inv@coords[i],-21,.1))
                if i==center:
                    addition.extend([['AFIX','3'],atom_row(minor_h,sfac.index('H')+1,hxyz,-21,-1.2),['AFIX','0']])
            if shared:
                # The minor H is distance-restrained to the shared carbon. Keep its
                # Uiso fixed to 1.2 times the starting parent Ueq for this comparison.
                addition.append(atom_row(minor_h,sfac.index('H')+1,hxyz,-21,10+1.2*m.atoms[group[center]]['Ueq']))
            addition.append(['PART','0'])
            rows=[];part=0
            for line in m.rows:
                r=list(line);k=r[0].upper()
                if k=='FVAR':rows.extend(extra)
                if k=='UNIT':r[1:]=[f'{counts[e]:.7g}' for e in sfac]
                if k in atoms:
                    want=1 if k in group+[hyd] else 0
                    if k==group[center] and shared:want=0;r[5]='11'
                    if want!=part:rows.append(['PART',str(want)]);part=want
                if k=='HKLF':rows.extend([['AFIX','0'],*addition])
                rows.append(r)
            dest=out/f'pose{rank}_shared{int(shared)}'
            item=dict(directory=str(dest),shared=shared);report['trials'].append(item)
            try:
                item['metrics']=native(src,dest,rows,tools,45)
                result=WorkingModel(dest);check=paired_bundle(dest,'case')
                item.update(major_q=result.atoms[group[tip[0]]]['occupancy'],minor_q=result.atoms[names[tip[0]]]['occupancy'],
                            unit_discrepancies=check['occupancy']['unit_discrepancies'])
                met=item['metrics']
                item['settled']=met['NPD_atoms']==0 and met.get('last_abs_max_shift_esd') is not None and met['last_abs_max_shift_esd']<=.1 and min(item['major_q'],item['minor_q'])>0
            except (OSError,ValueError,KeyError) as exc:item.update(error=str(exc),settled=False)
            write_json(out/'result.json',report)
    if any(sha(path)!=audit['source_sha256'][ext] for ext,path in audit['files'].items()):
        raise ValueError('The original baseline changed during the trials.')
    report['fixed_host_sites']=sum(all(5<float(v)<15 for v in a['row'][2:5]) for k,a in atoms.items()
                                   if k not in group+[hyd] and a['element'].upper()!='H')
    report['center_comparisons']=[]
    for a,b in zip(report['trials'][::2],report['trials'][1::2]):
        if not (a.get('settled') and b.get('settled')):continue
        separated=WorkingModel(a['directory'])
        xyz=separated.at[group[center]]-separated.at[minor[center]]
        offset=float(np.linalg.norm(separated.cart@(xyz-np.rint(xyz))))
        delta=b['metrics']['R1_observed']-a['metrics']['R1_observed']
        report['center_comparisons'].append(dict(separate=a['directory'],shared=b['directory'],
            separation_A=offset,shared_minus_split_R1=delta,major_q_range=sorted([a['major_q'],b['major_q']]),
            next_action=('Inspect a common center in the local omit map and disclose the occupancy range.'
                         if offset<.35 and abs(delta)<=.002 else 'Compare center density, geometry and anisotropic displacement before choosing.')))
    report['scope']='Local guest reconstruction on the specified host. Release and validate the entire host before final delivery.'
    report['status']='local_candidates' if any(t.get('settled') for t in report['trials']) else 'unresolved_secondary_orientation'
    write_json(out/'result.json',report)
    return report

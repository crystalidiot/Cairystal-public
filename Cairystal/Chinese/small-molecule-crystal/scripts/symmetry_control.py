"""Reversible subgroup controls on the original indices of a simple parent."""
from collections import Counter
import math
from pathlib import Path
import gemmi

from audit_occupancy import audit
from crystal_runtime import records
from crystal_session import logical_text


def choose_subgroup(parent, evidence):
    """Index-two controls in the same b-unique primitive cell. No axis change."""
    if parent.number!=14 or parent.qualifier not in {'b1','b2','b3'} or parent.centring_type()!='P':
        return None
    zones={k for k,v in evidence['by_zone'].items() if v.get('rows_gt5')}
    if zones=={'h0l','0k0'}:
        return gemmi.SpaceGroup('P -1'),gemmi.Op()
    if zones=={'0k0'}:
        name={'b1':'P c','b2':'P n','b3':'P a'}[parent.qualifier]
        return gemmi.SpaceGroup(name),gemmi.Op('x,y-1/4,z')
    if zones=={'h0l'}:
        shift={'b1':'x,y,z-1/4','b2':'x-1/4,y,z-1/4','b3':'x-1/4,y,z'}[parent.qualifier]
        return gemmi.SpaceGroup('P 21'),gemmi.Op(shift)
    return None


def coset(parent,target,shift):
    """Verify the exact transformed subgroup and derive the discarded right coset."""
    full={op.wrap().triplet():op for op in parent.operations()}
    keep={shift.inverse().combine(op).combine(shift).wrap().triplet() for op in target.operations()}
    if not keep<full.keys() or len(full)!=2*len(keep):
        raise ValueError('Subgroup does not match the original setting')
    other=next(op for k,op in full.items() if k not in keep)
    if {full[k].combine(other).wrap().triplet() for k in keep}!=full.keys()-keep:
        raise ValueError('Invalid subgroup expansion')
    return other


def riding_groups(rows, atoms):
    """Accept only explicit, complete riding groups immediately after their parent."""
    expected={13:1,23:2,43:1,93:2,137:3,147:1}
    by={a['label'].upper():a for a in atoms}
    found={}
    owner=code=None
    for r in rows:
        tag=r[0].upper()
        if tag in {'ACTA','LIST','FMAP','PLAN'}:  # SHELXL can write these before the last AFIX 0.
            continue
        if tag=='AFIX':
            if len(r)!=2:
                raise ValueError('Unsupported AFIX options')
            value=int(r[1])
            if value==0 and code and len(found[owner])==expected[code]:
                code=owner=None
            elif not code and value in expected and owner and owner not in found:
                code=value
                found[owner]=[]
            else:
                raise ValueError('Incomplete or nested AFIX group')
        elif tag in by and by[tag]['element']=='H':
            if not code or len(r)!=7 or float(r[6]) not in (-1.2,-1.5):
                raise ValueError('Non-riding or unsupported hydrogen')
            found[owner].append((code,by[tag]['xyz'],r[6]))
        elif code:
            raise ValueError('Unclosed AFIX group')
        else:
            owner=tag if tag in by else None
    if code or not found:
        raise ValueError('Missing riding hydrogen groups')
    return found


def instructions(source,parent,target,shift,*,riding=False):
    """Use fresh cell contents, original SFAC order and new ASU multiplicity. Never assume Z."""
    other=coset(parent,target,shift)
    source=Path(source)
    model=audit(source/'model.res',gemmi)
    atoms=model['atoms']
    if (model['unit_discrepancies'] or model['overlapping_orbit_groups']
            or gemmi.find_spacegroup_by_name(model['space_group'])!=parent
            or not 3<=sum(x['element']!='H' for x in atoms)<=60 or any(
                x['part'] or x['residue']!='0' or x['element']=='D' or (x['element']=='H' and not riding)
                or x['geometric_site_multiplicity']!=len(parent.operations())
                or abs(x['inferred_cif_occupancy']-1)>1e-5 for x in atoms)):
        raise ValueError('Only supported fully occupied, general, unsplit sites are eligible')
    labels={a['label'].upper() for a in atoms}
    if len(labels)!=len(atoms):
        raise ValueError('Repeated atom labels in parent structure')
    allowed=set('CELL ZERR LATT SYMM SFAC UNIT BOND L.S. TEMP WGHT FVAR ACTA LIST FMAP PLAN HKLF'.split())
    fields={}
    template=records((source/'model.res').read_text('latin1'))
    groups=riding_groups(template,atoms) if riding else {}
    for row in template:
        cmd=row[0].upper()
        if cmd in labels or (riding and cmd=='AFIX'):
            continue
        if cmd not in allowed or cmd in fields and cmd!='SYMM':
            raise ValueError('Unmodelled instruction in parent: '+cmd)
        fields[cmd]=row[1:]
    if fields['HKLF']!=['4'] or len(fields['FVAR'])!=1 or len(fields['CELL'])!=7:
        raise ValueError('Only standard untwinned HKLF 4 and a single scale are supported')
    cell=gemmi.UnitCell(*map(float,fields['CELL'][1:]))
    if not cell.is_compatible_with_spacegroup(target,.01):
        raise ValueError('Subgroup metric mismatch')
    symbols=[v.upper() for v in fields['SFAC']]
    if len(set(symbols))!=len(symbols) or {a['element'] for a in atoms}-set(symbols):
        raise ValueError('Unexpected scattering list')
    counts=model['modeled_unit_cell_composition']
    rows=[['CELL',*fields['CELL']],['ZERR',str(len(target.operations())),*fields['ZERR'][1:]],
          ['LATT','1' if target.is_centrosymmetric() else '-1']]
    if not target.is_centrosymmetric():
        rows.append(['SYMM',target.operations().sym_ops[1].triplet().upper()])
    rows.extend([['SFAC',*symbols],['UNIT',*[format(counts.get(s,0),'.6g') for s in symbols]]])
    if 'TEMP' in fields:
        rows.append(['TEMP',*fields['TEMP']])
    rows.extend([['BOND'],['L.S.','10'],['ANIS'],['WGHT',*fields['WGHT']],['FVAR',*fields['FVAR']]])
    names=Counter()
    mapping={}
    # Distinct deterministic perturbations prevent a perfectly symmetric starting
    # orbit from remaining stationary. There are no reference coordinates.
    h_counts={}
    for j,atom in enumerate(a for a in atoms if a['element']!='H'):
        el=atom['element']
        mapping[atom['label']]=[]
        for copy,op in enumerate([gemmi.Op(),other]):
            xyz=shift.apply_to_xyz(op.apply_to_xyz(atom['xyz']))
            if copy:
                v=gemmi.Position(*(math.sin((j+1)*k) for k in (1.1,1.7,2.3)))
                offset=cell.fractionalize(v*(.015/v.length()))
                xyz=[x+y for x,y in zip(xyz,offset)]
            names[el]+=1
            name=el+str(names[el])
            if len(name)>4:
                raise ValueError('Subgroup atom label exceeds four characters')
            mapping[atom['label']].append(name)
            rows.append([name,str(symbols.index(el)+1),*[f'{x:.8f}' for x in xyz],'11.0','0.04'])
            group=groups.get(atom['label'].upper())
            if group:
                h_counts[name.upper()]=len(group)
                rows.append(['AFIX',str(group[0][0])])
                origin=shift.apply_to_xyz(op.apply_to_xyz(atom['xyz']))
                for _,point,u in group:
                    moved=shift.apply_to_xyz(op.apply_to_xyz(point))
                    # Use the same perturbation on H as on the heavy site, including inversion.
                    pos=[a+b-c for a,b,c in zip(xyz,moved,origin)]
                    names['H']+=1
                    rows.append(['H'+str(names['H']),str(symbols.index('H')+1),
                                 *[f'{x:.8f}' for x in pos],'11.0',u])
                rows.append(['AFIX','0'])
    if any(counts.get(k,0)!=names[k]*len(target.operations()) for k in symbols):
        raise ValueError('Cell population changed in subgroup expansion')
    rows.extend([['ACTA'],['LIST','4'],['FMAP','2'],['PLAN','50'],['HKLF','4']])
    basis=dict(parent=parent.xhm(),target=target.xhm(),origin_change=shift.triplet(),
               coset_representative=other.triplet(),site_labels=mapping,cell_contents=counts,
               z_convention='ASU formula bookkeeping only',perturb_second_copy_A=.015,
               cycles=10,weights=fields['WGHT'],no_index_transform=True)
    if riding:
        basis['hydrogen_counts']=h_counts
    return 'TITL isolated lower-symmetry control\n'+logical_text(rows),basis

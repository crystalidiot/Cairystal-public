"""Choose connected asymmetric-unit representatives using the saved native bond table."""
from collections import defaultdict, deque
from itertools import product
import math
from pathlib import Path
import re

import gemmi
from crystal_runtime import records, sha, write_json
from residue_sites import atom_records


def separation(cell, a, b):
    return cell.orthogonalize(gemmi.Fractional(*(x-y for x,y in zip(a,b)))).length()


def nearest(cell, ops, point, target):
    """Closest equivalent point in the full cell metric, retaining identity on a tie."""
    best=separation(cell,point,target)
    chosen=gemmi.Op()
    reciprocal=cell.reciprocal().parameters[:3]
    for op in ops:
        image=op.apply_to_xyz(point)
        delta=[a-b for a,b in zip(target,image)]
        rounded=[round(v) for v in delta]
        bound=min(best,separation(cell,[x+n for x,n in zip(image,rounded)],target))+.000001
        ranges=[range(math.ceil(x-bound*r),math.floor(x+bound*r)+1) for x,r in zip(delta,reciprocal)]
        if math.prod(map(len,ranges))>10000:
            raise ValueError('Assembly needs a reduced-cell nearest-image review')
        for shift in product(*ranges):
            d=separation(cell,[x+n for x,n in zip(image,shift)],target)
            if d<best-.0001:
                best=d
                chosen=op.translated([n*op.DEN for n in shift])
    return chosen,best


def symops(block):
    for prefix,op_tag,id_tag in [('_space_group_symop_','operation_xyz','id'),('_symmetry_equiv_pos_','as_xyz','site_id')]:
        values=list(block.find_values(prefix+op_tag))
        if values:
            keys=list(block.find_values(prefix+id_tag)) or list(map(str,range(1,len(values)+1)))
            if len(set(keys))!=len(values):raise ValueError('Ambiguous CIF operation numbering')
            return {k:gemmi.Op(gemmi.cif.as_string(v)) for k,v in zip(keys,values)}
    raise ValueError('Assembly needs explicit space-group operations')


def image_code(code,ops):
    if code=='.':return gemmi.Op()
    m=re.fullmatch(r'(\d+)(?:_(\d{3}))?',code)
    if not m or m[1] not in ops:raise ValueError('Unresolved CIF bond symmetry code '+code)
    op=ops[m[1]]
    return op.translated([(int(x)-5)*op.DEN for x in (m[2] or '555')])


def layout(cif,res):
    block=gemmi.cif.read_file(str(cif)).sole_block()
    rows=records(Path(res).read_text('latin1'))
    sites=atom_records(rows)
    cell=gemmi.UnitCell(*map(float,next(r[2:] for r in rows if r[0].upper()=='CELL')))
    ops=symops(block)
    coords={k:s['xyz'] for k,s in sites.items()}
    # Check actual representatives, not just periodic equivalence, when reopening files.
    from crystal_runtime import cif_tolerance,number
    atom_rows=list(block.find(['_atom_site_label','_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z']))
    if not sites or {r[0].upper() for r in atom_rows}!=set(sites) or len(atom_rows)!=len(sites):
        raise ValueError('Assembly could not pair CIF and RES site identities')
    for label,x,y,z in atom_rows:
        if any(abs(number(v)-p)>cif_tolerance(v) for v,p in zip((x,y,z),coords[label.upper()])):
            raise ValueError('Saved CIF and RES representatives differ at '+label)
    edges=[]
    def add(a,b,op,d):
        pa,pb=sites[a]['part'],sites[b]['part']
        if pa and pb and pa!=pb:return
        image=op.apply_to_xyz(coords[b])
        if abs(separation(cell,coords[a],image)-d)>.025:
            raise ValueError('Native bond symmetry and length disagree for '+a+' '+b)
        direct=(separation(cell,image,coords[b])<.001 or
                separation(cell,op.inverse().apply_to_xyz(coords[a]),coords[a])<.001)
        edges.append((a,b,op,d,direct))
    bonds=list(block.find(['_geom_bond_atom_site_label_1','_geom_bond_atom_site_label_2','_geom_bond_distance']))
    columns=[list(block.find_values('_geom_bond_site_symmetry_'+i)) or ['.']*len(bonds) for i in ('1','2')]
    for idx,(left,right,value) in enumerate(bonds):
        a,b=left.upper(),right.upper()
        add(a,b,image_code(columns[0][idx],ops).inverse().combine(image_code(columns[1][idx],ops)),number(value))
    heavy={k for k,s in sites.items() if s['element'] not in ('H','D')}
    if not heavy:raise ValueError('No identified non-hydrogen site for assembly')
    if not bonds and len(heavy)>1:
        # Multiple isolated ions are possible. A plausible covalent contact in
        # the absence of the native bond table needs an explicit output run.
        from itertools import combinations
        for a,b in combinations(sorted(heavy),2):
            if sites[a]['part'] and sites[b]['part'] and sites[a]['part']!=sites[b]['part']:continue
            _,distance=nearest(cell,ops.values(),coords[a],coords[b])
            cutoff=sum(gemmi.Element(sites[k]['element'].capitalize()).covalent_r for k in (a,b))+.20
            if distance<cutoff:
                raise ValueError('Missing native bond table for a possible bonded pair '+a+' '+b+'; request BOND and ACTA')
    connected={key for a,b,_,_,_ in edges for key in (a,b)}
    parent=None
    for k,s in sites.items():
        if k in heavy:
            parent=k
        elif k not in connected:
            # SHELXL BOND often omits riding hydrogens from the published loop.
            riding=s['afix'] and parent and (s['part'],s['number'])==(sites[parent]['part'],sites[parent]['number'])
            if riding:
                options=[parent]
            else:
                options=[h for h in heavy if not (s['part'] and sites[h]['part'] and s['part']!=sites[h]['part'])]
            matches=[]
            for h in options:
                radius=gemmi.Element(sites[h]['element'].capitalize()).covalent_r
                d=separation(cell,coords[k],coords[h])
                op=gemmi.Op()
                if not riding or not .55<=d<=radius+.55:
                    op,d=nearest(cell,ops.values(),coords[k],coords[h])
                if .55<=d<=radius+.55:matches.append((d,h,op))
            matches.sort(key=lambda item:item[:2])
            if not matches or len(matches)>1 and matches[1][0]-matches[0][0]<.12:
                raise ValueError('Hydrogen parent ambiguous during assembly: '+k)
            d,h,op=matches[0]
            add(h,k,op,d)
    # Preserve existing local bonds first. Closing edges may lead into a symmetry
    # mate (a special-position molecule or a periodic network) rather than a new site.
    roots={k:k for k in sites}
    def root(k):
        while k!=roots[k]:
            roots[k]=roots[roots[k]]
            k=roots[k]
        return k
    tree=defaultdict(list)
    for a,b,op,_,direct in sorted(edges,key=lambda e:not e[4]):
        ra,rb=root(a),root(b)
        if ra!=rb:
            if direct:op=gemmi.Op()
            roots[rb]=ra
            tree[a].append((b,op))
            tree[b].append((a,op.inverse()))
    grouped=defaultdict(list)
    for k in sites:grouped[root(k)].append(k)
    groups=sorted(grouped.values(),key=lambda g:-sum(k in heavy for k in g))
    transforms={}
    anchor=None
    for group in groups:
        start=next((k for k in group if k in heavy),group[0])
        transforms[start]=gemmi.Op()
        queue=deque([start])
        while queue:
            a=queue.popleft()
            for b,op in tree[a]:
                if b not in transforms:
                    transforms[b]=transforms[a].combine(op)
                    queue.append(b)
        centres=[transforms[k].apply_to_xyz(coords[k]) for k in group if k in heavy]
        if not centres:raise ValueError('Unassigned hydrogen fragment')
        centre=[sum(axis)/len(centres) for axis in zip(*centres)]
        if anchor is None:anchor=centre
        else:
            pack,_=nearest(cell,ops.values(),centre,anchor)
            for k in group:transforms[k]=pack.combine(transforms[k])
    placed={k:op.apply_to_xyz(coords[k]) for k,op in transforms.items()}
    # A stabilizer of a special site can have nonidentity rotation but identical coordinates.
    changed=[k for k in sites if separation(cell,placed[k],coords[k])>.0001]
    cross=sum(separation(cell,placed[b],transforms[a].combine(op).apply_to_xyz(coords[b]))>.025 for a,b,op,_,_ in edges)
    return rows,sites,cell,transforms,dict(status='requires_assembly' if changed else 'assembled',
        independent_sites=len(sites),components=len(groups),moved_sites=len(changed),
        symmetry_continuation_bonds=cross,operations={k:transforms[k].triplet() for k in changed})


def require_saved(folder,stem):
    folder=Path(folder)
    cif,res=[folder/(stem+'.'+ext) for ext in ('cif','res')]
    proof=layout(cif,res)[-1]
    if proof['moved_sites']:
        raise ValueError('Saved model still requires assembly; see assembled_model.py and rerun finish on the selected native stage')
    return dict(proof,cif_sha256=sha(cif),res_sha256=sha(res))


def rotate_adp(values,op,cell):
    """SHELX Uij -> fractional covariance -> symmetry rotation -> SHELX Uij."""
    u,v,w,yz,xz,xy=values
    tensor=((u,xy,xz),(xy,v,yz),(xz,yz,w))
    reciprocal=cell.reciprocal().parameters[:3]
    mat=[[op.rot[i][j]/op.DEN*reciprocal[j]/reciprocal[i] for j in range(3)] for i in range(3)]
    return [sum(mat[i][k]*tensor[k][l]*mat[j][l] for k in range(3) for l in range(3))
            for i,j in ((0,0),(1,1),(2,2),(1,2),(0,2),(0,1))]


def assembled_ins(rows,sites,cell,transforms):
    from shelx_input_preflight import render_records
    atom_by_row={id(s['row']):k for k,s in sites.items()}
    eq={r[1].upper():gemmi.Op(''.join(r[2:])) for r in rows if r[0].upper()=='EQIV'}
    output=[]
    for row in rows:
        key=atom_by_row.get(id(row))
        card=row[0].upper().split('_')[0]
        if key is not None:
            op=transforms[key]
            if op.triplet()!='x,y,z':
                if max(map(abs,sites[key]['xyz']))>=5 or len(row) not in (7,12):
                    raise ValueError('Assembly needs review of encoded coordinates or atom parameters at '+key)
                row=row.copy()
                row[2:5]=[f'{v:.8f}' for v in op.apply_to_xyz(sites[key]['xyz'])]
                if len(row)==12:
                    values=list(map(float,row[6:]))
                    if max(map(abs,values))>=1:raise ValueError('Encoded ADP needs review at '+key)
                    row[6:]=[f'{v:.8f}' for v in rotate_adp(values,op,cell)]
        elif card=='HTAB' and len(row)>1:
            if len(row)!=3 or row[1].upper() not in sites:raise ValueError('Review scoped HTAB before assembly')
            donor=row[1].upper()
            base,sep,qual=row[2].upper().partition('_$')
            if base not in sites or (sep and '$'+qual not in eq):raise ValueError('Review HTAB acceptor symmetry before assembly')
            old=eq['$'+qual] if sep else gemmi.Op()
            relative=transforms[donor].combine(old).combine(transforms[base].inverse())
            suffix=''
            if relative.triplet()!='x,y,z':
                name=next((n for n,v in eq.items() if v.triplet()==relative.triplet()),None)
                if name is None:
                    name='$'+str(max([int(n[1:]) for n in eq]+[0])+1)
                    eq[name]=relative
                    output.append(['EQIV',name,relative.triplet()])
                suffix='_'+name
            row=['HTAB',row[1],base+suffix]
        elif card not in {'EQIV','SYMM','SFAC'}:
            if any('_$' in v for v in row) or card in {'MOVE','FRAG','FEND','BLOC','SAME','NCSY','RTAB'}:
                raise ValueError('Review symmetry references in '+row[0]+' before assembling this model')
            if card in {'DFIX','DANG','SADI','EADP','EXYZ','FLAT','CHIV','BIND','FREE','MPLA','CONF'}:
                labels=[v.upper() for v in row[1:] if not re.fullmatch(r'[+-]?[\d.]+',v)]
                if any(k not in sites for k in labels) or '_' in row[0]:
                    raise ValueError('Review scoped restraint '+row[0]+' before assembly')
                groups=[labels[i:i+2] for i in range(0,len(labels),2)] if card in {'DFIX','DANG','SADI'} else [labels]
                if any(len({transforms[k].triplet() for k in group})>1 for group in groups):
                    raise ValueError('Assembly changes the reference frame of '+row[0]+'; transform this restraint explicitly')
        if card=='HKLF':
            if not any(r[0].upper()=='ACTA' for r in rows):output.append(['ACTA'])
            output.append(['LIST','4'])
        if card!='LIST':output.append(row)
    return 'TITL Assembled asymmetric unit\n'+render_records(output)


def check_trial(source,result,stem,planned,initial,final):
    from crystal_runtime import REFLECTION_TAGS,number
    from routine_finish import match_riding_h
    from residue_sites import audit_key
    key=lambda data:{audit_key(a):a for a in data['occupancy']['atoms']}
    old,new=key(initial),key(final)
    rows,sites,cell,transforms,_=planned
    aftertext=(result/(stem+'.res')).read_text('latin1')
    beforetext=(result/(stem+'.ins')).read_text('latin1')
    new_sites=atom_records(records(aftertext))
    if old.keys()!=new.keys() or initial['source_sha256']['hkl']!=final['source_sha256']['hkl']:
        raise ValueError('Assembly changed independent identities or measured reflections')
    expected={}
    shifts={}
    for k,a in old.items():
        b=new[k]
        if (any(a[f]!=b[f] for f in ('element','part','geometric_site_multiplicity'))
                or abs(a['inferred_cif_occupancy']-b['inferred_cif_occupancy'])>.015
                or sites[k]['afix']!=new_sites[k]['afix']
                or float(sites[k]['row'][5])!=float(new_sites[k]['row'][5])):
            raise ValueError('Assembly changed site parameters at '+k)
        expected[k]=dict(a,xyz=transforms[k].apply_to_xyz(a['xyz']))
        shifts[k]=separation(cell,expected[k]['xyz'],b['xyz'])
        u0=list(map(float,sites[k]['row'][6:]))
        u1=list(map(float,new_sites[k]['row'][6:]))
        if len(u0)==6:u0=rotate_adp(u0,transforms[k],cell)
        if len(u0)!=len(u1) or any(abs(x-y)>max(.009,.16*abs(x)) for x,y in zip(u0,u1)):
            raise ValueError('Assembly changed displacement parameters at '+k)
    exchanges=[]
    if max(shifts.values())>.1:
        exchanges=match_riding_h(beforetext,aftertext,expected,new,shifts,lambda a,b:separation(cell,a['xyz'],b['xyz']))
    if max(shifts.values())>.1:raise ValueError('Native assembly refinement moved a site beyond 0.10 Å')
    def factors(folder):
        block=gemmi.cif.read_file(str(folder/(stem+'.fcf'))).sole_block()
        return {tuple(r[:3]):tuple(number(v) for v in r[3:6]) for r in map(list,block.find(REFLECTION_TAGS))}
    f0,f1=factors(source),factors(result)
    if f0.keys()!=f1.keys():raise ValueError('Assembly changed the FCF reflection indices')
    # LIST 4 prints scaled observations to finite precision; the input HKL is
    # independently required to be byte-for-byte identical above.
    denominator=sum(v[1]**2 for v in f0.values())
    observed_scale=sum(v[1]*f1[k][1] for k,v in f0.items())/denominator if denominator else 1.
    if abs(observed_scale-1)>.0001 or any(abs(observed_scale*x-y)>.011+.0000001*abs(x)
            for k in f0 for x,y in zip(f0[k][1:],f1[k][1:])):
        raise ValueError('LIST 4 observations or uncertainties differ beyond rounding/scale tolerance')
    norm=sum(v[0]**2 for v in f0.values())
    relative=math.sqrt(sum((f0[k][0]-f1[k][0])**2 for k in f0)/norm) if norm>0 else math.inf
    r0,r1=[audit['gate']['metrics']['R1_observed'] for audit in (initial,final)]
    if relative>.005 or abs(r0-r1)>.0005:
        raise ValueError(f'Assembly trial requires review: relative F² RMS={relative:.6g}, R1={r0} -> {r1}')
    return dict(relative_F2_rms=relative,observed_list4_scale_ratio=observed_scale,R1_before=r0,R1_after=r1,max_shift_A=max(shifts.values()),
                identical_hkl=True,reflection_count=len(f0),equivalent_hydrogen_matches=exchanges)


def prepare(source,directory,stem,executable,timeout,audit):
    from crystal_runtime import paired_bundle
    from run_crystal_stage import run
    from types import SimpleNamespace
    source,directory=Path(source),Path(directory)
    planned=layout(source/(stem+'.cif'),source/(stem+'.res'))
    before=planned[-1]
    directory.mkdir()
    write_json(directory/'plan.json',before)
    if not before['moved_sites']:
        hashes=audit['source_sha256'] if audit else {ext:sha(source/(stem+'.'+ext)) for ext in ['res','cif']}
        return source,dict(before,res_sha256=hashes['res'],cif_sha256=hashes['cif'])
    if not executable:raise ValueError('Assembly needs the configured SHELXL executable')
    if audit is None:audit=paired_bundle(source,stem)
    ins=directory/(stem+'.ins')
    ins.write_text(assembled_ins(*planned[:4]),encoding='ascii')
    result=directory/'native'
    args=SimpleNamespace(ins=ins,hkl=source/(stem+'.hkl'),fab=audit['files'].get('fab'),output=result,stem=stem,
                         executable=executable,timeout=timeout,reason='Save symmetry-equivalent assembled sites and recalculate native RES/CIF/FCF')
    from contextlib import redirect_stdout
    with (directory/'stage.log').open('w',encoding='utf-8') as log,redirect_stdout(log):
        if run(args):raise ValueError('Assembly native run failed; see '+str(result/'attempt.json'))
    final=paired_bundle(result,stem)
    if final['gate']['review_reasons'] and set(final['gate']['review_reasons'])-set(audit['gate']['review_reasons']):
        raise ValueError('Assembly introduced a refinement warning: '+str(final['gate']['review_reasons']))
    checks=check_trial(source,result,stem,planned,audit,final)
    proof=require_saved(result,stem)
    proof.update(trial=checks,sites_relocated=before['moved_sites'])
    write_json(directory/'verified.json',proof)
    return result,proof

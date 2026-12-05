"""Emit a placed SHELXL solvent residue or hydrogenate and refine existing residues."""
import argparse
import collections
import itertools
import json
import math
import re
import tempfile
from pathlib import Path

import gemmi
from audit_occupancy import audit, decode_sof
from crystal_runtime import new_directory, records, sha, write_json
from residue_sites import atom_records, audit_key, identity
from shelx_input_preflight import render_records

ASSETS=Path(__file__).resolve().parents[1]/'assets'
LIB=json.loads((ASSETS/'resi_solvents.json').read_text('utf-8'))['solvents']
ALIASES=json.loads((ASSETS/'common_disorder_solvents.json').read_text('utf-8'))['aliases']
H_COUNTS={13:1,23:2,33:3,43:1,83:1,137:3,147:1}


def template(name):
    key=name.strip().lower()
    key=ALIASES.get(key,key)
    if key in LIB:return LIB[key]
    for item in LIB.values():
        if item['residue_class']==key.upper():return item
    raise ValueError('Unknown solvent: '+name)


def cell_from(rows):
    return gemmi.UnitCell(*map(float,next(r[2:] for r in rows if r[0].upper()=='CELL')))


def geometry_check(item,points,cell):
    if len(points)!=len(item['atoms']) or any(len(p)!=3 or not all(math.isfinite(float(v)) for v in p) for p in points):
        raise ValueError('One finite fractional coordinate triple per template heavy atom required')
    bonds={tuple(pair) for pair in item['bonds']}
    for i,j in itertools.combinations(range(len(points)),2):
        d=cell.find_nearest_pbc_image(gemmi.Fractional(*points[i]),gemmi.Fractional(*points[j]),0).dist()
        if (i,j) in bonds:
            target=math.dist(item['atoms'][i]['xyz_A'],item['atoms'][j]['xyz_A'])
            if abs(d-target)>.38:raise ValueError(f'Review mapped bond {i+1}-{j+1}: {d:.3f} A, template {target:.3f}')
        elif d<gemmi.Element(item['atoms'][i]['element']).covalent_r+gemmi.Element(item['atoms'][j]['element']).covalent_r+.1:
            raise ValueError(f'Unexpected contact within residue between template sites {i+1} and {j+1}')


def block(model,name,number,points=None,origin=None,part=0,sof=11):
    rows=records(Path(model).read_text('latin1'));sites=atom_records(rows)
    if not 1<=number<=9999 or any(s['number']==number for s in sites.values()):
        raise ValueError('Choose a new nonzero RESI number')
    spec=template(name);cell=cell_from(rows)
    sfac=[s.upper() for s in next(r[1:] for r in rows if r[0].upper()=='SFAC')]
    if (origin is None)==(points is None):raise ValueError('Supply measured fractional sites or one explicit fractional origin for the ideal starting pose')
    if points is None:
        points=[]
        for a in spec['atoms']:
            delta=cell.fractionalize(gemmi.Position(*a['xyz_A']))
            points.append([u+v for u,v in zip(origin,delta)])
    geometry_check(spec,points,cell)
    free=[float(v) for row in rows if row[0].upper()=='FVAR' for v in row[1:]]
    if not math.isfinite(sof) or not 0 < decode_sof(sof,free) <= 1:
        raise ValueError('Choose a physical site occupation factor using an existing FVAR if applicable')
    lines=[['AFIX','0'],['RESI',str(number),spec['residue_class']],['PART',str(part)]]
    for a,point in zip(spec['atoms'],points):
        if a['element'].upper() not in sfac:raise ValueError('Element missing from model SFAC: '+a['element'])
        lines.append([a['label'],str(sfac.index(a['element'].upper())+1),*[f'{x:.7f}' for x in point],f'{sof:.6f}','0.04'])
    return render_records(lines+[['PART','0'],['RESI','0']])


def insert_fragment(model, fragment, number):
    """Insert before HKLF in a copy, accepting only unambiguous heavy-element UNIT counts."""
    source=Path(model)
    text=source.read_text('latin1')
    active=records(text)
    unit=next(r for r in active if r[0].upper()=='UNIT')
    sfac=next(r for r in active if r[0].upper()=='SFAC')
    if len(unit)!=len(sfac) or not all(re.fullmatch('[A-Za-z]{1,2}',s) for s in sfac[1:]):
        raise ValueError('A simple element SFAC and matching UNIT are required for insertion')
    def replace_card(content,card,replacement,insert=False):
        matches=list(re.finditer(r'(?mi)^'+card+r'[ \t]+[^\n]*',content))
        if len(matches)!=1 or '=' in matches[0].group().partition('!')[0]:
            raise ValueError('Review ambiguous or continued '+card+' before inserting a solvent')
        m=matches[0]
        return content[:m.start()]+replacement+content[m.start() if insert else m.end():]
    placed=replace_card(text,'HKLF',fragment,insert=True)
    before=audit(source,gemmi)
    with tempfile.TemporaryDirectory() as folder:
        tmp=Path(folder)/'fragment.ins';tmp.write_text(placed,'latin1')
        after=audit(tmp,gemmi)
    if after['overlapping_orbit_groups']!=before['overlapping_orbit_groups']:
        raise ValueError('Review overlapping symmetry orbits at the proposed fragment location')
    added=[a for a in after['atoms'] if audit_key(a).endswith('_'+str(number))]
    if not added or any(not 0 < a['inferred_cif_occupancy'] <= 1.00001 for a in added):
        raise ValueError('Review the SOF and special-position multiplicity of the proposed fragment')
    elements={a['element'].upper() for a in added}
    for idx,element in enumerate(sfac[1:],1):
        if element.upper() not in elements:continue
        def inventory(audit_result):
            return sum(a['unit_cell_contribution'] for a in audit_result['atoms'] if a['element'].upper()==element.upper())
        old,new=inventory(before),inventory(after)
        if min(abs(float(unit[idx])-v) for v in (old,new))>.02:
            raise ValueError('Unresolved UNIT inventory for '+element+'; use the separate fragment and review the formula')
        unit[idx]=f'{new:.8g}'
    return replace_card(placed,'UNIT',' '.join(unit))


def requests(rows,path,groups,explicit,hydroxyl):
    sites=atom_records(rows);cell=cell_from(rows);out={}
    account=audit(path,gemmi)
    physical={audit_key(a):a for a in account['atoms']}
    def add(key,code):
        if key not in sites or sites[key]['element'] in {'H','D'} or code not in H_COUNTS:raise ValueError('Unknown heavy site or unsupported riding mode: '+key)
        if key in out and out[key]!=code:raise ValueError('Incompatible H plans for '+key)
        out[key]=code
    if groups is None:
        groups=[]
        for number,cls in dict((s['number'],s['class']) for s in sites.values() if s['number']).items():
            try:template(cls)
            except ValueError:continue
            groups.append(dict(number=number,solvent=cls))
    for g in groups:
        number=g['number'];spec=template(g['solvent'])
        names=g.get('labels',[a['label'] for a in spec['atoms']])
        if not 1<=number<=9999 or len(names)!=len(spec['atoms']) or len(set(n.upper() for n in names))!=len(names):raise ValueError('Invalid or incomplete RESI mapping')
        keys=[identity(n,number) for n in names]
        mapped=[sites[k] for k in keys]
        if len({s['part'] for s in mapped if s['part']})>1:raise ValueError('Map each mutually exclusive PART separately')
        if any(sites[k]['element']!=a['element'].upper() for k,a in zip(keys,spec['atoms'])):raise ValueError('Template to observed element mismatch')
        if 'labels' not in g and set(keys)!={k for k,s in sites.items() if s['number']==number and s['element'] not in {'H','D'}}:raise ValueError('Supply an explicit ordered heavy-site map for mixed or split residues')
        geometry_check(spec,[physical[k]['xyz'] for k in keys],cell)
        for key,a in zip(keys,spec['atoms']):
            if a['hfix'] is not None:add(key,a['hfix'])
    for h in explicit:add(h['site'].upper(),int(h['hfix']))
    if not out:raise ValueError('No recognised residue or explicit H-parent plan supplied')
    # Match existing H using native AFIX parent and residue. Free H is ambiguous.
    children=collections.defaultdict(list);parent=None
    for key,s in sites.items():
        if s['element'] not in {'H','D'}:parent=key;continue
        if s['afix']>0 and parent and sites[parent]['number']==s['number'] and sites[parent]['part']==s['part']:
            children[parent].append(key)
        else:
            for k in out:
                a=sites[k]
                if a['number']!=s['number'] or a['part'] and s['part'] and a['part']!=s['part']:continue
                if cell.find_nearest_pbc_image(gemmi.Fractional(*physical[k]['xyz']),gemmi.Fractional(*physical[key]['xyz']),0).dist()<1.4:
                    raise ValueError('Review explicit hydrogen near '+k+' before placing new H')
    todo={};expected={}
    for k,code in out.items():
        expected[k]=H_COUNTS[code];found=len(children[k])
        if found==expected[k]:continue
        if found:raise ValueError('Partial hydrogen set at '+k)
        if code in (83,147) and not hydroxyl:raise ValueError('Missing O-H at '+k+'; inspect donor environment and enable --hydroxyl for a rotating OH trial')
        a=physical[k]
        if sites[k]['part']==0:
            for other,s in sites.items():
                if s['number']!=sites[k]['number'] or not s['part'] or s['element'] in {'H','D'}:continue
                limit=gemmi.Element(s['element']).covalent_r+gemmi.Element(sites[k]['element']).covalent_r+.35
                coords=[gemmi.Fractional(*physical[name]['xyz']) for name in (k,other)]
                if cell.find_nearest_pbc_image(*coords,0).dist()<limit:
                    raise ValueError('Shared PART 0 H parent adjacent to a split site needs geometry review: '+k)
        if a['geometric_site_multiplicity']!=a['general_multiplicity']:raise ValueError('Special-position H parent requires symmetry-specific construction: '+k)
        todo[k]=code
    return sites,physical,todo,expected,children


def prepare(path,groups=None,explicit=(),hydroxyl=False,*,paired_output=False):
    path=Path(path);text=path.read_text('latin1');rows=records(text)
    if any(r[0].upper().split('_')[0]=='HFIX' for r in rows):
        raise ValueError('Existing HFIX generators: refine the source INS once, then use its explicit RES to avoid adding H twice')
    sites,physical,todo,expected,children=requests(rows,path,groups,explicit,hydroxyl)
    sfac=next(r for r in rows if r[0].upper()=='SFAC');unit=next(r for r in rows if r[0].upper()=='UNIT')
    if not all(re.fullmatch('[A-Za-z]{1,2}',v) for v in sfac[1:]) or len(unit)!=len(sfac):raise ValueError('Simple SFAC/UNIT required for H accounting')
    if todo:
        if not any(v.upper()=='H' for v in sfac[1:]):sfac.append('H');unit.append('0')
        idx=[s.upper() for s in sfac].index('H')
        old=sum(a['unit_cell_contribution'] for a in physical.values() if a['element'].upper()=='H')
        target=old+sum(physical[k]['unit_cell_contribution']*H_COUNTS[c] for k,c in todo.items())
        if min(abs(float(unit[idx])-v) for v in [old,target])>.02:raise ValueError('Input UNIT hydrogen count conflicts with scoped H plan; review solvent inventory')
        unit[idx]=f'{target:.8g}'
        first=next(i for i,r in enumerate(rows) if r[0].upper() in {'FVAR','RESI'} or r[0].upper()==next(iter(sites.values()))['label'])
        rows[first:first]=[['HFIX',str(c),k] for k,c in todo.items()]
    # The paired continuation needs both a CIF and an Fo²/Fc² table. A working INS
    # from an interactive session may have requested neither.
    output_controls={}
    if paired_output:
        list_cards=[r for r in rows if r[0].upper()=='LIST']
        if len(list_cards)>1:raise ValueError('Check conflicting LIST cards before residue continuation')
        old_list=list_cards[0][1:].copy() if list_cards else None
        added_acta=not any(r[0].upper()=='ACTA' for r in rows)
        if list_cards:
            if not old_list or old_list[0]!='4':list_cards[0][1:]=['4']
        else:rows.insert(-1,['LIST','4'])
        if added_acta:rows.insert(-1,['ACTA'])
        output_controls=dict(source_LIST=old_list,added_ACTA=added_acta)
        for row in rows:
            if row[0].upper() in {'L.S.','CGLS'} and len(row)>1 and float(row[1])==0:
                row[1]='10'
                output_controls['geometry_only_to_refinement']={'command':row[0],'from':0,'to':10}
    native='TITL Cairystal residue-aware refinement\n'+render_records(rows)+'END\n'
    return native,dict(source_sha256=sha(path),added=todo,expected=expected,
                       output_controls=output_controls,
                       preserved_existing={k:v for k,v in children.items() if v})


def refine(args):
    from run_crystal_stage import run as native_run
    from types import SimpleNamespace
    from crystal_runtime import paired_bundle
    out=new_directory(args.output);spec=json.loads(Path(args.plan).read_text('utf-8-sig')) if args.plan else {}
    try:
        source=Path(args.model)
        def execute(ins, stage, reason):
            options=SimpleNamespace(executable=args.shelxl,ins=str(ins),hkl=args.hkl,fab=getattr(args,'fab',None),output=str(stage),stem='model',reason=reason,timeout=args.timeout)
            if native_run(options):raise ValueError(f'SHELXL did not complete; inspect {stage}/attempt.json')
        existing_generators=any(r[0].upper().split('_')[0]=='HFIX' for r in records(source.read_text('latin1')))
        if existing_generators:
            execute(source,out/'materialized','Expand pre-existing native HFIX generators once')
            source=out/'materialized/model.res'
        native,record=prepare(source,spec.get('groups'),spec.get('hydrogens',()),args.hydroxyl,paired_output=True)
        record.update(input_sha256=sha(args.model),materialized_existing_hfix=existing_generators)
        record['hkl_sha256']=sha(args.hkl);write_json(out/'hydrogen_plan.json',record)
        inp=out/'prepared.ins';inp.write_text(native,'ascii')
        stage=out/'refined'
        execute(inp,stage,'Native scoped H continuation with original measured intensities')
        final=stage/'model.res'
        _,_,left,_,children=requests(records(final.read_text('latin1')),final,spec.get('groups'),spec.get('hydrogens',()),True)
        if left:raise ValueError('Expected H missing after native refinement: '+str(sorted(left)))
        acc={audit_key(a):a for a in audit(final,gemmi)['atoms']}
        cell=cell_from(records(final.read_text('latin1')))
        for parent in record['expected']:
            for key in children[parent]:
                coords=[gemmi.Fractional(*acc[name]['xyz']) for name in (parent,key)]
                if not .65 < cell.find_nearest_pbc_image(*coords,0).dist() < 1.3:
                    raise ValueError('Review H-parent distance: '+key)
                if abs(acc[parent]['inferred_cif_occupancy']-acc[key]['inferred_cif_occupancy'])>.001:
                    raise ValueError('Hydrogen/parent occupancy mismatch: '+key)
        bundle=paired_bundle(stage,'model')
        result=dict(status='refined_and_paired',stage=str(stage),expected_H_sites=sum(record['expected'].values()),added_H_sites=sum(H_COUNTS[c] for c in record['added'].values()),metrics=bundle['gate']['metrics'],hkl_unchanged=sha(stage/'model.hkl')==record['hkl_sha256'])
        if not result['hkl_unchanged']:raise ValueError('HKL changed during continuation')
    except Exception as exc:
        write_json(out/'result.json',dict(status='needs_review',reason=str(exc)));raise
    write_json(out/'result.json',result);return result


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    sub.add_parser('list')
    t=sub.add_parser('template');t.add_argument('solvent');t.add_argument('--model',required=True);t.add_argument('--number',required=True,type=int);t.add_argument('--output',required=True)
    t.add_argument('--into-model',action='store_true',help='Write a new full SHELXL input with the fragment inserted before HKLF and heavy-atom UNIT updated')
    sources=t.add_mutually_exclusive_group(required=True);sources.add_argument('--origin',nargs=3,type=float);sources.add_argument('--coordinates',help='JSON fractional triples, ordered as the template atom list')
    t.add_argument('--part',type=int,default=0);t.add_argument('--sof',type=float,default=11)
    r=sub.add_parser('refine')
    for k in ['model','hkl','output']:r.add_argument('--'+k,required=True)
    r.add_argument('--shelxl');r.add_argument('--profile')
    r.add_argument('--finish',action='store_true',help='Continue the paired output through the standard complete workflow')
    r.add_argument('--review',help='Chemistry/H review JSON required by complete');r.add_argument('--data-dir')
    report_mode=r.add_mutually_exclusive_group()
    report_mode.add_argument('--local-only',action='store_true');report_mode.add_argument('--authorize-iucr-upload',action='store_true')
    r.add_argument('--fab');r.add_argument('--plan');r.add_argument('--hydroxyl',action='store_true');r.add_argument('--timeout',type=float,default=180)
    a=p.parse_args()
    if a.command=='list':
        catalog={key:{'class':v['residue_class'],'labels':[s['label'] for s in v['atoms']],
                      'zh':v['zh'],'formula':v['formula']} for key,v in LIB.items()}
        try:print(json.dumps(catalog,ensure_ascii=False,indent=2))
        except UnicodeEncodeError:print(json.dumps(catalog,indent=2))
        return
    if a.command=='template':
        points=json.loads(Path(a.coordinates).read_text('utf-8-sig')) if a.coordinates else None
        content=block(a.model,a.solvent,a.number,points,a.origin,a.part,a.sof)
        if a.into_model:content=insert_fragment(a.model,content,a.number)
        with Path(a.output).open('x',encoding='latin1') as f:f.write(content)
    else:
        if a.finish and not (a.review and a.profile):p.error('--finish requires --profile and --review')
        if not a.finish and (a.authorize_iucr_upload or a.local_only):p.error('Report flags require --finish')
        if not a.shelxl and a.profile:
            a.shelxl=json.loads(Path(a.profile).read_text('utf-8-sig'))['tools']['shelxl']['path']
        if not a.shelxl:p.error('Supply --shelxl or a machine --profile')
        result=refine(a)
        if a.finish:
            from complete_candidate import run,exit_status
            from types import SimpleNamespace
            args=SimpleNamespace(input=result['stage'],output=Path(a.output)/'finish',profile=a.profile,review=a.review,stem='model',data_dir=a.data_dir or Path(a.model).resolve().parent,max_weight_updates=4,timeout=a.timeout,local_only=a.local_only,authorize_iucr_upload=a.authorize_iucr_upload)
            finished=run(args)
            result.update(finish_status=finished['status'],finish_record=str(args.output/'result.json'),full_delivery_complete=finished['full_delivery_complete'])
            if not finished['full_delivery_complete']:
                result['next_evidence']=finished.get('next_evidence') or finished.get('checkpoint') or str(args.output/'result.json')
                result['finish_reason']=finished.get('reason') or finished.get('finish_status')
            write_json(Path(a.output)/'result.json',result)
            print(json.dumps(result,ensure_ascii=False))
            return exit_status(finished,a.local_only)
        print(json.dumps(result,ensure_ascii=False))
if __name__=='__main__':raise SystemExit(main())


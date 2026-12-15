"""Screen an averaged, unsplit chain before asking for a chemical graph.

Cairystal D 0.58 inspired the correlated axes and alternative signs. Here each
proposal goes to SHELXL; a trial is never a space-group or bond-order decision.
"""
from itertools import product
from pathlib import Path
import math
import time

import gemmi
import numpy as np

from audit_occupancy import audit
from common_disorder import graph_model, pos
from crystal_runtime import records, sha, write_json
from crystal_session import logical_text
from hypothesis_native import refine, scalar, valid
from structure_diagnostics import nearest_images, structure


def coherent_paths(graph, axes):
    """Only an uninterrupted internal path. A sign change is not a new axis."""
    unseen=set(axes)
    while unseen:
        first=min(unseen,key=lambda k:(-axes[k][0],k))
        component={first}
        todo=[first]
        while todo:
            k=todo.pop()
            for n in sorted((graph[k] & unseen) - component):
                if abs(axes[n][1] @ axes[k][1])>=.60:
                    component.add(n)
                    todo.append(n)
        unseen-=component
        ends=sorted(k for k in component if len(graph[k]&component)==1)
        if not 2<=len(component)<=6 or len(ends)!=2:
            continue
        path=[ends[0]]
        while len(path)<len(component):
            [k]=(graph[path[-1]]&component)-set(path)
            path.append(k)
        yield path


def options(atoms,graph,periodic,xyz):
    eig={k:np.linalg.eigh(a['cartesian_tensor']) for k,a in atoms.items()}
    middle=float(np.median([np.mean(w) for w,v in eig.values()]))
    axes={}
    for k,(w,v) in eig.items():
        if (k in periodic or atoms[k]['element']!='C' or len(graph[k])!=2 or
                any(atoms[n]['element']!='C' for n in graph[k])):
            continue
        if w[0]>.002 and w[2]>max(.085,2.2*middle,1.45*w[1]) and w[2]-w[1]>.045:
            axes[k]=(float(w[2]-w[1]),v[:,2])
    def distance(k,n):
        return float(np.linalg.norm(xyz[k]-xyz[n]))
    for core in coherent_paths(graph,axes):
        # Compare one-site extensions only when a short flanking bond and
        # independent broadening point to an overlooked turn in the chain.
        paths=[core]
        for end in (core[0],core[-1]):
            [other]=graph[end]-set(core)
            if other in axes and len(core)<6 and distance(end,other)<1.44:
                paths.append([other]+core if end==core[0] else core+[other])
        for part in paths:
            if not graph[part[0]]-set(part) or not graph[part[-1]]-set(part):
                continue
            [a]=graph[part[0]]-set(part)
            [b]=graph[part[-1]]-set(part)
            path=[a,*part,b]
            if len(set(path))!=len(path) or periodic.intersection(path):
                continue
            lengths=[distance(i,j) for i,j in zip(path,path[1:])]
            if not (1.16<min(lengths)<1.44 and max(lengths)<1.73):
                continue
            # An internal path in a ring requires an explicit chemical model.
            from common_disorder import component
            if b in component(graph,a,cut={a,part[0]}):
                continue
            yield dict(core=core,sites=part,path=path,lengths=lengths,
                       axes={k:axes[k][1].tolist() for k in part},
                       variance={k:axes[k][0] for k in part})


def placements(plan,xyz,initial=.55):
    """Rank directions without fitting; preserve the weighted Cartesian centroid."""
    sites=plan['sites']
    offsets={k:np.array(plan['axes'][k])*np.clip(math.sqrt(plan['variance'][k]),.20,.74)
             for k in sites}
    path=plan['path']
    for tail in product((1,-1),repeat=len(sites)-1):
        signs=[1,*tail]
        pair=[]
        penalty=0.
        for factor in (2*(1-initial),-2*initial):
            trial={k:xyz[k]+sign*factor*offsets[k] for k,sign in zip(sites,signs)}
            coords=np.array([trial.get(k,xyz[k]) for k in path])
            for stride,target in ((1,1.52),(2,2.5)):
                lengths=np.linalg.norm(coords[stride:]-coords[:-stride],axis=1)
                penalty+=float(np.sum((lengths-target)**2))/stride**2
            pair.append(trial)
        yield penalty,signs,pair


def discover(source):
    b,cell,ops,raw,parsed=structure(source/'model.cif',source/'model.res')
    atoms,graph,periodic=graph_model(b,cell,raw)
    allowed=set('CELL ZERR LATT SYMM SFAC UNIT BOND L.S. TEMP WGHT FVAR ACTA LIST FMAP PLAN HKLF'.split())
    rows=records((source/'model.res').read_text('latin1'))
    if (len(atoms)!=len(raw) or len(parsed['atoms'])!=len(raw) or
            any(r[0].upper() not in allowed|atoms.keys() for r in rows)
            or [r[1:] for r in rows if r[0]=='HKLF']!=[['4']]
            or [len(r) for r in rows if r[0]=='FVAR']!=[2] or
            any(a['res_context_status']!='matched' or a['part'] or a['residue']!='0' or
                a['encoded_sof']!=11 or a['occupancy']!=1 or a['cartesian_tensor'] is None
                or a['element'] not in ('C','N','O','S','F','Cl','Br') for a in raw)):
        return []
    xyz={k:np.array(pos(cell,a)) for k,a in atoms.items()}
    proposals=[]
    for plan in options(atoms,graph,periodic,xyz):
        if any(im['symmetry']!='x,y,z' or any(im['translation']) or im['distance']<1.16
               for k in plan['path'] for a in raw
               for im in nearest_images(cell,ops,atoms[k]['xyz'],a['xyz'],1.83)):
            continue
        for score,signs,pair in sorted(placements(plan,xyz),key=lambda item:item[0])[:2]:
            branches=[{k:list(cell.fractionalize(gemmi.Position(*v))) for k,v in row.items()} for row in pair]
            proposals.append(dict(plan,score=score,signs=signs,branches=branches))
    # Spend the budget on one local region, testing the core and wider scopes.
    if not proposals:
        return []
    same=[t for t in proposals if t['core']==proposals[0]['core']]
    return sorted(same,key=lambda t:(len(t['sites']),t['score']))[:4]


def instructions(text,proposal,renamed,hcodes,mult,cycles=45):
    raw=records(text)
    names=proposal.get('sites',[])
    path=proposal.get('path',[])
    labels={r[0].upper() for r in raw}|set(renamed.values())
    stems=[f'C{i}' for i in range(1,100) if all(f'C{i}{s}' not in labels for s in 'AB')]
    links={n:[stem+'A',stem+'B'] for n,stem in zip(names,stems)}
    if len(links)!=len(names):
        raise ValueError('No unique SHELX labels')
    [symbols]=[r[1:] for r in raw if r[0].upper()=='SFAC']
    from riding_evidence import COUNTS
    htotal=sum(COUNTS[v] for v in hcodes.values())
    mapping={k:v for k,v in renamed.items() if k not in names}
    rows=[]
    for row in raw:
        cmd=row[0].upper()
        if cmd in names or cmd in ('L.S.','PLAN','ACTA','LIST','FMAP'):
            continue
        if cmd=='UNIT':
            row[1+[t.upper() for t in symbols].index('H')]=str(htotal*mult)
        if cmd=='FVAR':
            rows.append(['L.S.',str(cycles)])
            for k,code in hcodes.items():
                for target in links[k] if k in links else [mapping[k]]:
                    rows.append(['HFIX',str(code),target])
        if cmd=='FVAR' and names:
            rows.extend([['ANIS'],*(['SIMU','.04',*pair] for pair in links.values())])
            for stride,esd in ((1,'.025'),(2,'.05')):
                for i,j in zip(path,path[stride:]):
                    rows.append(['SADI',esd,*[links[k][arm] if k in links else mapping[k]
                                             for arm in (0,1) for k in (i,j)]])
            row=row+['0.55']
        if cmd=='HKLF':
            for arm,positions in enumerate(proposal.get('branches',[])):
                rows.append(['PART',str(arm+1)])
                for k in names:
                    original=next(r for r in raw if r[0].upper()==k)
                    rows.append([links[k][arm],original[1],*[f'{u:.8f}' for u in positions[k]],
                                 ('21' if arm==0 else '-21'),'.065'])
            if names:
                rows.append(['PART','0'])
            rows.extend([['LIST','4'],['ACTA'],['FMAP','2'],['PLAN','50']])
        rows.append([mapping.get(token.upper(),token) for token in row])
    return 'TITL Local chain control, unconfirmed\n'+logical_text(rows),links


def inspect(folder,plan,labels,links,hcodes):
    """Verify group identity, H inheritance, nonbonded contacts and both paths."""
    from disorder_native import children
    from riding_evidence import COUNTS, angle
    from structure_diagnostics import res_records
    account=audit(folder/'model.res',gemmi)
    items={a['label'].upper():a for a in account['atoms']}
    grouped=children(res_records(folder/'model.res'))
    st=gemmi.read_small_structure(str(folder/'model.cif'))
    sites={s.label.upper():s for s in st.sites}
    if (len(sites)!=len(st.sites) or sites.keys()!=items.keys() or account['unit_discrepancies']
            or account['overlapping_orbit_groups'] or len(items)!=len(account['atoms'])):
        raise ValueError('Site inventory, orbits or UNIT changed')
    def label(k,arm):
        return links[k][arm] if k in links else labels[k]
    expected={label(k,arm) for k in labels for arm in (0,1)}
    if expected!=grouped.keys():
        raise ValueError('Missing or unexpected non-H sites')
    xyz={k:np.array(list(st.cell.orthogonalize(a.fract))) for k,a in sites.items()}
    for k in labels:
        pair=links.get(k,[labels[k]])
        if abs(sum(sites[v].occ for v in pair)-1)>.001:
            raise ValueError('Site population changed: '+k)
        for arm,t in enumerate(pair):
            part=arm+1 if k in links else 0
            token=(21,-21)[arm] if part else 11
            if (items[t]['part']!=part or items[t]['effective_encoded_sof']!=token or
                    sites[t].element.name.upper()!=items[t]['element'].upper() or
                    len(grouped[t])!=COUNTS.get(hcodes.get(k),0)):
                raise ValueError('Unexpected PART, element or H count: '+k)
            for h in grouped[t]:
                n=h['label'].upper()
                if (h['part']!=part or h['afix']!=hcodes[k] or items[n]['effective_encoded_sof']!=token
                    or abs(sites[n].occ-sites[t].occ)>.001 or sites[n].element.name!='H'
                    or not .80<np.linalg.norm(xyz[n]-xyz[t])<1.15):
                    raise ValueError('H inheritance or position changed: '+n)
    total=sum(COUNTS[c] for c in hcodes.values())
    result=dict(H_weighted=total,H_sites=sum(len(v) for v in grouped.values()),
                branch_H=sum(len(grouped[t]) for pair in links.values() for t in pair))
    if not links:
        return result
    separation={k:float(np.linalg.norm(xyz[a]-xyz[b])) for k,(a,b) in links.items()}
    path=plan['path']
    bonds=[]
    eligible=set(links)
    for arm in (0,1):
        order=[label(k,arm) for k in path]
        lengths=[float(np.linalg.norm(xyz[x]-xyz[y])) for x,y in zip(order,order[1:])]
        for j,k in enumerate(path[1:-1],1):
            t=order[j]
            neighbors={order[j-1],order[j+1]}
            theta=angle(*(xyz[a]-xyz[t] for a in sorted(neighbors)))
            if not (97<theta<122 and all(1.41<=r<=1.63 for r in lengths[j-1:j+1])):
                eligible.discard(k)
            for n,a in sites.items():
                if n not in expected:
                    continue
                for hit in nearest_images(st.cell,st.spacegroup.operations(),list(sites[t].fract),list(a.fract),1.82):
                    same=hit['symmetry']=='x,y,z' and not any(hit['translation'])
                    if same and (n in neighbors or items[n]['part']==2-arm):
                        continue
                    raise ValueError('Unexpected nonbonded contact: '+t+' '+n)
        bonds.append(lengths)
    suspect=[dict(arm=i+1,pair=[label(path[j],i),label(path[j+1],i)],A=round(d,4))
             for i,row in enumerate(bonds) for j,d in enumerate(row) if not 1.40<=d<=1.62]
    return dict(result,bonds_A=bonds,separation_A=separation,review_bonds=suspect,
                possible_CH2=sorted(eligible))


def rejection(row,control):
    if not valid(row,control['metrics']) or row['metrics']['observed']!=control['metrics']['observed']:
        return 'Incomplete, unstable or changed reflection counts'
    if not (.10<row['fraction']['value']<.90 and 0<row['fraction']['su']<=.08):
        return 'Population at boundary or too uncertain'
    g=row['geometry']
    if any(not .26<d<2.40 for d in g['separation_A'].values()):
        return 'Unresolved or very widely separated sites'
    if any(not 1.24<=d<=1.68 for group in g['bonds_A'] for d in group):
        return 'Implausible chain geometry'
    if any(k not in g['possible_CH2'] for k in row.get('branch_CH2',[])):
        return 'New geometry no longer supports CH2 in both parts'
    if (row['metrics']['wR2']>=control['metrics']['wR2']-.001 or
            row['metrics']['R1_observed']>=control['metrics']['R1_observed']-.0005):
        return 'No joint fit improvement over equal-H control'
    if max(abs(row['dmin']),abs(row['dmax']))>max(abs(control['dmin']),abs(control['dmax']))+.15:
        return 'Residual extrema worsened'
    return None


def rank(row):
    bad=row['geometry']['review_bonds']
    return (len(bad),sum(max(1.40-p['A'],p['A']-1.62) for p in bad),row['metrics']['wR2'])


def compare(source,out,ps,software,plans,report):
    from assembled_model import prepare, require_saved
    from chemistry_handoff import short_labels
    from conditional_setting import verify_weights
    from hypothesis_trials import validate
    from riding_evidence import propose
    from working_decision import classify_alerts
    account=audit(source/'model.res',gemmi)
    labels=short_labels(account['atoms'])
    report['labels']=labels
    avoid={k for p in plans for k in p['path']}
    support=propose(source,account)
    codes={k:q['hfix'] for k,q in support['groups'].items()
           if k not in avoid and q['element']=='C' and not q.get('extension')}
    if not codes:
        raise ValueError('Insufficient common carbon hydrogen geometry')
    report['unassigned_initial']=support['unassigned']
    raw=(source/'model.res').read_text('latin1')
    [weights]=[r[1:] for r in records(raw) if r[0]=='WGHT']
    mult=account['general_multiplicity']
    source_stats=report['initial']
    trials=report['trials']
    def one(name,plan,hcodes,reference=None):
        row=dict(name=name,sites=plan.get('sites',[]),signs=plan.get('signs',[]),
                 hcodes=hcodes,branch_CH2=sorted(set(hcodes)&set(plan.get('sites',[]))))
        trials.append(row)
        try:
            text,links=instructions(raw,plan,labels,hcodes,mult)
            row.update(links=links,control=reference['name'] if reference else None)
            dest=out/name
            row.update(refine(source,dest,text,software,'Unconfirmed ADP group trial with matched H policy'))
            verify_weights(dest,weights)
            if (not valid(row,source_stats) or row['metrics']['observed']!=source_stats['observed']
                    or row['nparams']>=row['metrics']['unique'] or row['hkl_sha256']!=report['hashes']['hkl']):
                raise ValueError('Unstable trial, changed observations or insufficient data')
            row['geometry']=inspect(dest,plan,labels,links,hcodes)
            if reference:
                row['fraction']=scalar(dest,'FVAR',2)
                if reference['geometry']['H_weighted']!=row['geometry']['H_weighted']:
                    raise ValueError('Unequal hydrogen populations')
                row['held']=rejection(row,reference)
        except (ValueError,OSError,KeyError,RuntimeError,IndexError,TypeError) as exc:
            row['held']=str(exc)
        write_json(out/'progress.json',report)
        return row

    control=one('single',{},codes)
    if control.get('held'):
        raise ValueError('Single-site control needs review: '+control['held'])
    if (control['metrics']['R1_observed']>source_stats['R1_observed']+.001 or
            control['metrics']['wR2']>source_stats['wR2']+.002):
        raise ValueError('Common riding-H control worsened the starting fit')
    tested=[]
    for i,plan in enumerate(plans):
        row=one('split_'+str(i+1),plan,codes,control)
        if not row.get('held'):
            tested.append((row,plan))
    if not tested:
        raise ValueError('No split survived geometry and same-data checks')
    best,plan=min(tested,key=lambda pair:rank(pair[0]))
    report['starting_pair']=[control['name'],best['name']]
    # Only unambiguous CH2 environments in BOTH refined parts get a separate H test.
    add=best['geometry']['possible_CH2']
    if add:
        expanded=dict(codes,**{k:23 for k in add})
        same=one('single_H',{},expanded)
        if not same.get('held'):
            extra=one('split_H',plan,expanded,same)
            if not extra.get('held'):
                if (extra['metrics']['R1_observed']<=best['metrics']['R1_observed']+.0005
                        and extra['metrics']['wR2']<=best['metrics']['wR2']+.0002
                        and len(extra['geometry']['review_bonds'])<=len(best['geometry']['review_bonds'])
                        and abs(extra['fraction']['value']-best['fraction']['value'])<.06):
                    control,best=same,extra
                else:
                    extra['held']='Branch hydrogens worsened fit, geometry or population stability'
    report.update(comparison_pair=[control['name'],best['name']],fraction=best['fraction'],
                  pending_chain_H=sorted(avoid-set(best['hcodes'])),sites=best['sites'])
    for tag,item,hypothesis in [('before',control,{}),('after',best,plan)]:
        folder,proof=prepare(Path(item['path']),out/(tag+'_assembly'),'model',software['shelxl'],150,None)
        require_saved(folder,'model')
        if sha(folder/'model.hkl')!=report['hashes']['hkl']:
            raise ValueError('Measured HKL changed')
        final=validate(out/tag,folder,ps,software,None,'chain_axis',
            'Provisional local comparison only. Incomplete H model. Verify bond orders, '
            'geometry and composition before use. '+('Two linked conformations with SADI and local SIMU.'
            if hypothesis else 'Single-site comparison.'))
        report[tag]=final
        block=gemmi.cif.read_file(str(Path(final['paired'])/'model.cif')).sole_block()
        for side in ('min','max'):
            final['d'+side]=gemmi.cif.as_number(block.find_value('_refine_diff_density_'+side) or '?')
            if not math.isfinite(final['d'+side]):
                raise ValueError('Missing residual density after assembly')
        verify_weights(folder,weights)
        final['other_AB']=classify_alerts(final)
        final['geometry']=inspect(folder,hypothesis,labels,item['links'],item['hcodes'])
        final['moved']=proof.get('sites_relocated',0)
        from refinement_gate import assess
        gate=assess(folder,'model')
        final['metrics']=gate['metrics']
        if (gate['review_reasons'] or not gate['execution_complete'] or
                final['geometry']['H_weighted']!=control['geometry']['H_weighted'] or
                not valid(dict(item,metrics=final['metrics'],dmin=final['dmin'],dmax=final['dmax']),source_stats) or
                gate['metrics']['unique']!=source_stats['unique'] or gate['metrics']['observed']!=source_stats['observed']):
            raise ValueError('Final data or convergence mismatch')
        if hypothesis:
            final['fraction']=scalar(folder,'FVAR',2)
            warning=rejection(dict(item,**{k:final[k] for k in ('metrics','fraction','geometry','dmin','dmax')}),report['before'])
            if warning or abs(final['fraction']['value']-item['fraction']['value'])>.015:
                raise ValueError(warning or 'Population changed after assembly')
    report.update(status='candidate_for_review',partial=True,reason=None)


def eligible(c):
    m=c.get('metrics') or {}
    return bool((c.get('initial_review') or {}).get('sha256') and c.get('hydrogen_sites')==0
                and 8<=(c.get('atom_sites') or 0)<=80 and m.get('isotropic_nonH_atoms')==0
                and m.get('NPD_atoms')==0 and not m.get('duplicate_atom_labels')
                and .09<=(m.get('R1_observed') or 0)<.18
                and isinstance(m.get('last_abs_max_shift_esd'),(float,int))
                and 0<=m['last_abs_max_shift_esd']<=.20)


def trial(root,ps,c):
    from crystal_pipeline import checked,identifier,read
    from pipeline_intake import unlinked
    from first_model_trial import absence_screen
    from crystal_runtime import paired_bundle
    started=time.perf_counter()
    source=unlinked(root/'session/stages'/identifier(c['stage']))
    review=unlinked(source/'initial_review.json')
    if sha(review)!=c['initial_review']['sha256']:
        raise ValueError('Changed initial review')
    hashes={ext:sha(unlinked(source/('model.'+ext))) for ext in ['res','lst','cif','hkl','ins','fcf']}
    recorded=read(review)['source_hashes']
    if (hashes['hkl']!=ps['intake']['inputs']['hkl']['sha256'] or
            any(recorded['model.'+k]!=hashes[k] for k in ('res','lst','cif'))):
        raise ValueError('Initial model or observations changed')
    plans=discover(source)
    if not plans:
        return None
    group=gemmi.find_spacegroup_by_name(c['space_group'])
    if not group or gemmi.read_small_structure(str(source/'model.cif')).spacegroup!=group:
        return None
    absence=absence_screen(source,group)
    if absence['above_5sigma']:
        return None
    verified=paired_bundle(source,'model')['occupancy']
    if (verified['unit_discrepancies'] or verified['overlapping_orbit_groups'] or
            any(a['geometric_site_multiplicity']!=a['general_multiplicity'] for a in verified['atoms'])):
        return None
    software=checked(root,ps)
    out=root/'first_model_trial'
    out.mkdir()
    report=dict(kind='chain_axes',source=c['stage'],space_group=c['space_group'],hashes=hashes,
        initial=c['metrics'],plans=plans,trials=[],absence_screen=absence,status='needs_review',
        model_adopted=False,official_upload=False,scientific_acceptance=False,omit_applied=False)
    try:
        compare(source,out,ps,software,plans,report)
    except (ValueError,OSError,TypeError,KeyError,RuntimeError,IndexError) as exc:
        report['reason']=str(exc)
    report['seconds']=round(time.perf_counter()-started,3)
    checked(root,ps)
    if any(sha(source/('model.'+k))!=v for k,v in hashes.items()):
        raise ValueError('Initial files changed during local chain screening')
    report['source_unchanged']=True
    path=out/'comparison.json'
    write_json(path,report)
    probe=dict(status=report['status'],source=c['stage'],space_group=c['space_group'],
               record=str(path),sha256=sha(path),seconds=report['seconds'],reason=report.get('reason'),
               kind='chain_axes',absence_screen=absence)
    if report['status']=='candidate_for_review':
        after=report['after']
        probe.update(candidate=after['paired'],metrics=after['metrics'],local_counts=after['counts'],
                     alerts=[a['code']+a['level'] for a in after['AB']],
                     hydrogen=dict(count=after['geometry']['H_weighted']),
                     decision=dict(issues=['partial_chain','bond_order','incomplete_hydrogen'],
                        sites=report['sites'],other_AB=after['other_AB'],
                        split_check=dict(primary=after['fraction'],branch_H=after['geometry']['branch_H'],
                            review_bonds=after['geometry']['review_bonds'],pending_H=report['pending_chain_H'],
                            single_R1=report['before']['metrics']['R1_observed'])))
    return probe

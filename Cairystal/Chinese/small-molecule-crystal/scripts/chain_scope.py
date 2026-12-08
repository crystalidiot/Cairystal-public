"""Try alternate saturated-chain paths in a native omit map, including shared ends."""
from pathlib import Path
import math
import re
import time
import gemmi
import numpy as np

from common_disorder import graph_model, h_groups, pos
from crystal_runtime import write_json, sha
from disorder_native import model


def segment(base,stem='case'):
    from structure_diagnostics import structure,res_records
    native=Path(base)/(stem+'.res')
    parsed=res_records(native)
    labels=[a['label'].upper() for a in parsed['atoms']]
    if len(labels)!=len(set(labels)) or any(r[0].upper() in ('TWIN','BASF','ABIN') or r[0].startswith('+') for r in parsed['rows']):
        return []
    groups,_=h_groups(parsed)
    if sum(bool(g and g[0]['afix'] in (23,33,137)) for g in groups.values())<3:return []
    block, cell, ops, rows, parsed=structure(Path(base)/(stem+'.cif'),native)
    atoms={a['label'].upper():a for a in rows}
    by, g, periodic = graph_model(block, cell, list(atoms.values()))
    h, _ = h_groups(parsed)
    xyz = {k: np.array(pos(cell,a)) for k,a in by.items()}
    def eligible(k):
        a = by[k]
        return (k not in periodic and a['element'].upper()=='C' and a['part']==0 and
                a['residue']=='0' and a['encoded_sof']==11 and a['occupancy']==1 and
                len(g[k]) in (1,2) and len(h[k]) in (2,3) and
                all(t['afix'] in (23,33,137) for t in h[k]) and
                a.get('cartesian_tensor') is not None and
                all(op.triplet()=='x,y,z' or cell.find_nearest_pbc_image(gemmi.Fractional(*a['xyz']),
                    gemmi.Fractional(*op.apply_to_xyz(a['xyz'])),0).dist()>.1 for op in ops))
    candidates=[]
    for end in sorted(k for k in g if len(g[k])==1 and eligible(k)):
        path=[end]
        while len(path)<24:
            nxt=g[path[-1]]-set(path)
            if len(nxt)!=1:break
            k=next(iter(nxt));path.append(k)
            if not eligible(k):break
        if len(path)<5 or eligible(path[-1]) or path[-1] in periodic:continue
        path.reverse()
        eig=np.array([np.linalg.eigvalsh(by[k]['cartesian_tensor']) for k in path[1:]])
        bonds=np.array([np.linalg.norm(xyz[a]-xyz[b]) for a,b in zip(path,path[1:])])
        if min(bonds)<1.05 or max(bonds)>1.84 or min(eig[:,0])<=0:continue
        if sum(len(h[k]) for k in path[1:])!=sum(4-len(g[k]) for k in path[1:]):continue
        mismatch=[i for i,k in enumerate(path[1:],1) if len(h[k])!=4-len(g[k])]
        # A coherent stretch must show both abnormal geometry and more motion
        # than the anchored portion. A single high-U end is insufficient.
        excess=eig[:,2]-np.mean(eig[:,:2],axis=1)
        if min(bonds[1:])>=1.43 or max(excess)<.09:continue
        active=[i for i,x in enumerate(excess,1) if x>=max(.065,.46*max(excess)) and
                any(d<1.45 or d>1.58 for d in bonds[max(0,i-1):i+1])]
        active=sorted(set(active+mismatch))
        if len(active)<2 or max(np.diff(active))>2:continue
        lo,hi=min(active),max(active)
        if lo<2 or hi-lo+1>6:continue
        ranges=[(lo,hi)]
        if hi-lo>=2:
            ranges.extend([(lo,hi-1),(lo+1,hi)])
        options=[path[i:j+1] for i,j in ranges if all(i<=m<=j for m in mismatch)]
        if not options:continue
        anchor=path[lo-1]
        prior=path[max(0,lo-3):lo]
        if len(prior)==2:
            neighbours=sorted(g[prior[0]]-{prior[1]})
            if not neighbours:continue
            prior.insert(0,neighbours[0])
        if len(prior)!=3 or prior[0] in periodic:continue
        candidates.append(dict(path=path,anchors=prior,union=path[lo:hi+1],options=options,
                               h_mismatch=[path[i] for i in mismatch],shortest_A=float(min(bonds[1:])),
                               score=float(max(excess)+max(0.,1.45-min(bonds[1:]))+.5*bool(mismatch))))
    return sorted(candidates,key=lambda s:-s['score'])


def density_grid(fcf):
    b=gemmi.cif.read_file(str(fcf)).sole_block()
    if b.find_value('_shelx_refln_list_code')!='6':raise ValueError('Expected current native LIST 6')
    cell=gemmi.UnitCell(*[gemmi.cif.as_number(b.find_value('_cell_'+t)) for t in
        ('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma')])
    sg=gemmi.find_spacegroup_by_ops(gemmi.GroupOps([gemmi.Op(gemmi.cif.as_string(x))
        for x in b.find_values('_space_group_symop_operation_xyz')]))
    raw=np.array([list(row) for row in b.find(['_refln_index_h','_refln_index_k','_refln_index_l',
                  '_refln_F_squared_meas','_refln_F_calc','_refln_phase_calc'])],dtype=float)
    if sg is None or not len(raw) or not np.isfinite(raw).all():raise ValueError('Incomplete map setting/data')
    hkl=raw[:,:3].astype(np.int32)
    if len(np.unique(hkl,axis=0))!=len(hkl):raise ValueError('Nonunique native map observations')
    fc=((np.sqrt(np.maximum(0,raw[:,3]))-raw[:,4])*np.exp(1j*np.radians(raw[:,5]))).astype(np.complex64)
    d=gemmi.ComplexAsuData(cell,sg,hkl,fc)
    if math.prod(d.get_size_for_hkl(sample_rate=3.5))>24_000_000:raise ValueError('Map exceeds local grid budget')
    return d.transform_f_phi_to_map(sample_rate=3.5)


def unit(v):
    n=np.linalg.norm(v,axis=-1,keepdims=True)
    if np.any(n<1.e-7):raise ValueError('Undefined local chain geometry')
    return v/n


def traces(grid,xyz,site,keys):
    path=site['path'];lo=path.index(keys[0]);hi=path.index(keys[-1])
    anchors=(site['anchors']+path[path.index(site['union'][0]):lo])[-3:]
    history=np.array([[xyz[k] for k in anchors]]);scores=np.zeros(1)
    rad=np.radians(np.arange(-180,180,10));theta=np.radians(112.)
    for k in keys:
        a,b,c=[history[:,i,:] for i in (-3,-2,-1)];e=unit(c-b);u=a-b
        u=unit(u-(u*e).sum(1)[:,None]*e);v=np.cross(e,u)
        ends=c[:,None,:]+1.52*(-np.cos(theta)*e[:,None,:]+np.sin(theta)*(
            np.cos(rad)[None,:,None]*u[:,None,:]+np.sin(rad)[None,:,None]*v[:,None,:]))
        pts=np.ascontiguousarray(ends.reshape(-1,3))
        dens=grid.interpolate_position_array(pts).reshape(ends.shape[:2])
        dev=np.linalg.norm(ends-xyz[k],axis=2)
        merit=scores[:,None]+dens-.25*dev**2
        merit[dev>2.1]=-np.inf
        for prev in history[:,:-2,:].transpose(1,0,2):
            merit[np.linalg.norm(ends-prev[:,None,:],axis=2)<2.05]=-np.inf
        if k==keys[-1] and hi+1<len(path):
            shared=xyz[path[hi+1]]
            merit-=5*(np.linalg.norm(ends-shared,axis=2)-1.52)**2
            merit-=2*(np.linalg.norm(history[:,-1,:]-shared,axis=1)[:,None]-2.51)**2
        # Keep distinct orientations at each extension, so one dominant peak
        # cannot consume the entire search and erase the second conformer.
        order=np.argsort(-merit.ravel()); selection=[];seen=set()
        for j in order:
            i,t=np.unravel_index(j,merit.shape)
            if not np.isfinite(merit[i,t]):break
            marker=tuple(np.rint(ends[i,t]/.24).astype(int))+tuple(np.rint(history[i,-1]/.45).astype(int))
            if marker in seen:continue
            seen.add(marker);selection.append((i,t))
            if len(selection)>=120:break
        if not selection:return []
        i,t=np.array(selection).T
        history=np.concatenate((history[i],ends[i,t,None,:]),axis=1);scores=merit[i,t]
    conformers=history[:,3:];out=[]
    for i,x in enumerate(conformers):
        for j,y in enumerate(conformers[i+1:],i+1):
            sep=np.linalg.norm(x-y,axis=1)
            if sum(sep>.48)<2 or np.max(sep)>2.6:continue
            # Require positive omit density at multiple *distinct* alternatives;
            # compare the measured unresolved centroid rather than choosing two
            # redundant points on the same Fourier peak.
            dx=grid.interpolate_position_array(np.ascontiguousarray(x));dy=grid.interpolate_position_array(np.ascontiguousarray(y))
            if np.count_nonzero((sep>.48)&(np.minimum(dx,dy)>.12))<2:continue
            central=np.array([xyz[k] for k in keys])
            for p in (.65,.8):
                loss=np.mean(np.sum((p*x+(1-p)*y-central)**2,axis=1))
                q=(p*scores[i]+(1-p)*scores[j])/len(keys)-1.6*loss
                out.append((float(q),i,j,p))
    if not out:return []
    q,i,j,p=max(out)
    return [dict(score=q,pop=p,A=conformers[i].tolist(),B=conformers[j].tolist())]


def geometry(keys,path,by,cell,mapping):
    lines=[]
    for suffix in 'AB':
        for a,b in zip(path,path[1:]):
            if not ({a,b}&set(keys)):continue
            left=mapping.get(a,{}).get(suffix,a);right=mapping.get(b,{}).get(suffix,b)
            d=cell.find_nearest_pbc_image(gemmi.Fractional(*by[left]['xyz']),gemmi.Fractional(*by[right]['xyz']),0).dist()
            lines.append(dict(a=left,b=right,length_A=d))
    return lines


def make_split(parsed,block,config):
    from common_disorder import generate
    cell=gemmi.UnitCell(*[gemmi.cif.as_number(block.find_value('_cell_'+t)) for t in
        ('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma')])
    by,g,periodic=graph_model(block,cell,parsed['atoms'])
    keys=config['atoms'];seed=config['map_chain'];path=seed['path'];h,_=h_groups(parsed)
    if (not 2<=len(keys)<=6 or not set(keys)<=set(path) or len(set(path))!=len(path)
        or path[path.index(keys[0]):path.index(keys[-1])+1]!=keys
        or any(b not in g[a] for a,b in zip(path,path[1:])) or set(path)&periodic
        or any(by[k]['element'].upper()!='C' or len(g[k]) not in (1,2) for k in keys)):
        raise ValueError('Incompatible saturated chain')
    if any(not h[k] or any(t['afix'] not in (23,33,137) for t in h[k]) for k in keys):
        raise ValueError('Missing supported riding H evidence')
    if sum(len(h[k]) for k in keys)!=sum(4-len(g[k]) for k in keys):raise ValueError('Local H count changes')
    shared=[k for k in path if k not in keys and g[k]&set(keys)
            and by[k]['element'].upper()=='C' and len(g[k])==2 and len(h[k])==2
            and all(t['afix']==23 for t in h[k]) and by[k]['encoded_sof']==11 and k not in periodic]
    allkeys=[k for k in path if k in keys or k in shared]
    base={k:v for k,v in config.items() if k!='map_chain'}
    base['atoms']=allkeys
    split=generate(parsed,block,dict(base,angle_deg=0.,rigid_axis=[1,0,0]))
    mapping=split['mapping'];oldrows={r[0]:r for r in split['rows']};new=[]
    # Native geometry may swap a CH2 and a CH3 on an averaged chain. Reallocate
    # the existing H labels, conserving each branch's measured composition.
    hpool=[a['label'].upper() for k in allkeys for a in h[k]]
    for idx,suf in enumerate('AB'):
        points={k:np.array(pos(cell,a)) for k,a in by.items()}
        arr=np.array(seed[suf],dtype=float)
        if arr.shape!=(len(keys),3) or not np.isfinite(arr).all() or np.max(np.linalg.norm(arr-[points[k] for k in keys],axis=1))>2.15:
            raise ValueError('Invalid local omit-map seed')
        points.update(dict(zip(keys,arr)));hc=iter(hpool);new.append(['PART',str(config['parts'][idx])])
        def moved(row,point):
            f=cell.fractionalize(gemmi.Position(*point))
            return row[:2]+[f'{v:.7f}' for v in f]+row[5:]
        for k in allkeys:
            lab=mapping[k][suf];point=points[k];new.append(moved(oldrows[lab],point))
            neighbours=[points[n] for n in sorted(g[k])];vs=unit(np.array(neighbours)-point)
            if len(vs)==2:
                away=-unit(vs.sum(0));normal=unit(np.cross(*vs))
                dirs=[.57735*away+s*.816497*normal for s in (-1,1)]
            else:
                axis=vs[0];a=np.eye(3)[np.argmin(abs(axis))];side=unit(np.cross(axis,a));t=np.cross(axis,side)
                dirs=[-axis/3+np.sqrt(8/9)*(np.cos(v)*side+np.sin(v)*t) for v in (0,2*np.pi/3,4*np.pi/3)]
            new.append(['AFIX','23' if len(dirs)==2 else '33'])
            for v in dirs:
                hr=oldrows[mapping[next(hc)][suf]].copy();hr[6]='-1.2' if len(dirs)==2 else '-1.5'
                new.append(moved(hr,point+.98*v))
            new.append(['AFIX','0'])
        new.append(['PART','0'])
        for n,card,d,s in [(1,'DFIX','1.52','.02'),(2,'DANG','2.51','.04')]:
            for i in range(len(path)-n):
                a,b=path[i],path[i+n]
                if not ({a,b}&set(keys)):continue
                if by[a]['element'].upper()!='C' or by[b]['element'].upper()!='C':continue
                new.append([card,d,s,mapping.get(a,{}).get(suf,a),mapping.get(b,{}).get(suf,b)])
    new.extend(r for r in split['rows'] if r[0] in ('ANIS','SIMU','RIGU'))
    for k in shared:
        a,b=mapping[k]['A'],mapping[k]['B']
        if config['adp']=='MAJOR_ANI':new.append(['ANIS',b])
        new.extend([['EXYZ',a,b],['EADP',a,b]])
    # Retire only explicit old distance restraints local to the rebuilt path.
    # Cross-fragment references and all other cards retain the normal guard.
    retired=[]
    for r in parsed['rows']:
        if r[0].upper() not in ('DFIX','DANG'):continue
        operands=r[1:]
        while operands and re.fullmatch(r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)',operands[0]):operands=operands[1:]
        ops=[x.upper() for x in operands]
        if len(ops)>=2 and len(ops)%2==0 and set(ops)<=set(path) and all({a,b}&set(keys) for a,b in zip(ops[::2],ops[1::2])):
            retired.append(' '.join(r).upper())
    return dict(split,rows=new,retired_chain_distances=retired,shared_carbon_with_alternate_H=shared)


def run(base,out,software,sites=None):
    from candidate_trials import execute
    base=Path(base);out=Path(out);out.mkdir(parents=True,exist_ok=False)
    t=time.perf_counter();result=dict(status='no_supported_chain',trials=[],AI_calls=0,model_adopted=False)
    sites=segment(base) if sites is None else sites
    result['sites']=sites
    if sites:
        s=sites[0];b,cell,ops,atoms,parsed=model(base)
        xyz={k:np.array(pos(cell,a)) for k,a in atoms.items()}
        omit=execute(base,out/'map',dict(name='chain_map',kind='omit_map',cycles=0,omit_atoms=s['union'],
                     evidence=s,reason='Omit the suspect carbon span and its riding H to trace two independent paths.'),software)
        result['map_status']=omit['status'];result['map_record']=str(out/'map/result.json')
        if omit.get('map_fcf'):
            grid=density_grid(omit['map_fcf']);parts=[i for i in range(1,100) if i not in {abs(a['part']) for a in atoms.values()}][:2]
            for i,keys in enumerate(s['options']):
                seeds=traces(grid,xyz,s,keys)
                for tr in seeds:
                    cfg=dict(atoms=keys,parts=parts,adp='MAJOR_ANI',occupancy_start=tr['pop'],
                             basis='Current omit density, distorted saturated chain and conserved riding hydrogen count',
                             map_chain=dict(path=s['path'],A=tr['A'],B=tr['B']))
                    name=f'scope_{i+1}';plan=dict(kind='diagnostic_refinement',name=name,cycles=30,common_disorder=cfg,
                              reason='Compare the local extent of an alternate saturated chain in the same measured data.',evidence=s)
                    write_json(out/(name+'_plan.json'),plan);r=execute(base,out/name,plan,software)
                    row=measure_trial(out/name,keys,s,r,tr['score'])
                    result['trials'].append(row)
        complete=[x for x in result['trials'] if x['status']=='completed' and x['metrics']['NPD_atoms']==0]
        # Fit both branch ADPs on the identical data if the compact trials still
        # conflict with saturated chemistry. Do not rank on R alone.
        if complete and all(x['short_or_long'] or x['close_nonbonds'] for x in complete):
            import json
            for old in sorted(complete,key=lambda x:(len(x['short_or_long'])+len(x['close_nonbonds']),x['metrics']['R1_observed']))[:2]:
                if old['observations_per_parameter']<10 or old['minor_occupancy']<.20:continue
                plan=json.loads((out/(old['name']+'_plan.json')).read_text('utf8'))
                plan['name']=old['name']+'_ani';plan['common_disorder']['adp']='ANI'
                dest=out/plan['name'];write_json(out/(plan['name']+'_plan.json'),plan)
                rr=execute(base,dest,plan,software)
                result['trials'].append(measure_trial(dest,old['keys'],s,rr,old['map_score']))
            complete=[x for x in result['trials'] if x['status']=='completed' and x['metrics']['NPD_atoms']==0]
        if complete and s['h_mismatch']:
            # The first all-atom omit map can assign both traces to the major
            # density. Subtract the better trace before extending the weaker one.
            primary=next((x for x in complete if x['keys']==s['union'] and not x['name'].endswith('_ani')),None)
            if primary and (primary['short_or_long'] or primary['close_nonbonds']):
                from chain_minor_trace import retrace
                secondary=retrace(base,out,s,primary,software)
                result['secondary_map']=secondary['map_status']
                result['trials'].extend(secondary['trials'])
                complete=[x for x in result['trials'] if x['status']=='completed' and x['metrics']['NPD_atoms']==0]
        if complete:
            result['status']='candidates_for_review'
            # An AFIX exchange at the terminal pair makes the contiguous map-supported
            # interval the appropriate first comparison. Otherwise prefer a compact
            # interval, then compare the fit of the two possible shared ends.
            chosen=min(complete,key=lambda x:(x['metrics']['last_abs_max_shift_esd'] is None or x['metrics']['last_abs_max_shift_esd']>.1,
                       bool(x['close_nonbonds']),bool(x['short_or_long']),
                       -len(x['keys']) if s['h_mismatch'] else len(x['keys']),
                       len(x['short_or_long']),x['metrics']['R1_observed']))
            result['tested_extent']=chosen['name']
            if chosen['short_or_long']:
                result['sensitivity']=sensitivity(out/chosen['name'],out/'sensitivity',s,chosen,software)
    result.update(seconds=time.perf_counter()-t,hkl_sha256=sha(base/'case.hkl'))
    write_json(out/'result.json',result)
    return result


def measure_trial(dest,keys,site,r,score):
    import json
    row=dict(name=dest.name,keys=keys,status=r['status'],metrics=r.get('metrics'),map_score=score,record=str(dest/'result.json'))
    if r['status']!='completed':return row
    _,c,_,by,_=model(dest/'paired')
    split=next(e['split_fragment'] for e in r['edits'] if 'split_fragment' in e);mp=split['mapping']
    path=site['path']
    row['bonds']=geometry(keys,path,by,c,mp)
    row['short_or_long']=[l for l in row['bonds'] if not 1.40<=l['length_A']<=1.66]
    row['close_nonbonds']=[]
    for suf in 'AB':
        for i,a in enumerate(path):
            for b in path[i+2:]:
                if not {a,b}&set(keys):continue
                ka=mp.get(a,{}).get(suf,a);kb=mp.get(b,{}).get(suf,b)
                d=c.find_nearest_pbc_image(gemmi.Fractional(*by[ka]['xyz']),gemmi.Fractional(*by[kb]['xyz']),0).dist()
                if d<2.0:row['close_nonbonds'].append(dict(a=ka,b=kb,length_A=d))
    row['minor_occupancy']=min(by[mp[keys[0]][s]]['occupancy'] for s in 'AB')
    diag=json.loads((dest/'diagnostic.json').read_text('utf8'))
    row['observations_per_parameter']=r['metrics']['unique']/max(1,diag['parameter_count'])
    return row


def sensitivity(native,out,site,trial,software):
    """One constrained hypothesis and its matched release. Report data/prior conflict."""
    from candidate_trials import execute
    from crystal_runtime import records
    import json
    out.mkdir(exist_ok=False)
    initial=json.loads((native/'result.json').read_text('utf8'))
    split=next(e['split_fragment'] for e in initial['edits'] if 'split_fragment' in e)
    bad={frozenset((v['a'],v['b'])) for v in trial['short_or_long']}
    input_dir=native/'paired'
    controls=records((input_dir/'case.res').read_text('latin1'))
    lines=[line for line in controls if line[0].upper()=='DFIX' and len(line)==5
           and frozenset(v.upper() for v in line[3:]) in bad]
    if not lines:return dict(status='no_matching_local_restraints',trials=[])
    evidence=dict(native_geometry=trial['short_or_long'],saturated_chain_H_accounting=True,
                  unchanged_HKL=sha(input_dir/'case.hkl'),target_source='previously stated saturated-chain 1,2 geometry')
    rows=[]
    # This stress test deliberately exposes dependence on an assumed distance.
    # The primary and relaxed comparisons retain their original weights and sigma.
    for name,sigma in [('strong',.006),('release',None)]:
        source=input_dir if name=='strong' else out/'strong/paired'
        if not source.is_dir():break
        active=records((source/'case.res').read_text('latin1'))
        old=[r for r in active if r[0].upper()=='DFIX' and len(r)==5 and frozenset(v.upper() for v in r[3:]) in bad]
        if len(old)!=len(lines):break
        dst={frozenset(r[3:]):r[2] for r in lines}
        new=[[r[0],r[1],str(sigma) if sigma else dst[frozenset(r[3:])],*r[3:]] for r in old]
        plan=dict(name=name,kind='diagnostic_refinement',cycles=20,evidence=evidence,
                  reason='Measure sensitivity of anomalous saturated C-C distances to a local prior.',
                  remove_restraints=[' '.join(r) for r in old],add_restraints=[' '.join(r) for r in new])
        write_json(out/(name+'_plan.json'),plan)
        v=execute(source,out/name,plan,software)
        rec=dict(name=name,status=v['status'],metrics=v.get('metrics'),AB=v.get('AB'),file=str(out/name/'result.json'))
        if v['status']=='completed':
            _,cell,_,by,_=model(out/name/'paired')
            rec['bonds']=geometry(trial['keys'],site['path'],by,cell,split['mapping'])
            rec['prior_sensitive_bonds']=[b for b in rec['bonds'] if frozenset((b['a'],b['b'])) in bad]
        rows.append(rec)
    status='comparison_incomplete'
    if len(rows)==2 and all(t['status']=='completed' for t in rows):
        differences=[abs(a['length_A']-b['length_A']) for a,b in zip(rows[0]['prior_sensitive_bonds'],rows[1]['prior_sensitive_bonds'])]
        status='distance_depends_on_restraint' if max(differences,default=0)>.05 else 'similar_after_release'
    return dict(status=status,model_adopted=False,trials=rows)

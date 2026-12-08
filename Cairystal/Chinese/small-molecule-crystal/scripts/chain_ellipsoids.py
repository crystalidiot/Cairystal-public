"""Propose bounded local trials for an averaged saturated alkyl chain."""
from itertools import product

import gemmi
import numpy as np

from common_disorder import graph_model, h_groups, pos


def find_sites(directory,stem='case'):
    from structure_diagnostics import res_records,structure
    path=directory/(stem+'.res')
    if not path.is_file() or not (directory/(stem+'.cif')).is_file():
        return []
    parsed=res_records(path)
    groups,_=h_groups(parsed)
    saturated=[a for a in parsed['atoms'] if a['element'].upper()=='C' and a['part']==0 and
               groups.get(a['label'].upper()) and groups[a['label'].upper()][0]['afix'] in (23,33,137)]
    if len(saturated)<3 or not any(len(a['adp_raw'])==6 for a in saturated):
        return []
    block,cell,ops,atoms,parsed=structure(directory/(stem+'.cif'),directory/(stem+'.res'))
    return signals(block,cell,ops,atoms,parsed)


def distribute_sites(sites,base,budget,min_peak):
    """Spend a small native budget across distinct chain ends with local Q support."""
    ids=[i for i,s in enumerate(sites) if s.get('family')=='alkyl_chain' and s['status']=='screenable']
    if len(ids)<=budget:
        return sites
    from structure_diagnostics import structure
    block,cell,ops,atoms,parsed=structure(base/'case.cif',base/'case.res')
    by,graph,_=graph_model(block,cell,atoms)
    images=[(q['label'],q['height'],gemmi.Fractional(*op.apply_to_xyz(q['xyz'])))
            for q in parsed['peaks'] if q['height']>=min_peak for op in ops]
    evidence={}
    for k in {k for i in ids for k in sites[i]['atoms']}:
        f=gemmi.Fractional(*by[k]['xyz']); hits={}
        for label,h,q in images:
            d=cell.find_nearest_pbc_image(f,q,0).dist()
            if .3<=d<=1.55:
                hits[label]=max(hits.get(label,0.),h/(1+d*d))
        evidence[k]=hits
    families={}
    for i in ids:
        site=sites[i];end=next((k for k in site['atoms'] if len(graph[k])==1),site['id'])
        mobile=set(site['atoms'])-set(site.get('axis') or ())
        peaks={q for k in mobile for q in evidence[k]}
        weights=sorted((max(evidence[k].get(q,0.) for k in mobile) for q in peaks),reverse=True)
        score=sum(weights[:3])
        item=dict(site,chain_priority={'terminal':end,'distinct_Q':len(peaks),'local_score':round(score,4)})
        families.setdefault(end,[]).append((score,len(peaks),item))
    rounds=[]
    for family in families.values():
        for j,row in enumerate(sorted(family,key=lambda x:(-x[0],-x[1],x[2]['id']))):
            if j==len(rounds):
                rounds.append([])
            rounds[j].append(row)
    ranked=[row[2] for batch in rounds for row in sorted(batch,key=lambda x:(-x[0],-x[1],x[2]['id']))]
    result=list(sites)
    for i,item in zip(ids,ranked):
        result[i]=item
    return result


def signals(block, cell, ops, atoms, parsed):
    """Find open CH2/CH3 paths; retain the shared carbons on both sides."""
    heavy, graph, periodic = graph_model(block, cell, atoms)
    riding, unsupported = h_groups(parsed)
    if len(heavy) != sum(a['element'].upper() != 'H' for a in atoms):
        return []
    valid = set()
    for key, atom in heavy.items():
        if (atom['element'].upper() != 'C' or key in periodic or atom['part'] != 0 or atom['residue'] != '0'
                or atom['occupancy'] != 1 or atom['encoded_sof'] != 11 or atom['afix'] != 0):
            continue
        degree = len(graph[key])
        groups = riding.get(key, [])
        if degree not in (1, 2) or len(groups) != 4-degree or any(h['afix'] not in ({33,137} if degree==1 else {23}) for h in groups):
            continue
        if any(heavy[n]['element'].upper()!='C' for n in graph[key]):
            continue
        if any(op.triplet()!='x,y,z' and cell.find_nearest_pbc_image(gemmi.Fractional(*atom['xyz']),gemmi.Fractional(*op.apply_to_xyz(atom['xyz'])),0).dist()<.1 for op in ops):
            continue
        valid.add(key)
    xyz={k:np.array(pos(cell,a)) for k,a in heavy.items()}
    mobile={}
    for k in valid:
        tensor=heavy[k].get('cartesian_tensor')
        if tensor is None:
            continue
        eig,vec=np.linalg.eigh(tensor)
        excess=eig[2]-np.mean(eig[:2])
        if eig[0]>0 and eig[2]>1.8*eig[0] and excess>.035:
            mobile[k]=(float(excess),vec[:,-1])
    found=[]
    for tail in sorted(k for k in valid if len(graph[k])==1):
        path=[tail]
        while len(path)<=16:
            nxt=graph[path[-1]]-set(path)
            if len(nxt)!=1:
                break
            n=next(iter(nxt))
            if n not in valid:
                if heavy[n]['element'].upper()=='C' and n not in periodic:
                    path.append(n)
                break
            path.append(n)
        if len(path)<4 or len(path)>16 or (len(graph[path[-1]])==1 and path[-1]<tail):
            continue
        bonded=[np.linalg.norm(xyz[a]-xyz[b]) for a,b in zip(path,path[1:])]
        if min(bonded)<1.08 or max(bonded)>1.82:
            continue
        core={i for i in range(len(path)-1) if path[i] in mobile and
              any(bonded[j]<1.43 for j in (i-1,i) if 0<=j<len(bonded) and path[j] in valid and path[j+1] in valid)}
        for start in sorted(i for i in core if i-1 not in core):
            end=start
            while end+1 in core:
                end+=1
            if end==start:
                continue
            ranges=[(start,end)]
            if end-start>=2:
                # A distorted bond can have an ordered endpoint. Test a shared
                # endpoint at the less elongated side before splitting it.
                left=mobile[path[start]][0];right=mobile[path[end]][0]
                ranges.append((start+1,end) if left<right else (start,end-1))
            lo,hi=start,end
            if lo>0 and path[lo-1] in mobile:
                lo-=1
            if hi+2<len(path) and path[hi+1] in mobile:
                hi+=1
            if (lo,hi)!=(start,end):
                ranges.append((lo,hi))
            options=[]
            for lo,hi in ranges:
                keys=path[lo:hi+1]
                if 2<=len(keys)<=6:
                    options.append(dict(keys=keys,context=path[max(0,lo-2):hi+3]))
            if options:
                found.append(dict(id='ellipsoid_chain_'+'_'.join(path[start:end+1]),family='alkyl_chain_ADP',atoms=path[start:end+1],
                                  status='screenable',review_reasons=[],options=options,distorted_distance_A=min(bonded[start:end+1])))
    return found


def proposals(site,cell,ops,atoms,parsed,cfg):
    from density_disorder import peak_images, clashes
    by={a['label'].upper():a for a in atoms if a['element'].upper()!='H'}
    graph={k:set() for k in by}
    used={abs(a['part']) for a in parsed['atoms']}
    parts=[i for i in range(1,100) if i not in used][:2]
    p=cfg['population_start']
    ranked=[]
    for option in site['options']:
        labels,context=option['keys'],option['context']
        old=np.array([pos(cell,by[k]) for k in context]); ix=[context.index(k) for k in labels]
        for a,b in zip(context,context[1:]):
            graph[a].add(b);graph[b].add(a)
        delta=[]
        for k in labels:
            vals,vec=np.linalg.eigh(by[k]['cartesian_tensor'])
            size=min(1.25/max(p,1-p), np.sqrt((vals[-1]-np.mean(vals[:2]))/(p*(1-p))))
            delta.append(vec[:,-1]*size)
        centre=old[ix].mean(axis=0)
        peaks=peak_images(cell,ops,parsed['peaks'],centre,max(np.linalg.norm(old[ix]-centre,axis=1))+1.4,
                         min(cfg['min_peak'],.14),cfg['max_local_peaks'])
        if not peaks:
            continue
        q=np.array([v['xyz'] for v in peaks]); heights=np.array([v['height'] for v in peaks])
        best=None
        for signs in product((-1,1),repeat=len(labels)):
            shifts=np.asarray(delta)*np.array(signs)[:,None]
            cost=0.; hits={}
            for scale in (1-p,-p):
                pts=old.copy();pts[ix]+=shifts*scale
                cost+=sum(((np.linalg.norm(pts[1:]-pts[:-1],axis=1)-1.52)/.12)**2)
                cost+=sum(((np.linalg.norm(pts[2:]-pts[:-2],axis=1)-2.50)/.22)**2)
                for k,point in zip(labels,pts[ix]):
                    dist=np.linalg.norm(q-point,axis=1); j=int(np.argmin(dist))
                    if dist[j]<.55 and np.linalg.norm(q[j]-old[context.index(k)])>.22:
                        peak=peaks[j]['peak']
                        value=float(heights[j]*np.exp(-dist[j]**2/.16))
                        if peak not in hits or hits[peak]['weight']<value:
                            hits[peak]=dict(atom=k,peak=peak,height=float(heights[j]),distance_A=float(dist[j]),weight=value)
            if len(hits)<2 or len({h['atom'] for h in hits.values()})<2:
                continue
            cost-=4*sum(h['weight'] for h in hits.values())
            if best is None or cost<best[0]:
                if any(clashes(cell,ops,by,graph,labels,old[ix]+scale*shifts) for scale in (1-p,-p)):
                    continue
                best=(cost,shifts,list(hits.values()))
        if best is not None:
            cost,shifts,hits=best
            conf=dict(atoms=labels,parts=parts,occupancy_start=p,adp='ISO',basis='Linked CH2/CH3 riding groups, short C-C, elongated ADPs and distinct positive Q peaks',
                      chain_seed=dict(context=context,separation_A=shifts.tolist()))
            ranked.append(dict(config=conf,score=-cost/len(context),peak_support=hits))
    if not ranked:
        return []
    # Always give the parsimonious and best-fitting pose a short native test.
    smallest=min(ranked,key=lambda r:(len(r['config']['atoms']),-r['score']))
    return ([smallest]+sorted((r for r in ranked if r is not smallest),key=lambda r:-r['score']))[:cfg['max_poses_per_site']]


def generate(parsed,block,cfg):
    from common_disorder import generate as rigid_seed
    base={k:v for k,v in cfg.items() if k!='chain_seed'}
    split=rigid_seed(parsed,block,dict(base,angle_deg=0.,rigid_axis=[1,0,0]))
    context=cfg['chain_seed']['context'];keys=cfg['atoms'];shifts=np.array(cfg['chain_seed']['separation_A'])
    if not 2<=len(keys)<=6 or shifts.shape!=(len(keys),3) or not np.isfinite(shifts).all() or np.max(np.linalg.norm(shifts,axis=1))>2.6:
        raise ValueError('Invalid local chain displacement')
    cell=gemmi.UnitCell(*[gemmi.cif.as_number(block.find_value('_cell_'+v)) for v in ('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma')])
    atom,graph,periodic=graph_model(block,cell,parsed['atoms'])
    if len(set(context))!=len(context) or not set(keys)<=set(context) or any(k not in atom or k in periodic or atom[k]['element'].upper()!='C' for k in context) or any(b not in graph[a] for a,b in zip(context,context[1:])):
        raise ValueError('Incompatible chain context')
    riding,_=h_groups(parsed)
    if any(len(graph[k]) not in (1,2) or len(riding[k])!=4-len(graph[k]) or any(h['afix'] not in ({33,137} if len(graph[k])==1 else {23}) for h in riding[k]) for k in keys):
        raise ValueError('CH2/CH3 evidence missing at split site')
    rows=[r for r in split['rows'] if r[0]!='SADI']
    row_by_name={r[0]:r for r in rows}
    for suffix,scale in [('A',1-cfg['occupancy_start']),('B',-cfg['occupancy_start'])]:
        branch=lambda k:split['mapping'].get(k,{}).get(suffix,k)
        for k,shift in zip(keys,shifts):
            displacement=np.array(list(cell.fractionalize(gemmi.Position(*(scale*shift)))))
            for l in [k,*split['H_parent_groups'][k]]:
                row=row_by_name[branch(l.upper())]
                row[2:5]=[f'{float(t)+v:.7f}' for t,v in zip(row[2:5],displacement)]
        for stride,card,target,sigma in [(1,'DFIX','1.52','.04'),(2,'DANG','2.50','.08')]:
            for i in range(len(context)-stride):
                a,b=context[i],context[i+stride]
                # Restrain only distances with a moved endpoint in the saturated segment.
                if (a in keys or b in keys) and all(len(graph[k])<=2 and riding.get(k) for k in context[i:i+stride+1]):
                    rows.append([card,target,sigma,branch(a),branch(b)])
    return dict(split,rows=rows,seed_type='local_chain_ADPs',shared_anchors=[k for k in context if k not in keys])

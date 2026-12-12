"""Find a strained terminal carbocycle. Fit its independent copy and sample linker rotations."""
from itertools import combinations, permutations, product
import re

import gemmi
import numpy as np

from crystal_runtime import records
from crystal_session import logical_text
from disorder_native import children, update_text
from structure_diagnostics import res_records


def terminal(graph, mapping, label):
    """Look for a connected saturated carbon end with one sp3 linker into a heteroatom."""
    bykey = {a['id']:a for a in graph['atoms']}
    reverse = {name:key for key,name in mapping.items()}
    start = reverse[label]
    match = re.fullmatch(r'u([12])_(.+)',start)
    if not match:
        raise ValueError('Requires a repeated supplied graph')
    other = 'u2_' if match[1]=='1' else 'u1_'
    edges = {key:set() for key in bykey}
    for a,b,n in graph['bonds']:
        edges[a].add(b)
        edges[b].add(a)
    seen, stack = set(),[start]
    while stack:
        a = stack.pop()
        if a in seen or bykey[a]['element'].upper()!='C':
            continue
        seen.add(a)
        stack.extend(edges[a]-seen)
    outside = [(a,b) for a in seen for b in edges[a]-seen]
    if not (7<=len(seen)<=14 and len(outside)==1 and
            sum(len(edges[a]&seen) for a in seen)>=2*len(seen)):
        raise ValueError('No bounded terminal cyclic fragment')
    if any(len(edges[k])+bykey[k].get('hydrogens',-1)!=4 for k in seen):
        raise ValueError('Only saturated fragments are supported')
    terminal_key, anchor = outside[0]
    linker, = edges[terminal_key]&seen
    pivot, = edges[linker]-{terminal_key}
    if len(edges[pivot])!=3 or bykey[anchor]['element'].upper()!='O':
        raise ValueError('Unsupported linker')
    order = [anchor,terminal_key,linker,pivot]+sorted(seen-{terminal_key,linker,pivot})
    keys = [mapping[a] for a in order]
    peer = [mapping[other+a.split('_',1)[1]] for a in order]
    adj = {mapping[k]:{mapping[j] for j in edges[k] if j in order} for k in order}
    return keys, peer, adj


def rotate(points,start,end,angles):
    u = end-start
    u /= np.linalg.norm(u,axis=-1,keepdims=True)
    r = points-start
    axial = (r*u).sum(axis=-1,keepdims=True)*u
    return start+axial+(r-axial)*np.cos(angles)+np.cross(u,r)*np.sin(angles)


def align_methyls(x,y,keys,peer,adj):
    """Exchange equivalent terminal methyl labels only; never reflect a stereocentre."""
    groups=[]
    for key in keys:
        indices=sorted(keys.index(k) for k in adj[key] if k in keys[3:] and len(adj[k])==1)
        if len(indices)>1:
            groups.append(indices)
    if any(len(g)>3 for g in groups) or len(groups)>2:
        raise ValueError('Too many equivalent terminal groups')
    best=None
    target=x[2:]-x[2:].mean(0)
    for choices in product(*(permutations(g) for g in groups)):
        index=np.arange(len(keys))
        for group,order in zip(groups,choices):
            index[group]=order
        a=y[index[2:]]
        a=a-a.mean(0)
        u,_,vt=np.linalg.svd(a.T@target)
        if np.linalg.det(u@vt)<0:
            continue
        delta=a@u@vt-target
        rms=float(np.sqrt((delta**2).sum()/len(a)))
        if best is None or rms<best[0]:
            best=(rms,index,a@u@vt+x[2:].mean(0))
    if best is None or np.linalg.norm(best[2]-x[2:],axis=1).max()>.35:
        raise ValueError('Independent copy incompatible without a reflection or distortion')
    return [peer[i] for i in best[1]],best[2]


def poses(stage,keys,peer,adj):
    st = gemmi.read_small_structure(str(stage/'model.cif'))
    cell=st.cell
    sites={s.label.upper():s for s in st.sites}
    def xyz(f):
        return np.array(list(cell.orthogonalize(f)))
    x,y = (np.array([xyz(sites[k].fract) for k in names]) for names in (keys,peer))
    if np.mean([sites[k].u_iso for k in keys[3:]])<1.25*np.mean([sites[k].u_iso for k in peer[3:]]):
        raise ValueError('No better ordered copy')
    if np.max(np.linalg.norm(x[:3]-x[1:4],axis=1))>1.8:
        raise ValueError('Unassembled linker')
    peer,fitted=align_methyls(x,y,keys,peer,adj)
    peaks=res_records(stage/'model.res')['peaks']
    centre=cell.fractionalize(gemmi.Position(*x[2:].mean(0)))
    keep=[]
    for peak in peaks:
        if peak['height']<.30:
            continue
        images=[]
        for op in st.spacegroup.operations():
            fx=gemmi.Fractional(*op.apply_to_xyz(peak['xyz']))
            z=xyz(centre+(fx-centre).wrap_to_zero())
            images.append((float(np.linalg.norm(x[2:]-z,axis=1).min()),z))
        distance,point=min(images,key=lambda pair:pair[0])
        if distance<2.25:
            keep.append((point,peak['height']))
    if len(keep)<4:
        raise ValueError('Too few local difference peaks')
    q,w=map(np.asarray,zip(*keep))
    angles=np.deg2rad(np.stack(np.meshgrid(np.arange(-50,51,10),np.arange(-80,81,10),
                                         np.arange(-180,180,10)),axis=-1).reshape(-1,3))
    # Rotate distal group first, then the rest of the linker. Preserve handedness.
    raw=np.vstack((x[:2],fitted))
    pts=rotate(raw[None,:,:],raw[2],raw[3],angles[:,2,None,None])
    pts[:,:2]=raw[:2]
    pts=rotate(pts,raw[1],raw[2],angles[:,1,None,None])
    pts[:,0]=raw[0]
    pts=rotate(pts,raw[0],raw[1],angles[:,0,None,None])
    # Coverage in both directions avoids counting a single large peak many times.
    score=np.empty(len(pts))
    for start in range(0,len(pts),256):
        z=pts[start:start+256,2:]
        dist=((z[:,:,None]-q)**2).sum(-1)
        affinity=np.exp(-dist/(2*.32**2))*w
        move=((z[:,:,None]-x[2:])**2).sum(-1).min(-1)
        score[start:start+len(z)]=affinity.max(2).sum(1)+affinity.max(1).sum(1)-.4*(move>1.75**2).sum(1)
    candidates=[]
    for i in np.argsort(-score):
        z=pts[i]
        if score[i]<2.0:
            break
        if np.sqrt(np.mean(((z[2:]-x[2:])**2).sum(-1)))<.6:
            continue
        if any(np.mean(((z-prev[0])**2).sum(-1))<.45 for prev in candidates):
            continue
        candidates.append((z,dict(degrees=np.rint(np.rad2deg(angles[i])).astype(int).tolist(),score=round(float(score[i]),3))))
        if len(candidates)>=4:
            break
    return cell,peer,candidates


def split_text(stage,keys,peer,adj,minor,cell,*,split_link=True):
    """Build complementary SOFs from the current model only. No deleted observations."""
    source=(stage/'model.res').read_text('latin1')
    data=res_records(stage/'model.res')
    atoms={a['label'].upper():a for a in data['atoms']}
    rows=records(source)
    avoid={'TWIN','BASF','PART','RESI','ABIN','EXYZ','EADP','SADI','DFIX','DELU','RIGU','SIMU','DANG','FLAT','ISOR','SAME','BIND','FREE','CONN','HFIX'}
    if any(r[0].upper() in avoid for r in rows):
        raise ValueError('Not an unrestrained single orientation')
    if [len(r) for r in rows if r[0].upper()=='FVAR']!=[2]:
        raise ValueError('Need exactly one scale, no other variables')
    hs=children(data)
    targets=keys[1:] if split_link else keys[2:]
    removed=set(targets)|{h['label'].upper() for k in targets for h in hs[k]}
    new={k:k+'B' for k in targets}
    if set(new.values())&set(atoms) or any(len(a)>3 or not re.fullmatch('C[0-9]+',a) for a in targets):
        raise ValueError('Unsafe labels')
    if any(atoms[k]['encoded_sof']!=11 or len(adj[k])+len(hs[k])!=4 for k in targets):
        raise ValueError('Special-position or non-tetrahedral site')
    mapped=dict(zip(keys,peer))
    pairs=[]
    for a,b in combinations(keys,2):
        if a not in targets and b not in targets:
            continue
        if b in adj[a] or adj[a]&adj[b]:
            pairs.append(['SADI','0.015' if b in adj[a] else '0.030',mapped[a],mapped[b],a,b,new.get(a,a),new.get(b,b)])
    added=[]
    for k in targets:
        if hs[k]:
            code={3:33,2:23,1:13}[len(hs[k])]
            added.append(['HFIX',str(code),k,new[k]])
    added+=pairs
    for subset in [targets,list(new.values())]:
        added.append(['SIMU','0.012','0.020','1.9',*subset])
    added.append(['SIMU','0.010','0.015','1.9',targets[0],new[targets[0]],targets[1],new[targets[1]]])
    groups=[]
    for n,sof in [(1,'21'),(2,'-21')]:
        groups.append(['PART',str(n),sof])
        for k in targets:
            a=atoms[k];name=k
            pos=a['xyz']
            if n==2:
                pos=list(cell.fractionalize(gemmi.Position(*minor[keys.index(k)])))
                name=new[k]
            groups.append([name,str(a['sfac_index']),*[f'{p:.7f}' for p in pos],sof,'0.045'])
        groups.append(['PART','0'])
    out=[]
    skip=False
    for row in rows:
        k=row[0].upper()
        if k in atoms and atoms[k]['element'].upper()!='H':
            skip=k in targets
        if k in removed or (k=='AFIX' and skip):
            continue
        if k=='FVAR':
            out+=added
            row=row+['0.72']
        if k=='HKLF':
            out+=groups
        out.append(row)
    return update_text(logical_text(out),cycles=12,weights=False)


def check_copy(folder,keys,peer,adj,split=True):
    """Do not let the native fit invert a ring junction to meet density."""
    st=gemmi.read_small_structure(str(folder/'model.cif'))
    xyz={s.label.upper():np.array(list(st.cell.orthogonalize(s.fract))) for s in st.sites}
    views=[]
    reference=dict(zip(keys,peer))
    for suffix in (['','B'] if split else ['']):
        names={k:(k+suffix if k!=keys[0] else k) for k in keys}
        def dist(a,b,n):
            return float(np.linalg.norm(xyz[n[a]]-xyz[n[b]]))
        def hand(a,n):
            return np.linalg.det([xyz[n[j]]-xyz[n[a]] for j in sorted(adj[a])])
        inverted=[a for a in keys if len(adj[a])==3 and hand(a,names)*hand(a,reference)<=0]
        lengths=[(names[a],names[b],dist(a,b,names),dist(a,b,reference))
                 for a,b in combinations(keys,2) if b in adj[a]]
        cc=[l for a,b,l,_ in lengths if a.startswith('C')]
        views.append(dict(inverted=inverted,cc_min=min(cc),cc_max=max(cc),
                       max_deviation=max(abs(l-ref) for a,b,l,ref in lengths)))
    return views


def acceptable(views):
    return all(not part['inverted'] and 1.42<part['cc_min'] and part['cc_max']<1.64
               and part['max_deviation']<.11 for part in views)


def compare(source,graph,trial,hint,out,software,report):
    from hypothesis_native import refine, scalar, valid, geometry
    mapping=trial['mapping']
    keys,peer,adj=terminal(graph,mapping,hint)
    cell,peer,choices=poses(source,keys,peer,adj)
    before=check_copy(source,keys,peer,adj,False)
    if len(choices)<2 or before[0]['max_deviation']<.07 or before[0]['inverted']:
        raise ValueError('Insufficient independent geometry and peak support')
    report.update(group=keys[1:],reference_group=peer[1:],control_geometry=before,
                  scope='Proper rotations only. SADI on corresponding 1-2/1-3 distances and local SIMU. '
                        'Check minor component ADPs and residual peaks before adoption.')
    candidates=[]
    for i,(pose,info) in enumerate(choices):
        attempt=dict(pose=info)
        report['trials'].append(attempt)
        try:
            text=split_text(source,keys,peer,adj,pose,cell)
            test=out/('pose_'+str(i+1))
            row=attempt['screen']=refine(source,test,text,software,'Rigid peer seed and complementary PART groups')
            m=row['metrics']
            if (not row['occupancy_ok'] or m['NPD_atoms']!=0 or m['unique']!=trial['metrics']['unique']
                    or m['R1_observed']>=trial['metrics']['R1_observed']-.001):
                continue
            attempt['screen_fraction']=scalar(test,'FVAR',2)
            check=attempt['shape']=check_copy(test,keys,peer,adj)
            if acceptable(check):
                candidates.append((m['R1_observed'],i,test,attempt))
        except (ValueError,RuntimeError,KeyError,OSError) as exc:
            attempt['error']=str(exc)
    # Retain at most two non-inverted, chemically plausible starts for full ADP trials.
    finalists=[]
    for _,i,test,attempt in sorted(candidates)[:2]:
        try:
            directory=out/('aniso_'+str(i+1))
            text=update_text((test/'model.res').read_text('latin1'),22,True,False)
            row=attempt['full']=refine(test,directory,text,software,'Full anisotropic PART comparison at unchanged WGHT')
            if not valid(row,trial['metrics']):
                continue
            shape=attempt['full_geometry']=check_copy(directory,keys,peer,adj)
            if not acceptable(shape):
                continue
            geometry(directory,graph,mapping,keys[1:])
            attempt['fraction']=scalar(directory,'FVAR',2)
            r=row['metrics']['R1_observed']
            if (r<trial['metrics']['R1_observed']-.002 and row['metrics']['wR2']<trial['metrics']['wR2']
                and max(s['max_deviation'] for s in shape)<before[0]['max_deviation']):
                finalists.append((r,i,directory))
        except (ValueError,RuntimeError,KeyError,OSError) as exc:
            attempt['error']=str(exc)
    if not finalists or (len(finalists)>1 and abs(finalists[0][0]-finalists[1][0])<.0008):
        raise ValueError('No distinct converged split with improved geometry and fit')
    _,i,directory=min(finalists)
    report['pose_number']=i+1
    return directory,mapping,keys[1:]


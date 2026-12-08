"""Seed two whole-molecule orientations from an observed connected model and residual peaks."""
import itertools
import math
from pathlib import Path
import numpy as np
from guest_paths import WorkingModel,image_near


def target_peaks(m,xyz):
    centre=xyz.mean(axis=0)
    f=np.linalg.solve(m.cart,centre)
    points=[];heights=[]
    # Generate periodic copies around the assembled molecule, retaining each actual peak once.
    for q in m.parsed['peaks']:
        for op in m.ops:
            p=image_near(m.cell,f,op.apply_to_xyz(q['xyz']))
            for shift in itertools.product((-1,0,1),repeat=3):
                y=m.cart@(p+shift)
                if np.min(np.linalg.norm(xyz-y,axis=1))>3.2:continue
                if any(np.linalg.norm(y-z)<.10 for z in points):continue
                points.append(y);heights.append(q['height'])
    return np.array(points),np.array(heights)


def fit(a,b):
    ca=a.mean(axis=-2,keepdims=True);cb=b.mean(axis=-2,keepdims=True)
    u,_,v=np.linalg.svd(np.swapaxes(a-ca,-2,-1)@(b-cb))
    u[...,:,-1]*=np.linalg.det(u@v)[...,None]
    rot=u@v
    return rot,cb-ca@rot


def trace(xyz,peaks,heights,limit=5):
    if len(xyz)<6 or len(peaks)<6:return []
    distances=np.linalg.norm(peaks[:,None]-peaks[None,:],axis=2)
    sd=np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)
    diam=sd.max()
    # Well-separated noncollinear source triplets seed rigid placements, with deterministic
    # sampling across the entire graph. No axis, known orientation or correspondence is needed.
    triples=[]
    for a,b,c in itertools.combinations(range(len(xyz)),3):
        if min(sd[a,b],sd[b,c],sd[c,a])<max(2.0,.15*diam):continue
        if max(sd[a,b],sd[b,c],sd[c,a])<diam*.52:continue
        if np.linalg.norm(np.cross(xyz[b]-xyz[a],xyz[c]-xyz[a]))<.065*diam**2:continue
        triples.append((a,b,c))
    if not triples:return []
    rng=np.random.default_rng(5413)
    rng.shuffle(triples)
    seeds=[]
    for a,b,c in triples[:200]:
        i,j=np.where(abs(distances-sd[a,b])<.48)
        pair,k=np.where((abs(distances[i]-sd[a,c])<.48)&(abs(distances[j]-sd[b,c])<.48))
        if not len(k):continue
        rr,tt=fit(xyz[[a,b,c]],peaks[np.column_stack([i[pair],j[pair],k])])
        generated=xyz@rr+tt
        for offset in range(0,len(generated),32):
            pos=generated[offset:offset+32]
            d2=np.sum((pos[:,:,None]-peaks[None,None])**2,axis=-1)
            close=d2.min(axis=-1)
            merit=np.sum(np.exp(-close/.48),axis=1)
            for idx in np.argsort(merit)[-2:]:
                if merit[idx]>=max(5,.24*len(xyz)):seeds.append((merit[idx],pos[idx].copy()))
    ranked=[]
    for _,pos in sorted(seeds,key=lambda v:-v[0]):
        if any(np.sqrt(np.mean(np.sum((pos-p)**2,axis=1)))<.55 for p in ranked):continue
        ranked.append(pos)
        if len(ranked)==32:break
    final=[]
    for pos in ranked:
        for _ in range(5):
            d=np.linalg.norm(pos[:,None]-peaks[None,:],axis=2)
            j=d.argmin(axis=1);idx=np.arange(len(j))
            keep=(d[idx,j]<1.05)&(d.argmin(axis=0)[j]==idx)
            if keep.sum()<5:break
            r,t=fit(xyz[keep],peaks[j[keep]])
            pos=xyz@r+t
        d=np.linalg.norm(pos[:,None]-peaks[None,:],axis=2)
        j=d.argmin(axis=1);idx=np.arange(len(j))
        keep=(d[idx,j]<.90)&(d.argmin(axis=0)[j]==idx)
        if keep.sum()<max(6,math.ceil(.30*len(xyz))):continue
        if sd[keep][:,keep].max()<.60*diam:continue
        score=float(np.sum(np.exp(-d[idx,j][keep]**2/.48)*(1+np.minimum(heights[j[keep]],1.5)*.35)))
        final.append(dict(coords=pos,score=score,matched=int(keep.sum()),rms_A=float(np.sqrt(np.mean(d[idx,j][keep]**2)))))
    chosen=[]
    for row in sorted(final,key=lambda r:-r['score']):
        if any(np.sqrt(np.mean(np.sum((r['coords']-row['coords'])**2,axis=1)))<.55 for r in chosen):continue
        chosen.append(row)
        if len(chosen)==limit:break
    return chosen


def bonds(xyz):
    dist=np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)
    edge=[(i,j) for i,j in itertools.combinations(range(len(xyz)),2) if 1.12<=dist[i,j]<=1.67]
    adj=[set() for _ in xyz]
    for i,j in edge:adj[i].add(j);adj[j].add(i)
    reach={0};queue=[0]
    while queue:
        for j in adj[queue.pop()]-reach:reach.add(j);queue.append(j)
    if len(reach)!=len(xyz) or any(len(v)>4 for v in adj):raise ValueError('Select one assembled, connected, chemically reviewed molecule.')
    angles=sorted({(min(i,k),max(i,k)) for ns in adj for i,k in itertools.combinations(ns,2)}-set(edge))
    return edge,angles


def split_rows(m,labs,coords,edge,angles,occ=.72):
    from guest_paths import atom_row,edited_text
    if not .1<occ<.9:raise ValueError('Use two interior populations')
    fv=next(r for r in m.rows if r[0].upper()=='FVAR')
    if len(fv)>9:raise ValueError('No available population parameter')
    digits='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ'
    groups=[]
    by={a['label'].upper():a for a in m.parsed['atoms']}
    if any(by[k]['part']!=0 or m.h[k] or by[k]['encoded_sof']!=11 for k in labs):raise ValueError('Requires a hydrogen-free full-occupancy working component')
    for suffix in ('A','B'):
        groups.append([m.atoms[k]['element'].capitalize()+digits[(i+1)//36]+digits[(i+1)%36]+suffix for i,k in enumerate(labs)])
    used={abs(a['part']) for a in m.atoms.values() if a['part']}
    parts=[n for n in range(1,100) if n not in used][:2]
    if len(parts)!=2 or any(k.upper() in set(m.atoms)-set(labs) for group in groups for k in group):raise ValueError('Unavailable PART or atom labels')
    controls=[['SADI',esd,groups[0][i],groups[0][j],groups[1][i],groups[1][j]]
              for pairs,esd in ((edge,'.02'),(angles,'.04')) for i,j in pairs]
    atoms=[];frac=coords@np.linalg.inv(m.cart).T
    for branch,names in enumerate(groups):
        atoms.append(['PART',str(parts[branch])])
        for i,(k,label) in enumerate(zip(labs,names)):
            index=by[k]['sfac_index']
            atoms.append(atom_row(label,index,m.at[k] if branch==0 else frac[i],
                                  (1 if branch==0 else -1)*(10*len(fv)+1),max(.025,min(.10,m.atoms[k]['Ueq']))))
    atoms.append(['PART','0'])
    return edited_text(m,remove=labs,insert=atoms,controls=controls,extra_fvar=occ),groups

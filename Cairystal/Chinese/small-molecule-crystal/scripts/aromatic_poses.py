"""Fit a hypothesized carbon ring at a reviewed anchor in a current omit-map peak list."""
from itertools import permutations,product
from pathlib import Path
import math,time
import gemmi
import numpy as np
from crystal_runtime import sha,write_json
from structure_diagnostics import structure

def skeleton(kind):
    centers=[(0,0)] if kind=='benzene' else [(0,0),(0,math.sqrt(3))]
    return np.array(sorted({tuple(np.round((1.39*(x+math.cos(i*math.pi/3)),
                                           1.39*(y+math.sin(i*math.pi/3)),0.),6))
                            for x,y in centers for i in range(6)}))

def squared(x,y):
    return ((x[:,None]-y)**2).sum(axis=2)

def align(src,target,template):
    a=src.mean(0);b=target.mean(0)
    u,_,vh=np.linalg.svd((src-a).T@(target-b))
    if np.linalg.det(u@vh)<0:u[:,-1]*=-1
    return (template-a)@(u@vh)+b

def correspond(x,q,labels):
    d=squared(x,q)
    pairs=sorted((d[i,j],i,j) for i,j in zip(*np.where(d<.65**2)))
    used=set();sites={}
    for distance,i,j in pairs:
        if i not in sites and labels[j] not in used:
            sites[i]=j
            used.add(labels[j])
    return sites,d

def rank(template,q,labels):
    if len(q)<3:return []
    edges=(squared(template,template)>1.0)&(squared(template,template)<2.3)
    # Equivalent anchor/neighbour motifs need only one representative per symmetry class.
    pivots={}
    for i,near in enumerate(edges):
        if near.sum()==2:
            key=tuple(np.round(np.sort(squared(template[i:i+1],template)[0]),3))
            pivots.setdefault(key,i)
    pool=[]
    for i in pivots.values():
        motif=[i,*np.flatnonzero(edges[i])]
        for j in np.flatnonzero((np.linalg.norm(q,axis=1)>1.1)&(np.linalg.norm(q,axis=1)<1.88)):
            ds=np.linalg.norm(q-q[j],axis=1)
            for a,b in permutations(np.flatnonzero((ds>1.06)&(ds<1.76)),2):
                if len({labels[j],labels[a],labels[b]})<3:continue
                if not 1.8<np.linalg.norm(q[a]-q[b])<3.05:continue
                x=align(template[motif],q[[j,a,b]],template)
                for _ in range(5):
                    matched,d=correspond(x,q,labels)
                    if len(matched)<3:break
                    new=align(template[list(matched)],q[list(matched.values())],template)
                    if np.max(abs(new-x))<.001:break
                    x=new
                matched,d=correspond(x,q,labels);length=np.linalg.norm(x[i])
                if len(matched)<math.ceil(.65*len(template)) or not 1.18<length<1.82:continue
                # Penalize a second ring atom colliding with the anchor and poor trigonal geometry.
                if np.delete(np.linalg.norm(x,axis=1),i).min()<1.76:continue
                angles=[np.degrees(np.arccos(np.clip((x[i]@(x[i]-x[k]))/(length*np.linalg.norm(x[i]-x[k])),-1,1))) for k in motif[1:]]
                loss=(sum(d[k,l] for k,l in matched.items())+(len(x)-len(matched))*.65**2)/len(x)
                score=loss+2*(length-1.50)**2+.0003*sum((ang-120)**2 for ang in angles)
                pool.append((score,x,matched,i,length))
    poses=[]
    for hit in sorted(pool,key=lambda item:item[0]):
        if any(squared(hit[1],v[1]).min(axis=1).mean()<.09 for v in poses):continue
        poses.append(hit)
        if len(poses)==5:break
    return poses

def run(folder,stem,anchors,kind,peak_count,out,primary=None):
    start=time.monotonic();folder=Path(folder);out=Path(out)
    if out.exists():raise FileExistsError(out)
    if not 3<=peak_count<=150:raise ValueError('Expected 3 to 150 input Q peaks')
    if primary and len(anchors)!=1:raise ValueError('Specify one anchor per ordered ring')
    cif,res=(folder/(stem+ext) for ext in ('.cif','.res'))
    hashes={p.name:sha(p) for p in (cif,res)}
    _,cell,ops,atoms,parsed=structure(cif,res)
    template=skeleton(kind);cart=np.asarray(cell.orth.mat);inv=np.linalg.inv(cart)
    peaks=sorted((p for p in parsed['peaks'] if p['height']>0),key=lambda p:-p['height'])[:peak_count]
    result={}
    for lab in anchors:
        found=[a for a in atoms if a['label'].upper()==lab.upper() and a['res_context_status']=='matched']
        if len(found)!=1:raise ValueError(f'Anchor absent or ambiguous: {lab}')
        c=np.array(found[0]['xyz']);center=gemmi.Fractional(*c)
        if abs(found[0]['occupancy']-1)>.001 or sum(cell.find_nearest_pbc_image(center,gemmi.Fractional(*op.apply_to_xyz(c)),0).dist()<.02 for op in ops)!=1:
            raise ValueError(f'Anchor needs a reviewed full general site: {lab}')
        if primary:
            from aromatic_secondary import secondary_poses
            result[lab]=secondary_poses(cell,ops,atoms,peaks,c,primary,template)
            continue
        points=[];labels=[];seen=set()
        for peak in peaks:
            for op in ops:
                v=np.array(op.apply_to_xyz(peak['xyz']))
                ishift=cell.find_nearest_pbc_image(center,gemmi.Fractional(*v),0).pbc_shift
                nearest=v+ishift-c
                for trans in product((-1,0,1),repeat=3):
                    xyz=cart@(nearest+trans);key=tuple(np.round(xyz,3))
                    if np.linalg.norm(xyz)<7.0 and key not in seen:
                        seen.add(key);points.append(xyz);labels.append(peak['label'])
        poses=[]
        for score,x,match,ipso,length in rank(template,np.asarray(points),labels):
            poses.append(dict(score=float(score),attachment_site=int(ipso),attachment_distance_A=float(length),
                              fractional_coordinates=(x@inv.T+c).tolist(),matched_sites=len(match),q_labels=[labels[j] for j in match.values()]))
        result[lab]=poses
    if hashes!={p.name:sha(p) for p in (cif,res)}:raise ValueError('Source changed during fitting')
    out.parent.mkdir(parents=True,exist_ok=True)
    evidence=dict(ring=kind,primary_labels=primary,by_anchor=result,input_hashes=hashes,peaks_used=len(peaks),seconds=time.monotonic()-start,
                  model_modified=False,scope='Local starting poses only. Compare ordered and split SHELXL models, residual density and restraint sensitivity.')
    write_json(out,evidence);return evidence

"""Propose the second orientation of a reviewed carbon ring using local difference peaks."""
from itertools import permutations
import math
import gemmi
import numpy as np
from aromatic_poses import align, correspond, squared


def secondary_poses(cell, ops, atoms, peaks, anchor, primary_labels, template):
    names = [name.upper() for name in primary_labels]
    if len(names) != len(template) or len(set(names)) != len(names):
        raise ValueError('Specify each primary ring carbon once')
    primary = []
    for name in names:
        matches = [a for a in atoms if a['label'].upper()==name and a['res_context_status']=='matched']
        if len(matches)!=1 or matches[0]['element'].upper()!='C' or abs(matches[0]['occupancy']-1)>.001:
            raise ValueError('Use a reviewed ordered full-occupancy carbon ring')
        atom = matches[0]
        pos = gemmi.Fractional(*atom['xyz'])
        if sum(cell.find_nearest_pbc_image(pos,gemmi.Fractional(*op.apply_to_xyz(atom['xyz'])),0).dist()<.02 for op in ops)!=1:
            raise ValueError('Special-position rings require a site-symmetry model')
        primary.append(atom['xyz'])
    cart=np.asarray(cell.orth.mat)
    shared=(np.array(primary)-anchor)@cart.T
    distances=squared(shared,shared)
    # An averaged single-position precursor can contain visibly enlarged edges.
    edges=(distances>1.03**2)&(distances<1.95**2)
    if sorted(edges.sum(1))!=sorted(((squared(template,template)>1)&(squared(template,template)<2.3)).sum(1)):
        raise ValueError('Assemble and check the supplied primary ring before fitting')
    reached={0}
    for _ in names:
        reached.update(j for j in range(len(names)) if any(edges[j,k] for k in list(reached)))
    if len(reached)!=len(names):raise ValueError('Primary ring fragments are disconnected')
    if not 1.10<np.linalg.norm(shared,axis=1).min()<1.90:
        raise ValueError('Anchor and assembled primary ring should be directly bonded in this image')
    center=gemmi.Fractional(*np.mean(primary,axis=0))
    local=[]
    for peak in peaks:
        images=[]
        for op in ops:
            xyz=np.array(op.apply_to_xyz(peak['xyz']))
            near=cell.find_nearest_pbc_image(center,gemmi.Fractional(*xyz),0)
            images.append((near.dist(),cart@(xyz+near.pbc_shift-anchor)))
        distance,xyz=min(images,key=lambda image:image[0])
        if distance<4.3:local.append((xyz,peak['label'],peak['height']))
    if len(local)<3:return []
    strong=[j for j,r in enumerate(local[:5]) if r[2]>=.43*local[0][2]]
    if len(strong)<2:return []
    points=np.vstack([r[0] for r in local]+list(shared))
    labels=[r[1] for r in local]+names
    ds=squared(template,template)
    motifs={}
    for i,row in enumerate(ds):
        neighbors=np.flatnonzero((row>1)&(row<2.3))
        motifs.setdefault(tuple(np.round(np.sort(row),3)),[i,*neighbors[:2]])
    candidates=[]
    for j in strong:
        near=np.linalg.norm(points-points[j],axis=1)
        for a,b in permutations(np.flatnonzero((near>1.02)&(near<1.85)),2):
            if not 1.7<np.linalg.norm(points[a]-points[b])<3.1:continue
            for motif in motifs.values():
                x=align(template[motif],points[[j,a,b]],template)
                for _ in range(6):
                    d=squared(x,points)
                    direct=d.min(1)<.65**2
                    if sum(direct)<3:break
                    residual=squared(points[strong],x)
                    close=residual.min(1)<.8**2
                    extra=template[residual.argmin(1)[close]]
                    extra_targets=points[strong][close]
                    x=align(np.vstack([template[direct],extra,extra]),
                            np.vstack([points[d.argmin(1)[direct]],extra_targets,extra_targets]),template)
                matches,d=correspond(x,points,labels)
                peak_ids=[labels[k] for k in matches.values() if k<len(local)]
                primary_ids=[labels[k] for k in matches.values() if k>=len(local)]
                length=float(np.linalg.norm(x,axis=1).min())
                displaced=squared(x,shared).min(1)>.65**2
                if (len(matches)<math.ceil(.65*len(x)) or len(peak_ids)<2 or not 1.1<length<1.9
                        or sum(displaced)<2 or sum(displaced[i] and k<len(local) for i,k in matches.items())<2):
                    continue
                score=np.minimum(d.min(1),1.3).mean()+.7*np.minimum(squared(points[strong],x).min(1),1.4).mean()+.3*(length-1.51)**2
                candidates.append((score,x,length,peak_ids,primary_ids))
    best=[]
    for item in sorted(candidates,key=lambda r:r[0]):
        if any(squared(item[1],v[1]).min(1).mean()<.12 for v in best):continue
        best.append(item)
        if len(best)==5:break
    inv=np.linalg.inv(cart)
    return [dict(score=float(s),attachment_distance_A=length,matched_sites=len(q),q_labels=q,
                 shared_primary_sites=shared_ids,fractional_coordinates=(x@inv.T+anchor).tolist())
            for s,x,length,q,shared_ids in best]

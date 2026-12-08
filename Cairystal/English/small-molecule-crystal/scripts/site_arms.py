"""Trace a supplied tetrahedral skeleton with four two-bond arms in local difference density."""
from itertools import permutations
import math
import numpy as np
from guest_fourier import directions


def arms(elements, edges):
    near=[set() for _ in elements]
    for i,j in edges:
        near[i].add(j);near[j].add(i)
    centers=[i for i,n in enumerate(near) if len(n)==4]
    if len(centers)!=1 or len(elements)!=9:
        return None
    c=centers[0]; branches=[]
    for i in sorted(near[c]):
        others=near[i]-{c}
        if elements[i]!='C' or len(others)!=1:
            return None
        j=next(iter(others))
        if near[j]!={i}:
            return None
        branches.append((i,j))
    if len({elements[j] for _,j in branches})>2:
        return None
    return c,branches


def localize(grid,cart_center,elements,edges,ideal,limit=12):
    topology=arms(elements,edges)
    if not topology:
        return []
    c,branches=topology
    core=np.asarray(cart_center,dtype=float)
    def density(pos):
        arr=np.asarray(pos)
        return grid.interpolate_position_array(np.ascontiguousarray((arr+core).reshape(-1,3))).reshape(arr.shape[:-1])
    v=directions(2300)
    shell=np.linspace(2.25,2.9,10)
    # Four resolved terminal lobes whose directions allow tetrahedral coordination.
    d=density(v[:,None,:]*shell[None,:,None]);best=d.max(axis=1)
    median=float(np.median(best));mad=float(np.median(abs(best-median)))
    threshold=max(.15, median+1.5*mad)
    dirs=[]
    for j in np.argsort(-best):
        if best[j]<=threshold:break
        if all(v[j]@u < .42 for u in dirs):
            dirs.append(v[j])
        if len(dirs)==4:break
    if len(dirs)!=4:return []
    dots=np.array(dirs)@np.array(dirs).T
    if np.max(dots[np.triu_indices(4,1)])>.20:return []
    ideal=np.asarray(ideal)
    positions=[]
    choices={}
    for i,j in branches:
        cn=np.linalg.norm(ideal[i]-ideal[c]);ct=np.linalg.norm(ideal[j]-ideal[i]);nt=np.linalg.norm(ideal[j]-ideal[c])
        for l,u in enumerate(dirs):
            t=u*nt
            along=(cn*cn+nt*nt-ct*ct)/(2*nt)
            radius=np.sqrt(max(0,cn*cn-along*along))
            e=np.eye(3)[np.argmin(abs(u))];a=np.cross(u,e);a/=np.linalg.norm(a);b=np.cross(u,a)
            ph=np.arange(0,360,7.5)*np.pi/180
            ps=along*u+radius*(a*np.cos(ph[:,None])+b*np.sin(ph[:,None]))
            choices[i,l]=ps,t,density(ps),float(density(t))
    seen=set()
    for perm in permutations(range(4)):
        assignment=tuple(sorted((l,elements[j]) for (_,j),l in zip(branches,perm)))
        if assignment in seen:continue
        seen.add(assignment)
        coords=np.empty((1,0,3));scores=np.zeros(1);ends=[]
        for k,((i,j),l) in enumerate(zip(branches,perm)):
            ps,t,h,ht=choices[i,l]
            merit=scores[:,None]+h[None]+ht*({'Cl':17,'Br':35}.get(elements[j],6)/6)
            for n,(old_i,_) in enumerate(branches[:k]):
                expected=np.linalg.norm(ideal[old_i]-ideal[i])
                dist=np.linalg.norm(coords[:,n,None]-ps[None],axis=2)
                merit-=((dist-expected)/.17)**2*.42
            for previous in ends:merit-=np.maximum(0,2.35-np.linalg.norm(ps-previous,axis=1))[None,:]**2*4
            idx=np.argsort(-merit.ravel())[:220];a,b=np.unravel_index(idx,merit.shape)
            coords=np.concatenate((coords[a],ps[b,None,:]),axis=1);scores=merit[a,b];ends.append(t)
        picked=[]
        for v0,score in zip(coords,scores):
            if any(np.linalg.norm(v0-prev)<.50 for prev in picked):continue
            picked.append(v0);x=np.zeros((len(elements),3))
            for n,(i,j) in enumerate(branches):x[i]=v0[n];x[j]=ends[n]
            positions.append(dict(score=float(score),cartesian=(x+core).tolist(),conformer=0))
            if len(picked)==3:break
    return sorted(positions,key=lambda r:-r['score'])[:limit]

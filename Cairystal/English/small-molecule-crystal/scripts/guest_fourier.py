"""Trace a short carbon sequence on the current native difference Fourier grid."""
import math
import numpy as np
from chain_scope import unit
from guest_paths import image_near


def directions(n):
    t=np.arange(n)+.5
    z=1.-2*t/n;phi=np.pi*(3.-np.sqrt(5))*t
    return np.column_stack((np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z))


def extend(previous,current):
    e=unit(current-previous)
    seed=np.eye(3)[np.argmin(np.abs(e),axis=1)]
    u=unit(np.cross(e,seed));v=np.cross(e,u)
    theta=np.radians(np.repeat([104.,112.,120.],36))
    phi=np.radians(np.tile(np.arange(0,360,10),3))
    return current[:,None,:]+1.52*(-np.cos(theta)[None,:,None]*e[:,None,:]+np.sin(theta)[None,:,None]*(
            np.cos(phi)[None,:,None]*u[:,None,:]+np.sin(phi)[None,:,None]*v[:,None,:]))


def distinct(scores,points,limit,quant=.24):
    flat=scores.ravel()
    order=np.argsort(-flat,kind='stable')
    seen=set();chosen=[]
    for i in order:
        if not np.isfinite(flat[i]):break
        key=tuple(np.rint(points[i].ravel()/quant).astype(int))
        if key in seen:continue
        seen.add(key);chosen.append(i)
        if len(chosen)>=limit:break
    return chosen


def traced(grid,seed,scores,depth,*,expected=None,obstacles=None,sigma=0,occupied=None):
    """Return angularly diverse connected paths for every tested length."""
    histories=seed
    stages=[]
    for j in range(depth):
        points=extend(histories[:,-2,:],histories[:,-1,:])
        flat=points.reshape(-1,3)
        density=grid.interpolate_position_array(np.ascontiguousarray(flat)).reshape(points.shape[:2])
        merit=scores[:,None]+density.copy()
        if occupied is not None:
            merit-=1.25*np.exp(-np.sum((points-occupied[j])**2,axis=2)/.17)
        if sigma:
            merit[density<max(.15,3*sigma)]=-np.inf
        if expected is not None:
            dx=np.linalg.norm(points-expected[j],axis=2)
            merit-=.19*dx**2;merit[dx>1.5]=-np.inf
        for p in histories[:,:-2,:].transpose(1,0,2):
            merit[np.linalg.norm(points-p[:,None],axis=2)<2.12]=-np.inf
        if obstacles is not None:
            for x in obstacles:merit[np.sum((points-x)**2,axis=2)<2.55**2]=-np.inf
        marker=np.stack([np.broadcast_to(histories[:,-1:, :],points.shape),points],axis=2).reshape(len(flat),2,3)
        take=distinct(merit,marker,100)
        if not take:break
        ii,jj=np.unravel_index(take,merit.shape)
        histories=np.concatenate([histories[ii],points[ii,jj,None,:]],axis=1)
        scores=merit[ii,jj]
        stages.append((histories,scores))
    return stages


def inversion_halves(m,site,grid):
    center=m.cart@(site['translation']/2)
    expected=np.asarray(site['xyz'])@m.cart.T
    a=center+.76*directions(540)
    delta=np.linalg.norm(a-expected[0],axis=1)
    values=grid.interpolate_position_array(np.ascontiguousarray(a))-.15*delta**2
    values[delta>1.15]=-np.inf
    i=distinct(values,a,120,.16)
    shell=traced(grid,np.stack([2*center-a[i],a[i]],axis=1),values[i],len(expected)-1,expected=expected[1:])
    if len(shell)!=len(expected)-1:return []
    poses=shell[-1][0][:,1:,:]
    first=poses[0]
    def distinct_branch(alt):
        delta=np.linalg.norm(first-alt,axis=1)
        return np.sum(delta>.48)>=2 and np.mean(delta)>.46
    for alt in poses[1:]:
        if distinct_branch(alt):
            return [(p-center)[::-1] for p in (first,alt)]
    # The major peak can occupy all slots in the first beam. Search again,
    # discounting volume already assigned. The resulting path still has to
    # survive a native fit to the unaltered measured intensities.
    values-=1.25*np.exp(-np.sum((a-first[0])**2,axis=1)/.17)
    i=distinct(values,a,120,.16)
    shell=traced(grid,np.stack([2*center-a[i],a[i]],axis=1),values[i],len(expected)-1,
                 expected=expected[1:],occupied=first[1:])
    if len(shell)==len(expected)-1:
        for alt in shell[-1][0][:,1:,:]:
            if distinct_branch(alt):
                return [(p-center)[::-1] for p in (first,alt)]
    return []


def asymmetric_paths(m,site,grid):
    """Trace the entire guest without pinning its middle bond to the inversion centre."""
    half=np.asarray(site['xyz'])[::-1]@m.cart.T
    centre=m.cart@(site['translation']/2)
    expected=np.vstack([half,2*centre-half[::-1]])
    rays=directions(96)
    starts=np.vstack([half[0],half[0]+.45*rays,half[0]+.85*rays])
    ends=starts[:,None,:]+1.52*rays
    first=grid.interpolate_position_array(np.ascontiguousarray(starts))
    last=grid.interpolate_position_array(np.ascontiguousarray(ends.reshape(-1,3))).reshape(ends.shape[:2])
    delta=np.linalg.norm(ends-expected[1],axis=2)
    score=first[:,None]+last-.2*delta**2
    score[delta>1.05]=-np.inf
    seeds=np.stack([np.broadcast_to(starts[:,None,:],ends.shape),ends],axis=2).reshape(-1,2,3)
    take=distinct(score,seeds,100,.22)
    if not take:return []
    layers=traced(grid,seeds[take],score.ravel()[take],len(expected)-2,expected=expected[2:])
    if len(layers)!=len(expected)-2:return []
    selected=[]
    for path in layers[-1][0]:
        inverse=2*centre-path[::-1]
        if max(np.linalg.norm(path-inverse,axis=1))<.45:continue
        if any(min(np.max(np.linalg.norm(path-p,axis=1)),
                   np.max(np.linalg.norm(inverse-p,axis=1)))<.50 for p in selected):continue
        selected.append(path.copy())
        if len(selected)==2:break
    return selected

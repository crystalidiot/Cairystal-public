"""Trace the weak conformer in a map with the stronger conformer retained."""
import numpy as np
from chain_scope import unit
from pathlib import Path
import json

def retrace(base,out,site,primary,software):
    from candidate_trials import execute
    from crystal_runtime import write_json
    from disorder_native import model
    from common_disorder import pos
    from chain_scope import density_grid,measure_trial
    folder=out/'secondary';folder.mkdir()
    native=out/primary['name'];paired=native/'paired'
    _,cell,_,atoms,_=model(paired);_,_,_,original,_=model(base)
    plan=json.loads((out/(primary['name']+'_plan.json')).read_text('utf8'))
    result=json.loads((native/'result.json').read_text('utf8'))
    cfg=plan['common_disorder'];keys=cfg['atoms']
    mapping=next(e['split_fragment']['mapping'] for e in result['edits'] if 'split_fragment' in e)
    n=len(primary['bonds'])//2
    losses=[sum((v['length_A']-1.52)**2 for v in seq) for seq in (primary['bonds'][:n],primary['bonds'][n:])]
    keep,omit=('A','B') if losses[0]<losses[1] else ('B','A')
    good=np.array([pos(cell,atoms[mapping[k][keep]]) for k in keys])
    record=execute(paired,folder/'map',dict(name='secondary_map',kind='omit_map',cycles=0,
        omit_atoms=[mapping[k][omit] for k in keys],evidence={'branch_geometry_loss':losses,'keep':keep},
        reason='Locate the weaker trace with density of the other branch retained.'),software)
    answer=dict(map_status=record['status'],trials=[])
    if not record.get('map_fcf'):return answer
    grid=density_grid(record['map_fcf']);xyz={k:np.array(pos(cell,a)) for k,a in original.items()}
    for k in site['path']:
        if k in mapping and k not in keys:xyz[k]=np.array(pos(cell,atoms[mapping[k][keep]]))
    for i,points in enumerate(trace(grid,site,keys,xyz,good)[:2]):
        name=f'retrace_{i+1}'
        cfg['map_chain'].update(A=good.tolist(),B=points.tolist())
        cfg.update(occupancy_start=.67,adp='ANI');plan.update(name=name,cycles=18)
        write_json(out/(name+'_plan.json'),plan)
        r=execute(base,out/name,plan,software)
        answer['trials'].append(measure_trial(out/name,keys,site,r,None))
    return answer
def trace(grid,site,keys,xyz,good):
    path=site['path'];lo=path.index(keys[0]);hi=path.index(keys[-1])
    anchors=(site['anchors']+path[path.index(site['union'][0]):lo])[-3:]
    traj=np.array([[xyz[k] for k in anchors]]);scores=np.zeros(1)
    ang=np.radians(np.arange(-180,180,12));theta=np.radians(112)
    for j,k in enumerate(keys):
        a,b,c=[traj[:,i,:] for i in (-3,-2,-1)];e=unit(c-b);u=a-b;u=unit(u-(u*e).sum(1)[:,None]*e)
        ends=c[:,None,:]+1.52*(-np.cos(theta)*e[:,None,:]+np.sin(theta)*(
            np.cos(ang)[None,:,None]*u[:,None,:]+np.sin(ang)[None,:,None]*np.cross(e,u)[:,None,:]))
        rr=grid.interpolate_position_array(np.ascontiguousarray(ends.reshape(-1,3))).reshape(ends.shape[:2])
        shift=np.linalg.norm(ends-xyz[k],axis=2);same=np.linalg.norm(ends-good[j],axis=2)
        merit=scores[:,None]+rr-.12*shift**2-.65*np.exp(-same**2/.14)
        merit[shift>2.6]=-np.inf
        for prior in traj[:,:-2,:].transpose(1,0,2):
            merit[np.linalg.norm(ends-prior[:,None,:],axis=2)<2.15]=-np.inf
        if k==keys[-1] and hi+1<len(path):
            shared=xyz[path[hi+1]]
            merit-=10*(np.linalg.norm(ends-shared,axis=2)-1.52)**2
            merit-=3*(np.linalg.norm(traj[:,-1,:]-shared,axis=1)[:,None]-2.51)**2
        out=[];seen=set()
        for idx in np.argsort(-merit.ravel()):
            i,t=np.unravel_index(idx,merit.shape)
            if not np.isfinite(merit[i,t]):break
            marker=tuple(np.rint(ends[i,t]/.18).astype(int))+tuple(np.rint(traj[i,-1]/.35).astype(int))
            if marker in seen:continue
            seen.add(marker);out.append((i,t))
            if len(out)==200:break
        if not out:return []
        i,t=np.array(out).T;traj=np.concatenate((traj[i],ends[i,t,None,:]),axis=1);scores=merit[i,t]
    selected=[]
    for pts in traj[:,3:]:
        if sum(np.linalg.norm(pts-good,axis=1)>.45)<2:continue
        if any(np.sqrt(np.mean(np.sum((pts-prior)**2,axis=1)))<.7 for prior in selected):continue
        selected.append(pts)
        if len(selected)==3:break
    return selected


"""2D-confirmed saturated-chain reconstruction; density ranks bounded torsion beams.

The supplied graph establishes single bonds, not coordinates. Rebuilding is a
candidate comparison, not a reason to force a poor averaged chain to look normal.
"""
from pathlib import Path
import json,math
import numpy as np
import gemmi
from disorder_native import model,replace_fragment,run_native,score
from crystal_runtime import write_json

def verified_context(base,context):
    from structure_diagnostics import digest
    from hydrogen_plan import parse_graph
    if not isinstance(context,dict) or context.get('origin') not in {'supplied_2d','reviewed_chemistry'}:raise ValueError('Explicit reviewed graph provenance required')
    if context.get('hkl_sha256')!=digest(Path(base)/'case.hkl'):raise ValueError('Chemical graph belongs to different reflection data')
    graph=context['graph'];by,adj=parse_graph(graph);mp={k:v.upper() for k,v in context['mapping'].items()}
    if set(mp)!=set(by) or len(set(mp.values()))!=len(mp):raise ValueError('Unique complete graph mapping required')
    _,_,_,atoms,_=model(base)
    for k,a in by.items():
        if mp[k] not in atoms or atoms[mp[k]]['element'].upper()!=a['element'].upper():raise ValueError('Current atom identity/mapping conflicts with reviewed graph')
    return by,adj,mp

def chain_paths(by,adj):
    paths=[];seen=set()
    for end,a in by.items():
        anchor=None
        if a['element']!='C' or a.get('hydrogens')!=3 or len(adj[end])!=1:continue
        path=[end];prev=None;current=end
        while True:
            options=[x for x in adj[current] if x!=prev]
            if len(options)!=1:break
            nxt=options[0]
            if adj[current][nxt]!=1:break
            if by[nxt]['element']!='C' or by[nxt].get('hydrogens')!=2 or len(adj[nxt])!=2:
                anchor=nxt;break
            if nxt in path:break
            path.append(nxt);prev,current=current,nxt
        else:continue
        if not 3<=len(path)<=12 or anchor is None or anchor in path:continue
        path=list(reversed(path));key=tuple(path)
        if key not in seen:paths.append((anchor,path));seen.add(key)
    return paths

def internal(a,b,c,torsion,length=1.52,angle=112.):
    e=np.asarray(c,dtype=float)-np.asarray(b,dtype=float)
    if np.linalg.norm(e)<.01:raise ValueError('Coincident anchors do not define chain torsion')
    e/=np.linalg.norm(e);u=np.asarray(a,dtype=float)-np.asarray(b,dtype=float);u-=np.dot(u,e)*e
    if np.linalg.norm(u)<.05:raise ValueError('Collinear anchors do not define chain torsion')
    u/=np.linalg.norm(u);v=np.cross(e,u);theta=math.radians(angle);tau=math.radians(torsion)
    return np.asarray(c)+length*(-math.cos(theta)*e+math.sin(theta)*(math.cos(tau)*u+math.sin(tau)*v))

def beam_candidates(base,context,width=24,limit=4):
    by,adj,mp=verified_context(base,context);b,cell,ops,atoms,parsed=model(base);paths=chain_paths(by,adj);out=[]
    def cart(x):p=cell.orthogonalize(gemmi.Fractional(*x));return np.array([p.x,p.y,p.z])
    def near(x,origin):
        im=cell.find_nearest_pbc_image(gemmi.Fractional(*origin),gemmi.Fractional(*x),0);return [x[i]+im.pbc_shift[i] for i in range(3)]
    for anchor,path in paths[:2]:
        labels=[mp[x] for x in path];allkeys=[mp[anchor]]+labels
        if any(atoms[k].get('part',0) or atoms[k].get('occupancy')!=1 for k in allkeys):continue
        # Special-site chains require an explicit configuration route, not this beam.
        if any(sum(cell.find_nearest_pbc_image(gemmi.Fractional(*atoms[k]['xyz']),gemmi.Fractional(*o.apply_to_xyz(atoms[k]['xyz'])),0).dist()<.001 for o in ops)!=1 for k in allkeys):continue
        anchors=[x for x in adj[anchor] if x!=path[0]]
        if not anchors:continue
        a0=atoms[mp[anchors[0]]]['xyz'];b0=near(atoms[mp[anchor]]['xyz'],a0);c0=near(atoms[labels[0]]['xyz'],b0)
        initial=[cart(a0),cart(b0),cart(c0)];targets=[];last=c0
        for label in labels[1:]:last=near(atoms[label]['xyz'],last);targets.append(cart(last))
        peaks=[]
        for q in parsed['peaks']:
            if q['height']<.35:continue
            for target in targets:
                f=cell.fractionalize(gemmi.Position(*target));p=cart(near(q['xyz'],list(f)))
                if np.linalg.norm(p-target)<2:peaks.append((p,q['height']))
        beam=[(0.,initial,[])]
        for i,target in enumerate(targets):
            expanded=[]
            for cost,pts,history in beam:
                e=pts[-1]-pts[-2];e=e/np.linalg.norm(e);u=pts[-3]-pts[-2];u=u-np.dot(u,e)*e;u=u/np.linalg.norm(u);v=np.cross(e,u)
                relative=target-pts[-1];measured=math.degrees(math.atan2(float(np.dot(relative,v)),float(np.dot(relative,u))))
                angles=sorted(set(([-180.,-60.,60.] if i else list(range(-180,180,30)))+[round(measured,3)]))
                for torsion in angles:
                    p=internal(*pts[-3:],torsion)
                    if min(np.linalg.norm(p-x) for x in pts[:-2])<1.7:continue
                    d=float(np.linalg.norm(p-target));support=max((h*math.exp(-float(np.linalg.norm(p-q))**2/.18) for q,h in peaks),default=0.)
                    expanded.append((cost+d*d-.15*min(support,4),pts+[p],history+[torsion]))
            beam=sorted(expanded,key=lambda x:x[0])[:width]
            if not beam:break
        distinct=[]
        for cost,pts,torsions in beam:
            if len(pts)!=len(labels)+2:continue
            positions=pts[3:]
            if any(math.sqrt(sum(float(np.linalg.norm(p-q))**2 for p,q in zip(positions,old['cart']))/len(positions))<.35 for old in distinct):continue
            matches=[{'atom':labels[i+1],'distance_A':float(np.linalg.norm(p-q)),'peak_height':h} for i,p in enumerate(positions) for q,h in peaks if np.linalg.norm(p-q)<.5]
            frac={label:list(cell.fractionalize(gemmi.Position(*p))) for label,p in zip(labels[1:],positions)}
            item={'family':'alkyl_chain','axis':[mp[anchor],labels[0]],'atoms':labels[1:],'positions':frac,'torsions':torsions,'cart':positions,'score':cost,'peak_support':matches,'hydrogens':{mp[k]:by[k]['hydrogens'] for k in path[1:]}}
            distinct.append(item)
            if len(distinct)>=limit:break
        out.extend({k:v for k,v in x.items() if k!='cart'} for x in distinct)
    return out

def bond_conflicts(base,context,selected):
    by,adj,mp=verified_context(base,context);_,cell,_,atoms,_=model(base);bad=[];done=set()
    for k in selected:
        ids=[i for i,v in mp.items() if v==k.upper()]
        if not ids:continue
        for j,order in adj[ids[0]].items():
            a,c=k.upper(),mp[j];key=frozenset([a,c])
            if key in done or order!=1 or {atoms[a]['element'],atoms[c]['element']}!={'C'}:continue
            done.add(key);d=cell.find_nearest_pbc_image(gemmi.Fractional(*atoms[a]['xyz']),gemmi.Fractional(*atoms[c]['xyz']),0).dist()
            if not 1.40<=d<=1.65:bad.append({'bond':[a,c],'distance_A':d,'expected':'supplied saturated C-C single bond'})
    return bad

def run(base,out,software,context):
    out=Path(out);out.mkdir(exist_ok=False)
    by,adj,mp=verified_context(base,context);paths=chain_paths(by,adj)
    bad=bond_conflicts(base,context,[mp[k] for _,path in paths for k in path])
    proposals=beam_candidates(base,context) if bad else []
    write_json(out/'proposals.json',proposals);trials=[]
    for i,p in enumerate(proposals):
        try:
            chain=[p['axis'][1]]+p['atoms']
            restraints=['DFIX 1.52 .02 '+' '.join(chain[j]+' '+chain[j+1] for j in range(len(chain)-1)),'DANG 2.52 .04 '+' '.join(chain[j]+' '+chain[j+2] for j in range(len(chain)-2))]
            text=replace_fragment(base,p['positions'],p['hydrogens'],extra=restraints);r=run_native(base,out/('screen_'+str(i+1)),text,software,cycles=6,full=False)
            if r.get('paired'):
                r['bond_conflicts']=bond_conflicts(r['paired'],context,p['atoms']);r['chemical_conflicts']=len(r['bond_conflicts'])
            r['proposal']=i;trials.append(r)
        except ValueError as e:trials.append({'status':'failed','error':str(e),'proposal':i})
    ranked=sorted([x for x in trials if x['status']=='refined_candidate'],key=score);final=[]
    for i,r in enumerate(ranked[:2]):
        p=proposals[r['proposal']];text=(Path(r['paired'])/'case.res').read_text('latin1');v=run_native(base,out/('full_'+str(i+1)),text,software,full=True)
        if v.get('paired'):v['bond_conflicts']=bond_conflicts(v['paired'],context,p['atoms']);v['chemical_conflicts']=len(v['bond_conflicts'])
        v['proposal']=r['proposal'];final.append(v)
    from disorder_native import viable_candidate
    eligible=[x for x in final if x.get('chemical_conflicts')==0 and viable_candidate(base,x)]
    result={'status':'candidate_comparison_ready' if eligible else 'no_chemically_supported_rebuild','screens':trials,'finalists':final,'working_candidate':min(eligible,key=score).get('paired') if eligible else None,'model_adopted':False,'reason':'Known single bonds unlock internal-coordinate reconstruction. Only density-supported alternate configurations should later be split; a rigid rotation cannot repair distorted bond lengths.'}
    write_json(out/'result.json',result);return result

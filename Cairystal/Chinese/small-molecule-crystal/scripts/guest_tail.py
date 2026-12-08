"""Trace competing positive residual-peak paths from a supported partial guest."""
import math
import numpy as np
from guest_paths import atom_row, carbon_names, edited_text, image_near


def find(m,prior):
    wanted=prior.get('endpoints') or []
    if not isinstance(wanted,list) or not all(isinstance(k,str) for k in wanted):
        raise ValueError('endpoints must be an array of current atom labels')
    wanted={k.upper() for k in wanted}
    if wanted-set(m.atoms):raise ValueError('Guest endpoint absent from the current model')
    sites=[]
    for end in sorted(m.heavy):
        e=m.atoms[end];part=e['part']
        if wanted and end not in wanted:continue
        if e['element'].upper()!='C' or part is None or m.h[end] or e['afix']!=0:continue
        if not .05<e['occupancy']<=1 or not wanted and (not part or e['occupancy']>=.98):continue
        others=[k for k in m.heavy if m.atoms[k]['part'] in (part,0) and m.atoms[k]['residue']==e['residue']]
        def adjacent(k):
            hits=[]
            for other in others:
                if other==k:continue
                y=image_near(m.cell,m.at[k],m.at[other])
                d=m.length(m.at[k],y)
                if .85<d<1.79:hits.append((other,d))
            return hits
        edges=adjacent(end)
        if len(edges)!=1:continue
        parent,d=edges[0]
        if m.atoms[parent]['element'].upper()!='C' or not 1.37<=d<=1.67:continue
        # Unlabelled search requires the structural signature of a partial ester:
        # a methyl-substituted alkene preceding the open allylic C and an ester upstream.
        if not wanted:
            others2=[(k,d) for k,d in adjacent(parent) if k!=end and m.atoms[k]['element'].upper()=='C']
            double=[k for k,d in others2 if 1.19<d<1.445 and len(m.h[k])<=1]
            methyl=[k for k,d in others2 if len(m.h[k])==3]
            if len(double)!=1 or len(methyl)!=1:continue
            reaches_ester=False
            for bridge,d in adjacent(double[0]):
                if bridge==parent or m.atoms[bridge]['element'].upper()!='C':continue
                for oxygen,d in adjacent(bridge):
                    if m.atoms[oxygen]['element'].upper()!='O':continue
                    for acyl,d in adjacent(oxygen):
                        if acyl==bridge or m.atoms[acyl]['element'].upper()!='C':continue
                        if any(m.atoms[k]['element'].upper()=='O' and k!=oxygen and 1.10<d<1.39 for k,d in adjacent(acyl)):
                            reaches_ester=True
            if not reaches_ester:continue
        sites.append(dict(kind='tail',key=('tail',parent,end),parent=parent,end=end,steps=prior['steps'],terminal=prior.get('terminal'),
            evidence=dict(route='saturated_guest_extension',anchor_labels=[parent,end],part=part,
                          parent_distance_A=d if wanted else edges[0][1],remaining_steps_tested=prior['steps'],basis=prior['basis'])))
    return sites


def paths(m,s):
    end=s['end'];parent=s['parent'];origin=m.at[end]
    start=image_near(m.cell,origin,m.at[parent])
    rms=m.block.find_value('_refine_diff_density_rms')
    import gemmi
    noise=gemmi.cif.as_number(rms) if rms else 0.
    threshold=max(.25,3*noise) if math.isfinite(noise) else .25
    peaks=[]
    for q in m.parsed['peaks']:
        if q['height']<threshold:continue
        for oi,op in enumerate(m.ops):
            y=image_near(m.cell,origin,op.apply_to_xyz(q['xyz']))
            if m.length(y,origin)>s['steps']*1.9+.1:continue
            if any(m.length(y,z[1])<.05 for z in peaks):continue
            peaks.append((q['label'],y,q['height'],oi))
    obstacles=[]
    for lab in m.heavy:
        for op in m.ops:
            y=image_near(m.cell,origin,op.apply_to_xyz(m.at[lab]))
            if m.length(y,origin)<=s['steps']*1.9+3.1:
                if lab in (end,parent) and (m.length(y,origin)<.02 or m.length(y,start)<.02):continue
                obstacles.append((m.cart@y))
    obstacles=np.asarray(obstacles)
    states=[(0.,[],[start,origin])];all_rows=[]
    for j in range(s['steps']):
        options=[]
        for score,chain,xyz in states:
            prev,x=xyz[-2:]
            for idx,(label,y,height,oi) in enumerate(peaks):
                if any(peaks[i][0]==label for i in chain):continue
                dd=m.length(x,y)
                if not 1.10<dd<1.90:continue
                u=m.cart@(prev-x);v=m.cart@(y-x)
                ang=math.degrees(math.acos(float(np.clip(u@v/(np.linalg.norm(u)*dd),-1.,1.))))
                if not 85<ang<142:continue
                if any(m.length(y,z)<2.10 for z in xyz[:-1]):continue
                if len(obstacles) and np.min(np.linalg.norm(obstacles-m.cart@y,axis=1))<2.55:continue
                value=score+((dd-1.52)/.19)**2+((ang-112)/18)**2-1.4*min(height,2)
                options.append((value,chain+[idx],xyz+[y]))
        states=sorted(options,key=lambda x:(x[0],x[1]))[:30]
        if not states:break
        all_rows.append(states)
    selected=[]
    # Balance a one-bond continuation against the deepest connected path, and
    # reserve a slot for a physically distinct alternative when one exists.
    for layer in ([all_rows[-1],all_rows[0],all_rows[-1]] if all_rows else []):
        for row in layer:
            if any(len(row[1])==len(old[1]) and max(m.length(x,y) for x,y in zip(row[2],old[2]))<.45 for old in selected):continue
            selected.append(row);break
    found=[(xyz[2:],[(peaks[i][0],peaks[i][2],peaks[i][3]) for i in chain]) for _,chain,xyz in selected]
    if s.get('grid') is not None:
        from guest_fourier import traced
        grid=s['grid'];sigma=float(np.std(np.asarray(grid),dtype=np.float64))
        seeds=np.array([[m.cart@start,m.cart@origin]])
        layers=traced(grid,seeds,np.zeros(1),s['steps'],obstacles=obstacles,sigma=sigma)
        added=0
        for traj,_ in [*layers[::-1],*layers[-1:]]:
            for h in traj:
                coords=h[2:] @ np.linalg.inv(m.cart).T
                if any(len(coords)==len(old) and max(m.length(x,y) for x,y in zip(coords,old))<.48 for old,_ in found):continue
                values=grid.interpolate_position_array(np.ascontiguousarray(h[2:]))
                found.append((list(coords),[('Fourier',float(v),None) for v in values]))
                added+=1;break
            if added==3:break
    return found


def plans(m,s):
    end=s['end'];parent=s['parent'];e=m.atoms[end]
    sfac=next(a['sfac_index'] for a in m.parsed['atoms'] if a['label'].upper()==end)
    for i,(points,peak_info) in enumerate(paths(m,s),1):
        labels=carbon_names(m,len(points));chain=[parent,end]+labels
        restraints=[['DFIX','1.52','.025',a,b] for a,b in zip(chain[1:],chain[2:])]
        restraints += [['DANG','2.52','.05',a,b] for a,b in zip(chain,chain[2:])]
        insert=[atom_row(k,sfac,x,e['encoded_sof'],max(.04,min(.14,e['Ueq']))) for k,x in zip(labels,points)]
        # Keep the last atom uncapped: the next unlocated atom and its H orientation are unresolved.
        controls=restraints+[['HFIX','23',*chain[1:-1]]]
        if len(labels)==s.get('terminal'):controls.append(['HFIX','137',labels[-1]])
        yield dict(name=f'extension_{i}',rows=edited_text(m,insert=insert,controls=controls,at=end),
                   release=restraints,branches=[dict(names=chain,new=labels,skip_bonds=1)],
                   evidence=dict(**s['evidence'],peak_labels_heights_operators=peak_info))

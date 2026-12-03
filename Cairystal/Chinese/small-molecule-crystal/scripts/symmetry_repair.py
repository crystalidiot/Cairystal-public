"""Same-cell supergroup evidence and mirror-related tBu configuration trials.

No change of basis, atom typing, solvent identity or reflection deletion. Both
measured intensities and coordinates must support a supergroup hypothesis.
"""
from pathlib import Path
import math,json
import numpy as np
import gemmi
from disorder_native import model,children,run_native,score,viable_candidate
from crystal_session import logical_text
from crystal_runtime import write_json
from audit_occupancy import audit
from measured_seed import read_general,test_rotation

def normop(op):return op.wrap().triplet()
def samecell_candidates(base,limit=2):
    b,cell,ops,atoms,parsed=model(base);acc=audit(Path(base)/'case.res',gemmi)
    if any(a.get('part') or a.get('residue')!='0' or abs(a['inferred_cif_occupancy']-1)>1e-5 for a in acc['atoms'] if a['element']!='H'):return []
    if any(r[0].upper() in {'TWIN','BASF','ABIN','EXYZ','EADP','FRAG'} for r in parsed['rows']):return []
    existing={normop(o) for o in ops};data,_=read_general(Path(base)/'case.hkl');heavy=[a for a in atoms.values() if a['element']!='H'];expanded={}
    for a in heavy:expanded[a['label'].upper()]=[gemmi.Fractional(*o.apply_to_xyz(a['xyz'])) for o in ops]
    found=[];used=set()
    for sg in gemmi.spacegroup_table():
        newops=list(sg.operations());key=frozenset(normop(o) for o in newops)
        if key in used or not len(ops)<len(newops)<=min(48,len(ops)*2) or not existing<key or not cell.is_compatible_with_spacegroup(sg,.01):continue
        used.add(key);extra=[o for o in newops if normop(o) not in existing and o.det_rot()>0]
        unique={tuple(sum(o.rot,[])):o for o in extra};evidence=[];dist=[]
        for op in unique.values():
            v=test_rotation(op,data);evidence.append(v)
            if v['decision']!='supported':break
            for a in heavy:
                q=gemmi.Fractional(*op.apply_to_xyz(a['xyz']))
                dist.append(min(cell.find_nearest_pbc_image(q,p,0).dist() for z in heavy if z['element']==a['element'] for p in expanded[z['label'].upper()]))
        if evidence and all(x['decision']=='supported' for x in evidence) and dist and max(dist)<.15 and (sum(d*d for d in dist)/len(dist))**.5<.08:
            found.append({'space_group':sg.xhm(),'operations':[o.triplet() for o in newops],'coordinate_max_A':max(dist),'coordinate_rms_A':(sum(d*d for d in dist)/len(dist))**.5,'intensity_evidence':evidence,'basis':'same cell, original setting, exact subgroup inclusion; independent measured intensity pairs and current positions'})
    return sorted(found,key=lambda x:(x['coordinate_rms_A'],x['space_group']))[:limit]

def project(base,candidate):
    b,cell,ops,atoms,parsed=model(base);newops=[gemmi.Op(x) for x in candidate['operations']];heavy=[a for a in parsed['atoms'] if a['element']!='H'];hs=children(parsed);used=set();sites=[];mapping={}
    for a in heavy:
        if a['label'].upper() in used:continue
        points=[];members=set()
        for z in heavy:
            if a['element']!=z['element']:continue
            for op in newops:
                p=gemmi.Fractional(*op.apply_to_xyz(z['xyz']));im=cell.find_nearest_pbc_image(gemmi.Fractional(*a['xyz']),p,0)
                if im.dist()<.15:points.append([list(p)[i]+im.pbc_shift[i] for i in range(3)]);members.add(z['label'].upper())
        xyz=[sum(p[i] for p in points)/len(points) for i in range(3)];orbit=[]
        for op in newops:
            p=gemmi.Fractional(*op.apply_to_xyz(xyz))
            if all(cell.find_nearest_pbc_image(p,q,0).dist()>.001 for q in orbit):orbit.append(p)
        hsignatures={tuple(sorted(h['afix'] for h in hs[k])) for k in members}
        if len(hsignatures)>1:raise ValueError('Symmetry-related sites disagree in current hydrogen chemistry')
        sites.append({'label':a['label'],'sfac':a['sfac_index'],'element':a['element'],'xyz':xyz,'multiplicity':len(orbit),'sof':10+len(orbit)/len(newops),'members':sorted(members),'H':hs[a['label'].upper()]})
        for k in members:mapping[k]=a['label']
        used|=members
    acc=audit(Path(base)/'case.res',gemmi);composition=acc['modeled_unit_cell_composition'];model_comp={}
    for a in sites:model_comp[a['element']]=model_comp.get(a['element'],0)+a['multiplicity']
    if any(abs(model_comp.get(k,0)-v)>.01 for k,v in composition.items() if k!='H'):raise ValueError('Higher symmetry changed heavy-atom content')
    out=[];latt={'P':1,'I':2,'R':3,'F':4,'A':5,'B':6,'C':7}[gemmi.SpaceGroup(candidate['space_group']).centring_type()];latt=latt if gemmi.SpaceGroup(candidate['space_group']).is_centrosymmetric() else -latt
    # Retain data controls, but reject restraints whose equivalence needs nontrivial remapping.
    if any(r[0].upper() in {'DFIX','DANG','SADI','SAME','RIGU','SIMU','ISOR','DELU','FLAT'} for r in parsed['rows']):raise ValueError('Existing restraint transformation needs review')
    keep={'CELL','ZERR','SFAC','UNIT','TEMP','WGHT','FVAR','MERG','OMIT','SHEL','DISP','SIZE'}
    out += [r for r in parsed['rows'] if r[0].upper() in {'CELL','ZERR'}]
    out+=['LATT '+str(latt)]+['SYMM '+o.triplet().upper() for o in gemmi.SpaceGroup(candidate['space_group']).operations().sym_ops if o.triplet()!='x,y,z' and (latt<0 or o.det_rot()>0)]
    out += [r for r in parsed['rows'] if r[0].upper() in keep-{'CELL','ZERR'}]
    for a in sites:
        hs0=a['H']
        if hs0:
            code=hs0[0]['afix']
            if code not in {13,23,33,43,83,93,123,137,147,163}:raise ValueError('Unsupported H reconstruction on symmetry change')
            out+=['HFIX '+str(code)+' '+a['label']]
    for a in sites:out.append([a['label'],str(a['sfac']),*[f'{x:.8f}' for x in a['xyz']],f"{a['sof']:.8f}",'.04'])
    out+=['HKLF 4','END']
    return logical_text(out),{'sites':[{k:v for k,v in a.items() if k!='H'} for a in sites],'mapping':mapping,'physical_occupancies_preserved':True,'original_unit_cell_composition':composition}

def mirror_proposals(base,limit=3):
    b,cell,ops,atoms,parsed=model(base);acc=audit(Path(base)/'case.res',gemmi);heavy={k:a for k,a in atoms.items() if a['element']!='H'};raw={a['label'].upper():a for a in acc['atoms']}
    def cart(x):p=cell.orthogonalize(gemmi.Fractional(*x));return np.array([p.x,p.y,p.z])
    proposals=[]
    for key,parent in heavy.items():
        if parent['element']!='C' or abs(parent['occupancy']-1)>1e-6:continue
        pxyz=gemmi.Fractional(*parent['xyz']);st=[o for o in ops if cell.find_nearest_pbc_image(pxyz,gemmi.Fractional(*o.apply_to_xyz(parent['xyz'])),0).dist()<.001]
        if len(st)!=2 or not any(o.det_rot()<0 for o in st):continue
        neighbors=[]
        for k,a in heavy.items():
            if a['element']!='C' or a.get('part',0):continue
            for op in ops:
                f=gemmi.Fractional(*op.apply_to_xyz(a['xyz']));im=cell.find_nearest_pbc_image(pxyz,f,0);xyz=[list(f)[i]+im.pbc_shift[i] for i in range(3)];p=cart(xyz)
                if 1.30<im.dist()<1.75 and all(np.linalg.norm(p-q['cart'])>.05 for q in neighbors):neighbors.append({'key':k,'xyz':xyz,'cart':p})
        if len(neighbors)!=4:continue
        # A tBu methyl has exactly one heavy neighbor, including symmetry images.
        methyl=[];anchors=[]
        for n in neighbors:
            bonded=[]
            for k,a in heavy.items():
                for op in ops:
                    f=gemmi.Fractional(*op.apply_to_xyz(a['xyz']));im=cell.find_nearest_pbc_image(gemmi.Fractional(*n['xyz']),f,0)
                    if .7<im.dist()<gemmi.Element(a['element']).covalent_r+.76+.22:
                        p=cart([list(f)[i]+im.pbc_shift[i] for i in range(3)])
                        if all(np.linalg.norm(p-q)>.05 for q in bonded):bonded.append(p)
            (methyl if len(bonded)==1 else anchors).append(n)
        if len(methyl)!=3 or len(anchors)!=1:continue
        labels=sorted({n['key'] for n in methyl});hs=children(parsed)
        if any(len(hs[k]) not in {2,3} or hs[k][0]['afix'] not in {3,33,137} for k in labels):continue
        # Distinct general sites, each half-occupied, must conserve methyl content.
        before=sum(raw[k]['unit_cell_contribution'] for k in labels)
        if abs(before-3*len(ops)/2)>.01:continue
        centre=cart(parent['xyz']);axis=centre-anchors[0]['cart'];axis/=np.linalg.norm(axis);u=methyl[0]['cart']-centre;u-=np.dot(u,axis)*axis;u/=np.linalg.norm(u);v=np.cross(axis,u)
        angles=[];peaks=[]
        for q in parsed['peaks']:
            if q['height']<.35:continue
            for op in ops:
                f=gemmi.Fractional(*op.apply_to_xyz(q['xyz']));im=cell.find_nearest_pbc_image(pxyz,f,0)
                if not .9<im.dist()<2.0:continue
                qp=cart([list(f)[i]+im.pbc_shift[i] for i in range(3)]);w=qp-centre;theta=math.atan2(float(np.dot(w,v)),float(np.dot(w,u)));angles.append(theta);peaks.append((qp,q['height']))
        ranked=[]
        for angle in angles:
            points=[centre+1.52*(axis/3+math.sqrt(8/9)*(math.cos(angle+j*2*math.pi/3)*u+math.sin(angle+j*2*math.pi/3)*v)) for j in range(3)]
            matches=[max((h for q,h in peaks if np.linalg.norm(q-p)<.5),default=0) for p in points]
            if sum(x>0 for x in matches)<2:continue
            if any(all(min(np.linalg.norm(p-q) for q in old['cart'])<.18 for p in points) for old in ranked):continue
            frac=[list(cell.fractionalize(gemmi.Position(*p))) for p in points]
            # Exclude positions on the mirror or coincident between methyl orbits.
            images=[];valid=True
            for xyz in frac:
                if sum(cell.find_nearest_pbc_image(gemmi.Fractional(*xyz),gemmi.Fractional(*o.apply_to_xyz(xyz)),0).dist()<.03 for o in ops)!=1:valid=False
                for op in ops:
                    z=gemmi.Fractional(*op.apply_to_xyz(xyz))
                    if any(cell.find_nearest_pbc_image(z,x,0).dist()<.12 for x in images):valid=False
                    images.append(z)
            if valid:ranked.append({'parent':key,'removed':labels,'cart':points,'positions':frac,'score':sum(matches),'physical_occupancy':.5,'sof':10.5,'stabilizer':[o.triplet() for o in st],'density_support':matches})
        proposals.extend({k:v for k,v in x.items() if k!='cart'} for x in sorted(ranked,key=lambda x:-x['score'])[:limit])
        if proposals:break
    return proposals

def mirror_text(base,proposal):
    from disorder_native import children
    b,c,ops,atoms,p=model(base);hs=children(p);removed=set(proposal['removed']);drop=removed|{h['label'].upper() for k in removed for h in hs[k]};labels=set(atoms);names=[]
    for i in range(1,100):
        name='C'+str(i)+'A'
        if name not in labels:names.append(name)
        if len(names)==3:break
    rows=[];skip=False;parent=proposal['parent']
    for row in p['rows']:
        key=row[0].upper()
        if key in atoms and atoms[key]['element']!='H':skip=key in removed
        if key in drop or key=='AFIX' and skip:continue
        if key=='HKLF':
            rows+=['AFIX 0','PART -1']
            rows += [[name,str(p['sfac'].index('C')+1),*[str(v) for v in xyz],'10.5','.05'] for name,xyz in zip(names,proposal['positions'])]
            rows+=['PART 0']
        if key=='FVAR':
            rows+=['HFIX 33 '+name for name in names]
            rows+=['DFIX 1.52 .02 '+' '.join(parent+' '+name for name in names),'DANG 2.48 .04 '+' '.join(names[i]+' '+names[j] for i in range(3) for j in range(i+1,3)),'SIMU .04 .08 1.7 '+parent+' '+' '.join(names)]
        rows.append(row)
    return logical_text(rows)

def run(base,out,software,check_supergroup=True):
    out=Path(out);out.mkdir(exist_ok=False);trials=[];current=Path(base);evidence=samecell_candidates(base) if check_supergroup else [];write_json(out/'symmetry_evidence.json',evidence)
    for i,ev in enumerate(evidence):
        try:
            text,change=project(base,ev);write_json(out/('projection_'+str(i)+'.json'),change);r=run_native(base,out/('supergroup_'+str(i)),text,software,defer_hfix=True)
            r['hypothesis']=ev;trials.append(r)
        except ValueError as exc:trials.append({'status':'failed','error':str(exc),'hypothesis':ev})
    viable=[r for r in trials if viable_candidate(base,r)]
    if viable:current=Path(min(viable,key=lambda r:r['metrics']['R1_observed'])['paired'])
    proposals=mirror_proposals(current);write_json(out/'mirror_proposals.json',proposals);mirrors=[]
    for i,p in enumerate(proposals):
        try:
            r=run_native(current,out/('mirror_'+str(i)),mirror_text(current,p),software);r['proposal']=p;mirrors.append(r)
        except ValueError as exc:mirrors.append({'status':'failed','error':str(exc),'proposal':p})
    viable_m=[r for r in mirrors if viable_candidate(current,r)]
    best=min(viable_m,key=lambda r:r['metrics']['R1_observed']) if viable_m else (min(viable,key=lambda r:r['metrics']['R1_observed']) if viable else None)
    result={'status':'candidate_comparison_ready' if best else 'no_supported_symmetry_or_mirror_candidate','supergroup_trials':trials,'mirror_trials':mirrors,'working_candidate':best['paired'] if best else None,'model_adopted':False,'scientific_acceptance':'not_established; host/guest identity, physical configuration and remaining alerts require review','basis':'Same-cell subgroup test, orbit accounting, whole-configuration mirror populations and current residual peaks; never read a reference model.'}
    write_json(out/'result.json',result);return result

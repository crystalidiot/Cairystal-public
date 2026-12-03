"""Place a supplied rigid heavy-atom fragment against current anchors and Q peaks.

Local candidate generation, not global molecular replacement or chemical acceptance.
Templates have independent Cartesian geometry; only mapped anchors use model sites.
Each optional SHELXL trial starts afresh with unchanged HKL, weights and symmetry.
"""
from pathlib import Path
import argparse
import json
import math
import re
import shutil
import time

import gemmi
import numpy as np

from audit_occupancy import audit, CARDS
from crystal_runtime import canonical, compare_cell, run_command, records, read_hkl
from crystal_session import logical_text
from density_disorder import rigid_fit, peak_images, match_score, fitted_angle
from refinement_gate import assess
from structure_diagnostics import structure, digest, number


def save(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)+'\n', 'utf-8')


def cart(cell, xyz):
    p=cell.orthogonalize(gemmi.Fractional(*xyz))
    return np.array([p.x,p.y,p.z])


def frac(cell, xyz):
    p=cell.fractionalize(gemmi.Position(*xyz))
    return np.array([p.x,p.y,p.z])


def rotation(axis, angle):
    """Proper row-vector rotation."""
    axis=np.asarray(axis,float);axis=axis/np.linalg.norm(axis)
    x,y,z=axis;k=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
    a=math.radians(angle)
    return (np.eye(3)+math.sin(a)*k+(1-math.cos(a))*(k@k)).T


def align_pair(source,target):
    a=np.asarray(source,float);b=np.asarray(target,float)
    u=a[1]-a[0];v=b[1]-b[0]
    if min(np.linalg.norm(u),np.linalg.norm(v))<.4:raise ValueError('Anchor pair too short')
    u/=np.linalg.norm(u);v/=np.linalg.norm(v)
    axis=np.cross(u,v);dot=float(np.clip(u@v,-1,1))
    if np.linalg.norm(axis)<1e-8:
        if dot>0:r=np.eye(3)
        else:
            basis=np.eye(3)[np.argmin(np.abs(u))];r=rotation(np.cross(u,basis),180)
    else:r=rotation(axis,math.degrees(math.acos(dot)))
    shift=b.mean(0)-a.mean(0)@r
    return r,shift


def validate_template(spec, existing, sfac):
    if spec.get('schema')!=1 or not str(spec.get('provenance','')).strip():
        raise ValueError('schema=1 and independent template provenance required')
    atoms=spec.get('atoms',[]);anchors=spec.get('anchors',[])
    if not 3<=len(atoms)<=48 or not 2<=len(anchors)<=8:raise ValueError('Need 3..48 template sites and 2..8 anchors')
    ids=[a['id'] for a in atoms]
    if len(set(ids))!=len(ids) or not all(isinstance(v,str) and v for v in ids):raise ValueError('Unique template IDs required')
    points=np.array([a['cart_A'] for a in atoms],float)
    if points.shape!=(len(atoms),3) or not np.isfinite(points).all():raise ValueError('Finite Cartesian template coordinates required')
    if max(np.linalg.norm(points-points.mean(0),axis=1))>20:raise ValueError('Fragment exceeds local search size')
    for a in atoms:
        if a['element'].upper() not in [s.upper() for s in sfac] or a['element'].upper() in {'H','D','Q'}:raise ValueError('Template heavy element absent from SFAC: '+a['element'])
    aid=[a['id'] for a in anchors];labels=[a['model'].upper() for a in anchors]
    if len(set(aid))!=len(aid) or len(set(labels))!=len(labels) or not set(aid)<=set(ids):raise ValueError('Duplicate/unknown anchor')
    if not set(labels)<=set(existing):raise ValueError('Anchor not in current model')
    byid=dict(zip(ids,atoms));indices={v:i for i,v in enumerate(ids)}
    for a in anchors:
        old=existing[a['model'].upper()]
        if byid[a['id']]['element'].upper()!=old['element'].upper():raise ValueError('Anchor element mismatch')
        if old['part']!=0 or old['residue']!='0' or old['afix']!=0 or abs(old['encoded_sof']-11)>1e-6:
            raise ValueError('This local route requires general, full-occupancy PART 0 anchors outside AFIX/RESI')
    new=[a for a in atoms if a['id'] not in aid]
    if not new:raise ValueError('No missing sites to place')
    names=[a.get('label','').upper() for a in new]
    if len(set(names))!=len(names) or any(not re.fullmatch(r'[A-Z][A-Z0-9]{0,3}',n) or n in CARDS or re.fullmatch(r'Q\d+',n) for n in names) or set(names)&set(existing):
        raise ValueError('New SHELX labels must be unique, 1..4 characters and absent from model')
    edges=set();graph={v:set() for v in ids}
    for edge in spec.get('bonds',[]):
        if len(edge)!=2 or edge[0] not in indices or edge[1] not in indices or edge[0]==edge[1]:raise ValueError('Invalid template bond')
        pair=frozenset(edge)
        if pair in edges:raise ValueError('Duplicate template bond')
        edges.add(pair);i,j=map(indices.get,edge)
        d=np.linalg.norm(points[i]-points[j])
        if not .7<d<3.2:raise ValueError('Template bond length outside supported range')
        graph[edge[0]].add(edge[1]);graph[edge[1]].add(edge[0])
    seen={ids[0]};todo=[ids[0]]
    while todo:
        for n in graph[todo.pop()]-seen:seen.add(n);todo.append(n)
    if seen!=set(ids):raise ValueError('Template must be one connected fragment with explicit bonds')
    for i in range(len(ids)):
        for j in range(i):
            if np.linalg.norm(points[i]-points[j])<.7:raise ValueError('Overlapping template sites')
    return points,indices,new,edges


def anchor_positions(cell,ops,spec,existing,points,indices):
    result=[];records=[];allowed={op.triplet() for op in ops}
    for anchor in spec['anchors']:
        a=existing[anchor['model'].upper()];op=gemmi.Op(anchor.get('symmetry','x,y,z'));op.wrap()
        if op.triplet() not in allowed:raise ValueError('Anchor symmetry is not in current space group')
        f=np.array(op.apply_to_xyz(a['xyz']))
        if 'shift' in anchor:
            shift=anchor['shift']
            if len(shift)!=3 or any(type(v)!=int or abs(v)>20 for v in shift):raise ValueError('Invalid anchor lattice shift')
        elif result:
            image=cell.find_nearest_pbc_image(gemmi.Fractional(*frac(cell,result[0])),gemmi.Fractional(*f),0)
            shift=list(image.pbc_shift)
        else:shift=[0,0,0]
        result.append(cart(cell,f+shift));records.append({'id':anchor['id'],'model':a['label'],'symmetry':op.triplet(),'shift':shift})
    source=np.array([points[indices[a['id']]] for a in spec['anchors']]);target=np.array(result)
    for i in range(len(source)):
        for j in range(i):
            if abs(np.linalg.norm(source[i]-source[j])-np.linalg.norm(target[i]-target[j]))>.25:
                raise ValueError('Anchor distances incompatible with template; review correspondence or explicit lattice images')
    return source,target,records


def collision_checks(cell,ops,existing,new,placed):
    """Check symmetry and periodic collisions, including fragment self-images."""
    bad=[];special=[]
    newrows=[{'label':a['label'],'element':a['element'],'xyz':frac(cell,p).tolist()} for a,p in zip(new,placed)]
    for i,a in enumerate(newrows):
        fa=gemmi.Fractional(*a['xyz'])
        for b in [*existing.values(),*newrows]:
            for op in ops:
                if a['label'].upper()==b['label'].upper() and op.triplet()=='x,y,z':continue
                distance=cell.find_nearest_pbc_image(fa,gemmi.Fractional(*op.apply_to_xyz(b['xyz'])),0).dist()
                if a['label'].upper()==b['label'].upper() and distance<.08:
                    special.append({'atom':a['label'],'symmetry':op.triplet(),'distance_A':distance})
                cutoff=.65*(gemmi.Element(a['element']).covalent_r+gemmi.Element(b['element']).covalent_r)
                if distance<cutoff:
                    bad.append({'a':a['label'],'b':b['label'],'symmetry':op.triplet(),'distance_A':distance})
    return bad,special


def proposals(base,spec,step=15,max_candidates=4):
    base=Path(base)
    b,cell,ops,atoms,parsed=structure(base/'case.cif',base/'case.res')
    for op in ops:op.wrap()
    text=(base/'case.res').read_text('latin1');compare_cell(b,text)
    embedded=b.find_value('_shelx_res_file')
    if embedded and canonical(gemmi.cif.as_string(embedded))!=canonical(text):raise ValueError('Stale CIF/RES pair')
    embedded_hkl=b.find_value('_shelx_hkl_file')
    if embedded_hkl and read_hkl(gemmi.cif.as_string(embedded_hkl))!=read_hkl((base/'case.hkl').read_text('latin1')):
        raise ValueError('CIF/HKL mismatch')
    orbit_audit=audit(base/'case.res',gemmi)
    sg=gemmi.find_spacegroup_by_name(orbit_audit.get('space_group') or '')
    if not sg or sorted(op.triplet() for op in sg.operations())!=sorted(op.triplet() for op in ops):
        raise ValueError('CIF/RES symmetry mismatch or unsupported setting')
    if len(atoms)!=len(parsed['atoms']) or any(a['res_context_status']!='matched' for a in atoms):raise ValueError('Ambiguous CIF/RES pairing')
    existing={a['label'].upper():a for a in parsed['atoms']}
    if len(existing)!=len(parsed['atoms']):raise ValueError('Duplicate model labels require qualified mapping')
    points,indices,new,edges=validate_template(spec,existing,parsed['sfac'])
    source,target,anchor_records=anchor_positions(cell,ops,spec,existing,points,indices)
    anchor_cif={a['res_label'].upper():a for a in atoms}
    for a in spec['anchors']:
        if abs(anchor_cif[a['model'].upper()]['occupancy']-1)>.001:raise ValueError('Partial occupancy anchor')
        f=existing[a['model'].upper()]['xyz']
        for op in ops:
            if op.triplet()!='x,y,z' and cell.find_nearest_pbc_image(gemmi.Fractional(*f),gemmi.Fractional(*op.apply_to_xyz(f)),0).dist()<.08:
                raise ValueError('Special-position anchor needs orbit-aware placement')
    if len(source)==2:r,t=align_pair(source,target);rms=float(np.sqrt(np.mean(np.sum((source@r+t-target)**2,axis=1))))
    else:r,t,rms=rigid_fit(source,target)
    if rms>.20:raise ValueError('Anchor fit exceeds 0.20 A')
    seed=points@r+t;centre=target.mean(0)
    radius=max(np.linalg.norm(seed-centre,axis=1))+1.0
    peaks=peak_images(cell,ops,parsed['peaks'],centre,float(radius),.20,120)
    newidx=[indices[a['id']] for a in new];angles=[0.]
    if len(source)==2:
        axis=target[1]-target[0];angles=list(np.arange(0,360,step,dtype=float))
        # Q-directed orientations supplement the coarse angular grid.
        for i in newidx:
            for peak in peaks:
                unit=axis/np.linalg.norm(axis);a=seed[i]-centre;b=np.array(peak['xyz'])-centre
                if abs(a@unit-b@unit)>.5 or abs(np.linalg.norm(a-(a@unit)*unit)-np.linalg.norm(b-(b@unit)*unit))>.5:continue
                angle=fitted_angle(seed[i]-centre,np.array(peak['xyz'])-centre,axis)
                if angle is not None:angles.append(angle)
        angles=sorted(set(round(a%360,3) for a in angles))
        if len(angles)>512:angles=[angles[i] for i in np.linspace(0,len(angles)-1,512,dtype=int)]
    poses=[];rejected=[];need=max(1,math.ceil(.6*len(new)))
    for angle in angles:
        placed=(seed-centre)@rotation(target[1]-target[0],angle)+centre if len(source)==2 else seed.copy()
        added=placed[newidx]
        score,matches,_=match_score(added,[a['element'] for a in new],[],[],peaks,.5)
        bad,special=collision_checks(cell,ops,existing,new,added) if len(matches)>=need else ([],[])
        info={'angle_deg':float(angle),'anchor_rms_A':rms,'density_score':score,'matched_sites':len(matches),
              'required_matches':need,'matches':matches,'clashes':bad[:12],'special_position_hits':special,
              'atoms':[dict(label=a['label'],element=a['element'],cart_A=p.tolist(),frac=frac(cell,p).tolist()) for a,p in zip(new,added)]}
        if bad or special or len(matches)<need:rejected.append(info);continue
        poses.append(info)
    poses.sort(key=lambda p:(-p['matched_sites'],-p['density_score'],p['angle_deg']))
    kept=[]
    for pose in poses:
        xyz=np.array([a['cart_A'] for a in pose['atoms']])
        # Label-preserving deduplication retains alternative element/attachment correspondence.
        if any(np.sqrt(np.mean(np.sum((xyz-np.array([a['cart_A'] for a in old['atoms']]))**2,axis=1)))<.15 for old in kept):continue
        kept.append(pose)
        if len(kept)>=max_candidates:break
    anchor_names={a['id']:a['model'] for a in spec['anchors']}
    names={a['id']:anchor_names.get(a['id'],a.get('label')) for a in spec['atoms']}
    for i,p in enumerate(kept,1):
        p['id']=f'pose_{i:02d}'
        p['template_bonds']=[{'a':names[a],'b':names[b],'target_A':float(np.linalg.norm(points[indices[a]]-points[indices[b]]))} for a,b in spec['bonds']]
    return {'schema':1,'status':'candidates_ready' if kept else 'no_supported_pose','template_provenance':spec['provenance'],
            'anchors':anchor_records,'density_source':'current native FMAP 2 Q peaks; truncated, phase-biased, not a continuous signed map',
            'scientific_status':'not_accepted','automatic_adoption':False,'full_cell_search':False,
            'raw_poses':len(angles),'supported_poses_before_dedup':len(poses),'local_peaks':peaks,
            'candidates':kept,'rejected':rejected,'scope':'Rigid, full-occupancy local heavy-atom completion; no torsion/disorder/special-position construction'}


def candidate_ins(base,pose,workspace,cycles=12):
    """Insert only proposed missing sites, preserve existing sites and data controls."""
    _,cell,ops,atoms,parsed=structure(Path(base)/'case.cif',Path(base)/'case.res')
    if any(r[0].startswith('+') for r in parsed['rows']):raise ValueError('Resolve includes before this route')
    if any(r[0].upper() in {'ABIN','TWIN','BASF','BLOC','XNPD'} for r in parsed['rows']):raise ValueError('Coupled mask/twin/block model needs dedicated native continuation')
    hkl=[r for r in parsed['rows'] if r[0].upper()=='HKLF']
    if len(hkl)!=1 or hkl[0][1:]!=['4']:raise ValueError('This native screen requires HKLF 4')
    added=pose.get('atoms',[]) if pose else []
    known={a['label'].upper() for a in parsed['atoms']};labels=[a['label'].upper() for a in added]
    if len(set(labels))!=len(labels) or set(labels)&known:raise ValueError('Candidate atom label collision')
    for a in added:
        if a['element'].upper() not in [s.upper() for s in parsed['sfac']] or not re.fullmatch(r'[A-Za-z][A-Za-z0-9]{0,3}',a['label']) or a['label'].upper() in CARDS:raise ValueError('Invalid candidate atom')
    rows=[]
    # Native RES may contain indented multi-line TITL continuations before CELL.
    for row in records((Path(base)/'case.res').read_text('latin1')):
        key=row[0].upper()
        if key in {'L.S.','CGLS','ACTA','LIST','FMAP','PLAN','ANIS'}:continue
        if key=='HKLF':
            rows+=['AFIX 0','PART 0','RESI 0']
            rows += [f"{a['label']} {[s.upper() for s in parsed['sfac']].index(a['element'].upper())+1} "+' '.join(f'{v%1:.9f}' for v in a['frac'])+' 11.0 0.04' for a in added]
            rows += [f'L.S. {cycles}','LIST 4','ACTA','FMAP 2','PLAN 100']
        rows.append(row)
    text='TITL Cairystal local rigid fragment trial\n'+logical_text(rows)+'END\n'
    tmp=Path(workspace)/'unit_input.res';tmp.write_text(text,'ascii')
    composition=audit(tmp,gemmi)['modeled_unit_cell_composition']
    text=re.sub(r'^UNIT\s+[^\r\n]+','UNIT '+' '.join(f'{composition.get(s,0):.6g}' for s in parsed['sfac']),text,flags=re.M)
    return text


def trial(base,output,pose,shelxl,cycles=12,timeout=180):
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    started=time.perf_counter();result={'status':'running','AB':None,'official_validation':False,'scientific_status':'not_accepted'}
    try:
        text=candidate_ins(base,pose,out,cycles)
        (out/'case.ins').write_text(text,'ascii');shutil.copy2(Path(base)/'case.hkl',out/'case.hkl')
        process=run_command([str(shelxl),'case'],out,out/'process.log',timeout=timeout)
        result['process']=process
        if process['returncode']!=0 or process['process_state']!='finished':raise RuntimeError('SHELXL failure/timeout; see process.log')
        gate=assess(out,'case');result.update(gate=gate,metrics=gate.get('metrics',{}))
        if not gate['execution_complete']:raise RuntimeError('Incomplete SHELXL output; see gate and process.log')
        b,cell,ops,atoms,parsed=structure(out/'case.cif',out/'case.res')
        lookup={a['label'].upper():a for a in atoms};added=[]
        for a in (pose or {}).get('atoms',[]):
            x=lookup[a['label'].upper()];d=cell.find_nearest_pbc_image(gemmi.Fractional(*x['xyz']),gemmi.Fractional(*a['frac']),0).dist()
            added.append({'label':a['label'],'movement_A':d,'Ueq':x['Ueq'],'non_positive_definite':x['non_positive_definite']})
        bonds=[]
        for edge in (pose or {}).get('template_bonds',[]):
            a=lookup[edge['a'].upper()];bb=lookup[edge['b'].upper()]
            distance=min(cell.find_nearest_pbc_image(gemmi.Fractional(*a['xyz']),gemmi.Fractional(*op.apply_to_xyz(bb['xyz'])),0).dist() for op in ops)
            bonds.append(dict(edge,refined_A=distance,deviation_A=distance-edge['target_A']))
        result.update(status='screen_complete',new_atoms=added,template_bonds=bonds,
                      template_geometry_retained=all(abs(e['deviation_A'])<.25 for e in bonds),
                      residual_density={'max':number(b.find_value('_refine_diff_density_max')),'min':number(b.find_value('_refine_diff_density_min'))},
                      raw_hkl_unchanged=digest(out/'case.hkl')==digest(Path(base)/'case.hkl'))
    except Exception as error:result.update(status='failed',error=type(error).__name__+': '+str(error))
    result['seconds']=time.perf_counter()-started;save(out/'trial.json',result)
    return result


def run(base,fragment,output,shelxl=None,step=15,max_candidates=4,cycles=12,timeout=180):
    if not 3<=step<=90 or not 1<=max_candidates<=8 or not 1<=cycles<=100 or not 1<=timeout<=3600:raise ValueError('Invalid search/refinement budget')
    base=Path(base).resolve();fragment=Path(fragment).resolve();out=Path(output).resolve()
    if out==base or out.is_relative_to(base) or base.is_relative_to(out):raise ValueError('Use a separate, non-nested candidate directory')
    if out.exists():raise FileExistsError(out)
    inputs=[base/'case.res',base/'case.cif',base/'case.hkl',fragment]
    before={str(p):digest(p) for p in inputs}
    out.mkdir(parents=True);started=time.perf_counter()
    report={'schema':1,'status':'running','inputs':before,'output':str(out),'trials':{},'automatic_adoption':False}
    save(out/'result.json',report)
    try:
        spec=json.loads(fragment.read_text('utf-8-sig'));save(out/'fragment_used.json',spec)
        proposal=proposals(base,spec,step,max_candidates);save(out/'proposals.json',proposal)
        report.update(status=proposal['status'],candidate_count=len(proposal['candidates']))
        for pose in proposal['candidates']:
            target=out/pose['id'];target.mkdir()
            (target/'case.ins').write_text(candidate_ins(base,pose,target,cycles),'ascii')
        if shelxl:
            report['software']={'shelxl':str(Path(shelxl).resolve()),'sha256':digest(shelxl)}
            for name,pose in [('baseline',None)]+[(p['id'],p) for p in proposal['candidates']]:
                report['trials'][name]=trial(base,out/'trials'/name,pose,shelxl,cycles,timeout)
                save(out/'result.json',report)
            successful=[(name,r) for name,r in report['trials'].items() if name!='baseline' and r['status']=='screen_complete']
            if successful:
                best=min(successful,key=lambda item:item[1]['metrics'].get('R1_observed',float('inf')))
                report['lowest_R_trial']=best[0]
                report['status']='screened_candidates_require_chemical_review'
            elif proposal['candidates']:report['status']='native_screen_failed'
        report['next_step']='Review connectivity, geometry, charge, residual density and ADPs; continue chosen model through full refinement, AB, official checkCIF and bilingual delivery. R alone is not acceptance.'
    except Exception as error:
        report.update(status='needs_review',error=type(error).__name__+': '+str(error))
    finally:
        report['inputs_unchanged']=all(p.exists() and digest(p)==before[str(p)] for p in inputs)
        if not report['inputs_unchanged']:report['status']='input_changed_during_run'
        report['seconds']=time.perf_counter()-started;save(out/'result.json',report)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',required=True,help='Current paired case.res/cif/hkl directory')
    p.add_argument('--fragment',required=True,help='Independent Cartesian fragment JSON + explicit anchor mapping')
    p.add_argument('--output',required=True,help='New directory outside the input directory')
    p.add_argument('--shelxl',help='Optional native screening executable; no upload')
    p.add_argument('--rotation-step',type=float,default=15)
    p.add_argument('--max-candidates',type=int,default=4)
    p.add_argument('--cycles',type=int,default=12)
    p.add_argument('--timeout',type=int,default=180)
    a=p.parse_args();r=run(a.base,a.fragment,a.output,a.shelxl,a.rotation_step,a.max_candidates,a.cycles,a.timeout)
    print(json.dumps({k:v for k,v in r.items() if k not in {'inputs','trials'}},ensure_ascii=False,indent=2))
    return 0 if r['status'] in {'candidates_ready','screened_candidates_require_chemical_review','no_supported_pose'} else 2


if __name__=='__main__':raise SystemExit(main())

"""Locate residual peaks relative to symmetry images and route preserved model comparisons."""
import hashlib
import json
import re
import shutil
from pathlib import Path

import gemmi


def read_host_review(path):
    if path is None:
        return {},None
    path=Path(path)
    raw=path.read_bytes()
    return json.loads(raw.decode('utf-8-sig')),{'path':str(path.resolve()),'sha256':hashlib.sha256(raw).hexdigest()}


def guest_peak_pairs(cell, ops, peaks, remote_labels):
    """Short Q-Q contacts around remote maxima for subsequent signed-map inspection."""
    if not remote_labels:
        return []
    ranked=sorted((p for p in peaks if p['height']>0),key=lambda p:(-p['height'],p['label']))
    anchors=[p for p in ranked if p['label'] in remote_labels][:8]
    partners=ranked[:32]
    images={p['label']:[(op.triplet(),gemmi.Fractional(*op.apply_to_xyz(p['xyz']))) for op in ops] for p in partners}
    seen=set()
    pairs=[]
    for anchor in anchors:
        origin=gemmi.Fractional(*anchor['xyz'])
        for partner in partners:
            labels=(anchor['label'],partner['label'])
            key=frozenset(labels)
            if len(key)!=2 or key in seen:
                continue
            seen.add(key)
            alternatives=[]
            for sym,pos in images[partner['label']]:
                img=cell.find_nearest_pbc_image(origin,pos,0)
                alternatives.append((img.dist(),sym,tuple(img.pbc_shift)))
            distance,sym,shift=min(alternatives)
            if 1.10<=distance<=1.80:
                pairs.append({'peaks':list(labels),'heights':[anchor['height'],partner['height']],
                              'distance_A':round(distance,3),'partner_symmetry':sym,'translation':list(shift)})
    pairs.sort(key=lambda p:(-min(p['heights']),-max(p['heights']),p['peaks']))
    return pairs[:6]


def screen(cell, ops, atoms, peaks, alerts, *, chk_status='unspecified'):
    heavy=[a for a in atoms if a['element'] not in ('H','D')]
    images=[(a,gemmi.Fractional(*op.apply_to_xyz(a['xyz']))) for a in heavy for op in ops]
    buckets={'local':[], 'remote':[], 'heavy_atom':[]}
    for q in peaks:
        if q['height']<=0 or not images:
            continue
        pos=gemmi.Fractional(*q['xyz'])
        distance,atom=min(((cell.find_nearest_pbc_image(pos,image,0).dist(),atom) for atom,image in images),key=lambda x:x[0])
        element=gemmi.Element(atom['element'])
        if distance<1.25 and (element.is_metal or element.atomic_number>=35):
            region='heavy_atom'
        elif distance>=2.8:
            region='remote'
        elif .45<=distance<=1.65 and (atom['non_positive_definite'] or (atom['principal_rms_axis_ratio'] or 0)>=2 or
                                       (atom['Ueq'] or 0)>=.12 or (atom['occupancy'] is not None and atom['occupancy']<.98)):
            region='local'
        else:
            continue
        buckets[region].append({'peak':q['label'],'height':q['height'],'nearest':atom['label'],'distance_A':round(distance,3)})
    void_codes=set()
    for alert in alerts:
        match=re.fullmatch(r'(?:PLAT)?(601|602)(?:_ALERT_\d_[A-Z])?',str(alert.get('code','')),re.I)
        if match:void_codes.add(match[1])
    pairs=guest_peak_pairs(cell,ops,peaks,{q['peak'] for q in buckets['remote']})
    return {'regions':buckets,'void_alert':bool(void_codes),'void_codes':sorted(void_codes),
            'local_check_status':chk_status,'remote_Q_pairs':pairs,'observed_peak_count':len(peaks),
            'scope':'Distances use all non-H sites and periodic symmetry. Positive Q peaks are a truncated list, not an integrated map.'}


def decide(screen,review):
    groups=screen['regions']
    host=review.get('host_supported') is True and bool(str(review.get('basis') or '').strip())
    local=bool(groups['local'])
    diffuse=review.get('separate_diffuse_solvent_region') is True
    solvent=(screen['void_alert'] or len(groups['remote'])>=2) and diffuse
    if not host:route='review_host'
    elif local and review.get('host_disorder_resolved') is not True:route='local_disorder'
    elif solvent and review.get('explicit_solvent_supported') is not True:route='squeeze_comparison'
    elif groups['remote'] or screen['void_alert']:route='inspect_guest_density'
    elif groups['heavy_atom']:route='review_heavy_residual'
    elif local and review.get('explicit_solvent_supported') is True:route='inspect_guest_density'
    elif local:route='review_local_density'
    else:route='retain_control'
    observations={kind:{'count':len(rows),'strongest':max(rows,key=lambda q:q['height']) if rows else None}
                  for kind,rows in groups.items()}
    return {'route':route,'screen':screen,'host_supported':bool(host),'secondary_pore_signal':bool(solvent),
            'observations':observations,
            'next':{'review_host':'Check connectivity, element types and occupancies, then re-run with a current model review.',
                    'local_disorder':'Test local alternate positions against an unsplit control; recheck the pore independently.',
                    'squeeze_comparison':'Compare the unsqueezed host and FAB/ABIN refinement on identical measured reflections.',
                    'inspect_guest_density':'Check guest-site evidence against the signed map and the current explicit guest, if present. Compare an alternative only for unexplained density.',
                    'review_local_density':'The current host disorder was reviewed. Locate the remaining local peaks before testing any further split.',
                    'review_heavy_residual':'Inspect metal-site residuals, absorption and data quality before proposing additional atoms.',
                    'retain_control':'No supported branch from this screen. Retain the current model or inspect a signed map.'}[route]}


def compare(directory,stem,decision,review,review_file,profile,out):
    from crystal_runtime import paired_bundle,sha,write_json,new_directory
    from pipeline_intake import verify_profile
    base=Path(directory).resolve()
    if review.get('res_sha256')!=sha(base/(stem+'.res')):
        raise ValueError('Host review must contain the SHA256 of this RES')
    route=decision['route']
    if route=='review_repeated_host':
        return dict(status='review_before_guest',reason=decision['next'],repeated_host=decision['repeated_host'])
    if route not in ('local_disorder','squeeze_comparison'):
        return {'status':'no_native_comparison','reason':decision['next']}
    if route=='squeeze_comparison':
        from repeated_host import host_first
        host=host_first(base,stem,review)
        if host and host['status']=='review_before_guest':
            return dict(status='review_before_guest',reason=host['action'],repeated_host=host)
    out=new_directory(out)
    if route=='local_disorder':
        from density_disorder import prepare,run
        pair=paired_bundle(base,stem)
        control=out/'control';control.mkdir()
        for ext,p in pair['files'].items():shutil.copy2(p,control/('case.'+ext))
        tools=verify_profile(json.loads(Path(profile).read_text('utf-8-sig')))
        plan=prepare(control,out/'local',{k:tools[k] for k in ('shelxl','platon')},possible_solvents=review.get('possible_solvents',[]))
        if plan['proposals']:
            result=run(out/'local/plan.json')
            return {'status':result['status'],'record':str(out/'local/comparison.json')}
        return {'status':'local_geometry_needs_native_review','record':str(out/'local/plan.json')}
    if route=='squeeze_comparison':
        from squeeze_request import prepare,respond,execute
        from squeeze_workflow import REVIEW_FIELDS
        plan={'source':str(base),'stem':stem,'review':{k:review.get(k) for k in [*REVIEW_FIELDS,'basis']},
              'host_summary':review['basis'],'solvent_challenge':review.get('solvent_challenge'),
              'evidence':[{'path':str(Path(review_file).resolve()),'sha256':sha(review_file)},
                          {'path':str(base/(stem+'.res')),'sha256':sha(base/(stem+'.res'))}]}
        write_json(out/'plan.json',plan)
        state,request=prepare(out/'plan.json',out/'request',review.get('intake_state'))
        if state['status']=='needs_customer_choice' and review.get('squeeze_authorization_basis'):
            state=respond(request,decision='allow',basis=review['squeeze_authorization_basis'])
        if state['status']=='ready_for_squeeze_trial':state=execute(request,profile,out/'comparison')
        return state


def brief_decision(decision):
    """A bounded view of the same decision and files, including concurrent signals."""
    screen=decision['screen']
    summary={'route':decision['route'],'next':decision['next'],'observations':decision['observations'],
             'void_codes':screen.get('void_codes',[]),'local_check_status':screen.get('local_check_status','unspecified'),
             'remote_Q_pairs':screen.get('remote_Q_pairs',[])[:2],'source_hashes':decision['source_hashes']}
    if decision.get('host_review_source'):
        summary['host_review_source']=decision['host_review_source']
    if summary['remote_Q_pairs']:
        summary['pair_scope']='Positive Q-list geometry only; species, charge and bonding remain unassigned.'
    if '602' in summary['void_codes']:
        summary['void_note']='Check symmetry and missing host content as well as the pore density.'
    if 'trial' in decision:
        trial=decision['trial']
        summary['trial']={k:trial[k] for k in ('status','record','reason') if k in trial}
    return summary

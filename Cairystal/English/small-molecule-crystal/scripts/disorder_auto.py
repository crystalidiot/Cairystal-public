"""A/B mainline bridge for reviewed-chain and symmetry/mirror comparisons."""
from pathlib import Path
import argparse,json,shutil,time
from crystal_runtime import paired_bundle,write_json,sha

TRIGGERS={'080','112','113','213','214','220','230','234','241','242','360'}

def resolve(base,output,software,alerts=(),context=None,execute=True):
    base=Path(base);out=Path(output);out.mkdir(exist_ok=False);t=time.perf_counter();audit=paired_bundle(base,'case');codes={str(a['code']) for a in alerts}
    result={'status':'not_applicable','AI_calls':0,'model_adopted':False,'official_upload':False,'working_candidate':None,'steps':[]}
    try:
        if context is not None:
            from chain_rebuild import verified_context
            verified_context(base,context);write_json(out/'chemical_context.json',context)
        if not execute:
            result.update(status='prepared_not_executed',routes=['symmetry-mirror']+(['chain-rebuild'] if context else []))
        elif not codes or codes&TRIGGERS:
            from symmetry_repair import run as symmetry
            sym=symmetry(base,out/'symmetry',software,check_supergroup=not codes or bool(codes&{'112','113'}));result['steps'].append({'tool':'symmetry-mirror','result':sym})
            current=Path(sym['working_candidate']) if sym.get('working_candidate') else base
            result['working_candidate']=sym.get('working_candidate')
            if context and current==base:
                from chain_rebuild import run as chain
                cr=chain(current,out/'chain',software,context);result['steps'].append({'tool':'chain-rebuild','result':cr})
                if cr.get('working_candidate'):
                    current=Path(cr['working_candidate']);result['working_candidate']=str(current)
                    # Corrected chain geometry can now enter the existing split tool.
                    from density_disorder import prepare,run
                    plan=prepare(current,out/'density',software,settings={'max_sites':2,'max_poses_per_site':2,'full_cycles':24})
                    dr=run(out/'density/plan.json');result['steps'].append({'tool':'density-disorder','status':dr['status'],'path':str(out/'density/comparison.json')})
            result['status']='candidate_comparison_ready' if result['working_candidate'] else 'no_supported_automatic_model_change'
    except Exception as exc:result.update(status='failed',error=str(exc))
    result.update(seconds=time.perf_counter()-t,source_unchanged=all(sha(p)==audit['source_sha256'][ext] for ext,p in audit['files'].items()),next='Use generated current-data candidate for chemical review and subsequent refinement/validation; unresolved chemistry remains explicit. No new upload or final-structure claim is authorized by this tool.')
    write_json(out/'result.json',result);return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ['baseline','output','profile']:p.add_argument('--'+x,required=True)
    p.add_argument('--chemistry-context');p.add_argument('--alerts');p.add_argument('--plan-only',action='store_true');a=p.parse_args()
    profile=json.loads(Path(a.profile).read_text('utf-8-sig'));software={k:profile['tools'][k]['path'] for k in ['shelxl','platon']}
    context=json.loads(Path(a.chemistry_context).read_text('utf-8-sig')) if a.chemistry_context else None
    alerts=json.loads(Path(a.alerts).read_text('utf-8-sig')) if a.alerts else []
    r=resolve(a.baseline,a.output,software,alerts,context,not a.plan_only);print(json.dumps(r,ensure_ascii=False));return int(r['status']=='failed')

def mainline_trial(root,state,source,out):
    receipts=[]
    result=_mainline_trial(root,state,source,out,receipts)
    if receipts:
        if result.get('status')=='not_applicable':
            return receipts[-1]
        result['guest_comparison']=receipts[-1]
    return result

def _mainline_trial(root,state,source,out,receipts):
    """One bounded attempt, followed by the unchanged scientific review, never a loop."""
    from disorder_native import model
    from crystal_pipeline import checked,read,identifier
    stage=Path(root)/'session/stages'/identifier(source);out=Path(out)
    review_file=stage/'host_review.json'
    if review_file.is_file():
        from structure_diagnostics import analyse
        from residual_route import decide,compare,brief_decision,read_host_review
        review,review_source=read_host_review(review_file)
        if review.get('res_sha256')!=sha(stage/'model.res'):
            return {'status':'needs_review','reason':'Host review belongs to a different model'}
        inspection=analyse(stage,'model')
        decision=decide(inspection['residual_density_screen'],review)
        decision['source_hashes']=inspection['source_hashes']
        decision['host_review_source']=review_source
        if decision['route']=='local_disorder':
            chain=chain_scope_trial(root,state,source,stage,out.with_name(out.name+'_local_chain'),receipts)
            if chain:return dict(chain,density_decision=decision)
        if decision['route'] in ('local_disorder','squeeze_comparison'):
            trial=compare(stage,'model',decision,review,review_file,Path(root)/'runtime_profile.json',out)
            return {'status':trial['status'],'source_stage':source,'density_decision':decision,'trial':trial,'model_adopted':False,
                    'residual_summary':brief_decision(dict(decision,trial=trial))}
        return {'status':'needs_review','source_stage':source,'density_decision':decision,'residual_summary':brief_decision(decision)}
    context=read(stage/'chemical_context.json') if (stage/'chemical_context.json').is_file() else None
    chain=chain_scope_trial(root,state,source,stage,out/'local_chain',receipts)
    if chain:return chain
    chain_ids=[]
    if not context:
        from audit_occupancy import audit
        import gemmi
        account=audit(stage/'model.res',gemmi)
        if not any(a['element']=='C' and a['geometric_site_multiplicity']<a['general_multiplicity'] for a in account['atoms']):
            from chain_ellipsoids import find_sites
            chain_ids=[s['id'] for s in find_sites(stage,'model')]
            if not chain_ids:
                return {'status':'not_applicable','reason':'No reviewed graph, special-position carbon or locally supported saturated chain'}
    tools=checked(root,state);out.mkdir(exist_ok=(out/'local_chain').is_dir());base=out/'baseline';base.mkdir()
    try:
        audit=paired_bundle(stage,'model')
        for ext,p in audit['files'].items():shutil.copy2(p,base/('case.'+ext))
        if chain_ids:
            from density_disorder import prepare,run
            output=out/'chain_density'
            prepare(base,output,{k:tools[k] for k in ('shelxl','platon')},site_ids=chain_ids,
                    settings={'max_sites':2,'max_poses_per_site':2})
            comparison=run(output/'plan.json')
            return {'status':comparison['status'],'source_stage':source,'path':str(output/'comparison.json'),
                    'promoted':comparison['promoted'],'model_adopted':False,'AI_calls':0}
        r=resolve(base,out/'comparison',{k:tools[k] for k in ['shelxl','platon']},context=context)
        if r.get('working_candidate'):
            name=identifier(source+'_disorder');target=Path(root)/'session/stages'/name;target.mkdir(exist_ok=False)
            for ext in ['res','ins','cif','hkl','lst','fcf']:shutil.copy2(Path(r['working_candidate'])/('case.'+ext),target/('model.'+ext))
            if context:
                from chain_rebuild import verified_context
                try:verified_context(r['working_candidate'],context);write_json(target/'chemical_context.json',context)
                except ValueError:pass
            r['stage']=name
        return r
    except (ValueError,OSError,KeyError) as exc:return {'status':'needs_review','error':str(exc)}

def chain_scope_trial(root,state,source,stage,out,receipts=None):
    from chain_scope import segment,run
    from crystal_pipeline import checked
    names=('res','cif','hkl','fcf','lst','ins')
    if not all((stage/('model.'+e)).is_file() for e in names):return None
    from guest_paths import mainline_guest
    guest=mainline_guest(root,state,source,stage,out.with_name(out.name+'_guest') if out.name!='local_chain' else out.parent.with_name(out.parent.name+'_guest'))
    if guest:
        if guest.get('working_candidates') or guest.get('conditional_models'):return guest
        if receipts is not None:receipts.append(guest)
    try:
        candidates=segment(stage,'model')
    except (ValueError,RuntimeError,KeyError):
        return None
    if not candidates:return None
    tools=checked(root,state);audit=paired_bundle(stage,'model')
    paired=out/'baseline';paired.mkdir(parents=True,exist_ok=False)
    for e,p in audit['files'].items():shutil.copy2(p,paired/('case.'+e))
    try:
        trial=run(paired,out/'comparison',{k:tools[k] for k in ('shelxl','platon')},candidates)
    except (ValueError,RuntimeError,KeyError,OSError) as exc:
        write_json(out/'error.json',dict(stage=source,error=str(exc),model_adopted=False))
        return None
    if any(t['status']=='completed' for t in trial['trials']):
        return dict(status=trial['status'],source_stage=source,path=str(out/'comparison/result.json'),model_adopted=False,AI_calls=0)
    return None

if __name__=='__main__':raise SystemExit(main())

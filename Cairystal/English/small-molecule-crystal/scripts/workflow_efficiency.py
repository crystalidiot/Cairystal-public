"""Small scheduling optimizations; never substitute for chemical/model review."""
import json,math
from pathlib import Path

def combined_hydrogen_plan(session,source,graph,mapping,base_plan,basis,preview):
    """Prepare renamed/type-corrected geometry without a label-only refinement."""
    from crystal_session import edit_candidate
    from hydrogen_plan import model_context,generate,hydrogen_scope,plan_from_decisions
    text,_=edit_candidate(session,source,base_plan)
    Path(preview).write_text(text,encoding='ascii')
    expected,_=hydrogen_scope(graph)
    atoms,near,evidence=model_context(preview,require_h=bool(expected))
    decision=generate(graph,mapping,atoms,near,basis)
    decision['H_distance_basis']=evidence.get('H_distance_basis')
    if decision['status']!='ready_for_refinement':
        raise ValueError('Combined preparation requires a complete supported H plan')
    plan=dict(base_plan)
    plan.update(plan_from_decisions(decision))
    plan['cycles']=max(base_plan.get('cycles',16),plan['cycles'])
    plan['reason']='Combined current graph element assignment, atom naming and H generation. '+base_plan['reason']
    return plan,decision

def stable_weight_model(active,suggested,previous,gate,stability):
    """Conservative scheduling stop, not a claim that WGHT recommendations coincide."""
    if not suggested or len(active)!=2 or len(suggested)!=2:return False
    if not all(type(x) in (float,int) and math.isfinite(x) and x>=0 for x in active+suggested):return False
    if not all(abs(a-b)<=max(f,.05*max(abs(a),abs(b))) for a,b,f in zip(active,suggested,[.00001,.0001])):return False
    if not gate.get('execution_complete') or gate.get('review_reasons'):return False
    m=gate.get('metrics',{})
    if m.get('NPD_atoms')!=0 or type(m.get('last_abs_max_shift_esd')) not in (int,float) or not 0<=m['last_abs_max_shift_esd']<=.01:return False
    if not previous.get('unique') or previous['unique']!=m.get('unique'):return False
    for key,limit in [('R1_observed',.0001),('wR2',.0005),('GooF',.01)]:
        a,b=previous.get(key),m.get(key)
        if type(a) not in (int,float) or type(b) not in (int,float) or not all(math.isfinite(x) for x in (a,b)) or abs(a-b)>limit:return False
    if stability.get('parameterization_unchanged') is not True:return False
    for key,limit in [('max_cartesian_shift_A',.002),('max_occupancy_change',.001),('max_adp_component_change_A2',.001)]:
        v=stability.get(key)
        if type(v) not in (int,float) or not math.isfinite(v) or not 0<=v<=limit:return False
    return True

def bounded_recipe_trials(recipe,trials,used,seen,per_recipe=2):
    """Retain deferred alternatives explicitly; do not silently certify a search."""
    selected=[];deferred=[]
    for trial in trials:
        key=json.dumps({k:v for k,v in trial.items() if k not in {'name','reason','evidence'}},sort_keys=True)
        if key in seen:
            deferred.append({'recipe':recipe,'trial':trial,'reason':'Identical prepared model operation already scheduled'})
        elif used.get(recipe,0)>=per_recipe:
            deferred.append({'recipe':recipe,'trial':trial,'reason':'First-pass per-recipe budget reached; available for explicit continuation'})
        else:
            selected.append(trial);seen.add(key);used[recipe]=used.get(recipe,0)+1
    return selected,deferred

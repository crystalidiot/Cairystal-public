"""Turn same-run disorder comparisons into an actionable chemistry review."""
from pathlib import Path
import json
import math
import numpy as np
from crystal_runtime import write_json
from guest_paths import WorkingModel


def absence_classes(hkl, spacegroup):
    """Intensity observations merged within each forbidden symmetry orbit, with Friedel bookkeeping."""
    sg=spacegroup.operations()
    unique={}
    with Path(hkl).open('r',encoding='latin1') as stream:
        for line in stream:
            if not line.strip():continue
            h=tuple(int(line[j:j+4]) for j in (0,4,8))
            if h==(0,0,0):break
            if not sg.is_systematically_absent(h):continue
            intensity,sigma=float(line[12:20]),float(line[20:28])
            if sigma<=0:continue
            key=min(tuple(op.apply_to_hkl(h)) for op in sg)
            pair=unique.setdefault(key,[0.,0.])
            w=1/(sigma*sigma);pair[0]+=w*intensity;pair[1]+=w
    levels=sorted(((s/math.sqrt(w),k) for k,(s,w) in unique.items()),reverse=True)
    return dict(measured_forbidden_orbits=len(levels),above3=sum(s>3 for s,_ in levels),
                above10=sum(s>10 for s,_ in levels),worst=levels[:5])


def advise(result,folder):
    import gemmi
    folder=Path(folder)
    review=result.get('review',{})
    guide=dict(source=result.get('source_stage'),steps=[],shared=[],scientific_acceptance=False)
    def step(code,action,evidence):guide['steps'].append(dict(code=code,action=action,evidence=evidence))
    sensitivity=review.get('sensitivity',[])
    valid={item['sadi_multiplier']:item for item in sensitivity if 'geometry' in item and
           item.get('metrics',{}).get('NPD_atoms')==0 and (item['metrics'].get('last_abs_max_shift_esd') is not None
           and item['metrics']['last_abs_max_shift_esd']<=.1)}
    if 2 in valid and None in valid:
        relaxed=valid[2]['geometry']['max_bond_difference_A'];free=valid[None]['geometry']['max_bond_difference_A']
        dependent=free>max(.12,2*relaxed)
        step('restraint_dependence' if dependent else 'inspect_released_geometry',
             '用放宽限制的模型复核两套键连；保留解除限制的对照，注明弱组分哪些键依赖限制。' if dependent else
             '比较解除限制后的局部键长、ADP 和占有率，再选最少的必要限制。',
             dict(relaxed_max_pair_difference_A=relaxed,free_max_pair_difference_A=free,relaxed_model=valid[2]['directory']))
    if review.get('shared_site_report'):
        path=Path(review['shared_site_report']);data=json.loads(path.read_text('utf-8-sig'))
        for item in data['trials']:
            if 'metrics' not in item or not item.get('cif') or len(item['subset'])!=1:continue
            a,b,dist=item['subset'][0];m=WorkingModel(Path(item['cif']).parent);v=m.atoms[a]
            tensor=v['cartesian_tensor']
            eigen=np.linalg.eigvalsh(tensor) if tensor is not None else None
            guide['shared'].append(dict(pair=[a,b],before_A=dist,common_element=v['element'],Ueq=v['Ueq'],
                min_eigen_A2=float(eigen[0]) if eigen is not None else None,
                delta_R1=item['metrics']['R1_observed']-data['control']['R1_observed'],
                max_shift_esd=item['metrics']['last_abs_max_shift_esd'],cif=item['cif']))
        if guide['shared']:
            step('shared_site_needs_local_evidence','逐一核对两个取向的成键对象、共用位点椭球和峰谷。多个共用方案同样拟合时，保留备选并报告歧义。',
                 dict(control=str(path.parent/'control'),alternatives=len(guide['shared'])))
    source=folder/'source'
    if (source/'case.cif').is_file() and (source/'case.hkl').is_file():
        model=WorkingModel(source)
        sg=gemmi.find_spacegroup_by_ops(gemmi.GroupOps(model.ops))
        if sg:
            data=absence_classes(source/'case.hkl',sg)
            guide['absence_check']=dict(spacegroup=sg.xhm(),**data)
            if data['above10'] or (data['above3']>=3 and data['above3']/max(1,data['measured_forbidden_orbits'])>.08):
                step('review_symmetry','检查列出的禁反射和原始帧，再比较候选空间群、重叠或多晶。重新确认前保留空间群不确定性。',data)
    if not sensitivity:
        step('orientation_scope','先核对取向是否由分子两端的密度共同支持；局部密度走局部分裂，客体结构未知时将不同化学组成列为候选。',review.get('status',result.get('status')))
    guide['scope']='Working guidance; an R1 improvement does not distinguish equivalent chemical hypotheses.'
    write_json(folder/'orientation_guidance.json',guide)
    return guide

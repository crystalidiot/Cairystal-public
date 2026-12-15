"""Trace every observation in a flagged family, including weak and negative repeats."""
import csv
from collections import Counter
from symmetry_evidence import family
from crystal_runtime import sha


def classify(control, common, total, covered, unexplained):
    if not control['checked']:
        return 'invalid_control'
    if not control['stable']:
        return 'unstable_control'
    if (common['status']!='compared' or common['signed_indices']<100
            or common['raw_rows']<.85*common['input_rows'] or not total or covered!=total):
        return 'incomplete_coverage'
    if unexplained==total:
        return 'check_frames'
    return 'compare_settings'


def trace(path, data, parent, evidence, control, common, predicted):
    """Use only the shared-index scale. Never infer I=0 when LIST 4 omits a row."""
    ops=parent.operations()
    stage=control['stage']
    scale=common.get('models',{}).get(stage,{}).get('scale')
    families={tuple(r['representative']):r for r in evidence['strong']}
    expected=sum(r['repeats'] for r in families.values())
    rows=[]
    totals=Counter()
    for j in ops.systematic_absences(data['h']).nonzero()[0]:
        h=data['h'][j].tolist()
        key=family(ops,h)
        if key not in families:
            continue
        i,s=map(float,data['values'][j])
        f=predicted.get(tuple(h))
        fit=scale*f if scale is not None and f is not None else None
        delta=(i-fit)/s if fit is not None else None
        flag=i/s>5
        totals.update(flagged=int(flag),covered=int(flag and fit is not None),
                      unexplained=int(flag and delta is not None and abs(delta)>5))
        item=families[key]
        rows.append([int(data['lines'][j]),*h,item['zone'],*key,item['above_3sigma'],item['repeats'],
                     i,s,i/s,flag,fit,delta,control['stable'],control['checked']])
    if len(rows)!=expected or totals['flagged']!=evidence['rows_gt5']:
        raise ValueError('Mismatch between parent families and original HKLF 4 lines')
    with path.open('x',encoding='utf-8-sig',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow('HKL_line h k l zone family_h family_k family_l family_above3 family_size I sigma I_over_sigma above5 scaled_Fc2 delta_over_sigma stable checked'.split())
        writer.writerows(sorted(rows,key=lambda r:(-r[12],r[0])))
    return dict(families=len(families),repeated=evidence['repeated_gt3'],rows=len(rows),
                above5=totals['flagged'],covered=totals['covered'],still_gt5=totals['unexplained'],
                group=control['group'],outcome=classify(control,common,totals['flagged'],
                totals['covered'],totals['unexplained']),csv=str(path),sha256=sha(path),
                omit_applied=False,adopted=False)

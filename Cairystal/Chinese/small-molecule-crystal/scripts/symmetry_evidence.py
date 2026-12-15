"""Measured systematic absences and descriptive, matched-index comparisons. No HKL edits."""
from collections import defaultdict, Counter
from pathlib import Path
import math

import gemmi

from crystal_runtime import REFLECTION_TAGS, sha


def observations(path, digest):
    """Signed, unmerged HKLF 4. Never count unrecorded reciprocal positions as zeros."""
    import numpy as np
    h,values,lines=[],[],[]
    unusable=0
    ended=False
    for line_number,line in enumerate(Path(path).read_text('latin1').splitlines(),1):
        if not line.strip():
            continue
        idx=tuple(int(line[i:i+4]) for i in (0,4,8))
        if idx==(0,0,0):
            ended=True
            break
        intensity,sigma=float(line[12:20]),float(line[20:28])
        if (not math.isfinite(intensity) or not math.isfinite(sigma)
                or line[28:].strip() and int(line[28:])<0):
            raise ValueError('Unsupported intensity, uncertainty or overlapping observations')
        if sigma<=0:
            unusable+=1
            continue
        h.append(idx)
        lines.append(line_number)
        values.append((intensity,sigma))
    if not h or sha(path)!=digest:
        raise ValueError('No complete, unchanged HKLF 4 stream')
    return dict(h=np.asarray(h,dtype=np.int32),values=np.asarray(values),lines=lines,skipped=unusable,sha256=digest,
                end='000' if ended else 'EOF')


def family(ops,h):
    """Group only by the tested operations. Do not assume extra Friedel equivalence."""
    return min(tuple(op.apply_to_hkl(h)) for op in ops.sym_ops)


def classify_zone(sg,h):
    if any(sum(x*y for x,y in zip(t,h))%gemmi.Op.DEN for t in sg.operations().cen_ops):
        return 'centring'
    if sg.crystal_system_str()=='monoclinic' and sg.qualifier.lstrip('-').startswith('b'):
        if h[0]==h[2]==0:
            return '0k0'
        if not h[1]:
            return 'h0l'
    return 'other'


def absences(data,sg):
    import numpy as np
    ops=sg.operations()
    grouped=defaultdict(list)
    absent=ops.systematic_absences(data['h'])
    for j in np.flatnonzero(absent):
        h=data['h'][j].tolist()
        i,s=map(float,data['values'][j])
        grouped[family(ops,h)].append((i/s,h,i,s))
    positives=data['values'][~absent,0]
    positives=positives[positives>0]
    median=float(np.median(positives)) if len(positives) else None
    zones=defaultdict(Counter)
    strong=[]
    for key,rows in grouped.items():
        zone=classify_zone(sg,key)
        counts=zones[zone]
        counts.update(rows=len(rows),families=1)
        positive=sum(r[0]>3 for r in rows)
        significant=sum(r[0]>5 for r in rows)
        if significant:
            z,h,i,s=max(rows)
            repeated=positive>=2
            strong.append(dict(representative=list(key),zone=zone,peak_hkl=h,max_z=round(z,3),
                               repeats=len(rows),above_3sigma=positive,above_5sigma=significant,
                               intensity=i,sigma=s,median_z=round(float(np.median([r[0] for r in rows])),3),
                               relative_to_positive_median=round(i/median,5) if median else None))
            counts.update(rows_gt5=significant,families_gt5=1,repeated_gt3=int(repeated))
    strong.sort(key=lambda v:-v['max_z'])
    n=sum(t['above_5sigma'] for t in strong)
    return dict(measured_rows=int(absent.sum()),families=len(grouped),rows_gt5=n,families_gt5=len(strong),
                repeated_gt3=sum(t['above_3sigma']>=2 for t in strong),
                by_zone={k:dict(v) for k,v in zones.items()},strong=strong,
                evidence='violations' if n else 'no_strong_rows' if grouped else 'not_observed',
                confirmed=False)


def fcf_map(path,sg):
    block=gemmi.cif.read_file(str(path)).sole_block()
    if (block.find_value('_shelx_refln_list_code')!='4' or
            gemmi.cif.as_number(block.find_value('_shelx_F_squared_multiplier') or '?')!=1):
        raise ValueError('Expected unscaled LIST 4 intensities')
    ops=sg.operations()
    lookup={}
    for h,k,l,fc,fo,sigma,flag in block.find(REFLECTION_TAGS):
        if flag.lower()=='x':
            continue
        idx=(int(h),int(k),int(l))
        val=float(fc)
        if not math.isfinite(val) or val<0:
            raise ValueError('Invalid calculated squared structure factor')
        if ops.is_systematically_absent(idx):
            continue
        for op in ops.sym_ops:
            key=tuple(op.apply_to_hkl(idx))
            if key in lookup and not math.isclose(lookup[key],val,abs_tol=.02,rel_tol=1e-6):
                raise ValueError('Conflicting equivalent calculated intensities')
            lookup[key]=val
    if not lookup:
        raise ValueError('No active calculated reflections')
    return lookup


def intersection(data,maps):
    """Descriptive agreement on shared measured indices, not a test of significance or R1."""
    import numpy as np
    if len(maps)<2:
        return dict(status='insufficient_models')
    keys=set.intersection(*(set(m) for m in maps.values()))
    # Repeated observations at an identical signed hkl have total weight one.
    included=[(tuple(h),float(row[0])) for h,row in zip(data['h'].tolist(),data['values']) if tuple(h) in keys]
    multiplicity=Counter(h for h,i in included)
    summary=dict(signed_indices=len(multiplicity),raw_rows=len(included),input_rows=len(data['h']),
                 convention='Mean absolute intensity residual / mean |I|. One LS scale per FCF, inverse repeat count per signed index. No Friedel merging, no FCF-only rows.')
    if len(multiplicity)<30:
        return dict(summary,status='insufficient_coverage')
    w=np.array([1./multiplicity[h] for h,i in included])
    obs=np.array([i for h,i in included])
    norm=float(np.sum(w*abs(obs)))
    out={}
    for stage,m in maps.items():
        pred=np.array([m[h] for h,i in included])
        denom=float(np.sum(w*pred**2))
        scale=float(np.sum(w*obs*pred))/denom if denom else 0
        if scale<=0 or not norm or not math.isfinite(scale):
            return dict(summary,status='unscalable')
        out[stage]=dict(scale=scale,relative_error=round(float(np.sum(w*abs(obs-scale*pred)))/norm,6))
    return dict(summary,status='compared',models=out)


def forbidden_fit(reference,models,maps,common):
    """Predict the strongest measured member per violating family, using common-index scales."""
    if common['status']!='compared':
        return []
    out=[]
    for row in models:
        name=row['stage']
        if name==reference['stage']:
            continue
        target=gemmi.find_spacegroup_by_name(row['group']).operations()
        scale=common['models'][name]['scale']
        results=[]
        for obs in reference['absence']['strong']:
            h=obs['peak_hkl']
            item=dict(peak_hkl=h,zone=obs['zone'],observed=obs['intensity'],sigma=obs['sigma'])
            if target.is_systematically_absent(h):
                item.update(status='also_forbidden')
            elif tuple(h) not in maps[name]:
                item.update(status='not_measured_in_list4')
            else:
                fc=maps[name][tuple(h)]*scale
                item.update(status='estimated',scaled_Fc2=fc,
                            delta_over_input_sigma=(obs['intensity']-fc)/obs['sigma'])
            results.append(item)
        if results:
            covered=[t for t in results if t['status']=='estimated']
            out.append(dict(reference=reference['stage'],alternative=name,stable=not row['problems'],
                            covered=len(covered),still_gt5=sum(abs(t['delta_over_input_sigma'])>5 for t in covered),
                            peaks=results,scope='Largest positive I/sigma per flagged family. Same-data diagnostic only, not a hypothesis test or an OMIT list.'))
    return out


def main():
    import argparse
    import json
    from pipeline_intake import bootstrap,unlinked
    p=argparse.ArgumentParser(description='Check recorded HKLF 4 rows in the supplied settings. No structure solution or upload.')
    p.add_argument('--hkl',required=True)
    p.add_argument('--group',action='append',required=True,help='Repeat for another Hermann-Mauguin setting')
    p.add_argument('--profile',help='Trusted local Cairystal environment profile')
    p.add_argument('--output',required=True)
    a=p.parse_args()
    try:
        if a.profile:
            bootstrap(json.loads(unlinked(a.profile).read_text('utf-8-sig')))
        path=unlinked(a.hkl)
        out=unlinked(a.output)
        if out.exists():
            raise FileExistsError('Output already exists')
        data=observations(path,sha(path))
        groups={}
        for name in a.group:
            sg=gemmi.find_spacegroup_by_name(name)
            if not sg:
                raise ValueError('Unknown setting: '+name)
            groups[sg.xhm()]=absences(data,sg)
        result=dict(source=str(path),sha256=data['sha256'],rows=len(data['h']),settings=groups,
                    skipped_nonpositive_sigma=data['skipped'],confirmed=False,omit_applied=False)
        payload=json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2)
        out.parent.mkdir(parents=True,exist_ok=True)
        with out.open('x',encoding='utf8') as stream:
            stream.write(payload)
        print(json.dumps(dict(status='screened',record=str(out),groups={k:{n:v[n] for n in
              ('measured_rows','rows_gt5','families_gt5','evidence')} for k,v in groups.items()})))
        return 0
    except (OSError,ValueError,RuntimeError,ImportError,TypeError) as exc:
        print(json.dumps(dict(status='error',error=str(exc))))
        return 2


if __name__=='__main__':
    raise SystemExit(main())

"""Check an instrument's sibling _4/_5 exports before suggesting a twin trial."""
import math
import statistics
from collections import Counter

def observations(path,overlap):
    group=[]
    with path.open('rb') as stream:
        for number,line in enumerate(stream,1):
            if not line.strip():continue
            try:
                hkl=tuple(int(line[j:j+4]) for j in (0,4,8))
                if hkl==(0,0,0):
                    break
                intensity,sigma=float(line[12:20]),float(line[20:28])
                if not math.isfinite(intensity) or not math.isfinite(sigma) or sigma<=0:raise ValueError
                column=line[28:].strip()
                if overlap:
                    domain=int(column)
                    if domain==0:raise ValueError
                else:
                    if column and int(column) not in (0,1):raise ValueError
                    domain=1
            except ValueError as exc:raise ValueError(f'Invalid reflection or component at {path.name} line {number}') from exc
            group.append((hkl,domain,intensity,sigma))
            if domain>0:
                yield group
                group=[]
    if group:raise ValueError('Unterminated overlap group in '+path.name)

def assess_pair(hkl4,hkl5):
    singles={}
    for group in observations(hkl4,False):
        h,_,i,s=group[0]
        # Duplicates are not independently identifiable measurements for this test.
        singles[h]=(i,s) if h not in singles else None
    patterns=Counter();pairs=[];seen=set();duplicates=set()
    for group in observations(hkl5,True):
        tags=tuple(row[1] for row in group);patterns[tags]+=1
        if len({abs(n) for n in tags})!=len(tags):raise ValueError('Repeated component in a measured overlap group')
        if tags!=(1,):continue
        h,_,y,sy=group[0]
        if h in seen:duplicates.add(h)
        seen.add(h)
        if singles.get(h):
            x,sx=singles[h]
            if x>3*sx and y>3*sy:pairs.append((h,x,y))
    pairs=[(x,y) for h,x,y in pairs if h not in duplicates]
    cc=None
    if len(pairs)>=30:
        # Compare log intensities to limit leverage of a single strong reflection.
        a,b=zip(*[(math.log(x),math.log(y)) for x,y in pairs])
        if max(a)>min(a) and max(b)>min(b):cc=statistics.correlation(a,b)
    codes=sorted({abs(v) for p in patterns for v in p})
    compatible=codes==[1,2] and any(len(p)>1 for p in patterns) and cc is not None and cc>.90
    return dict(status='two_domain_control_available' if compatible else 'review_pairing',
                unsplit_matched_strong=len(pairs),log_intensity_cc=cc,components=codes,
                groups={','.join(map(str,p)):v for p,v in patterns.items()},
                action=('Compare a native BASF/HKLF 5 model in a new folder with the unchanged HKLF 4 solution. '
                        'Confirm indexing, apply any change of basis to every domain row, retain the group order, '
                        'and compare the same HKLF 5 observations for model selection. Keep the FCF matching each CIF.'
                        if compatible else 'Review the relationship and scaling of the two exports before using the overlap data.'))

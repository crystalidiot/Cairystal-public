"""Independent refinements for nearly coincident corresponding sites with no riding H."""
import itertools
import numpy as np
from guest_paths import WorkingModel,native
from crystal_runtime import write_json
from pathlib import Path

def candidates(m,groups,max_distance=.40):
    a,b=groups
    if len(a)!=len(b) or not a or len(set(a+b))!=len(a+b):raise ValueError('Two disjoint lists of unique corresponding labels required')
    pa={m.atoms[k]['part'] for k in a}
    pb={m.atoms[k]['part'] for k in b}
    if len(pa)!=1 or len(pb)!=1 or pa==pb or 0 in pa|pb:
        raise ValueError('Each list must belong to its own nonzero PART')
    pairs=[]
    for i,j in zip(a,b):
        x,y=m.atoms[i],m.atoms[j]
        if x['element']!=y['element']:raise ValueError('Atom types differ across the supplied correspondence')
        if x['part']==y['part'] or 0 in (x['part'],y['part']):raise ValueError('Expected two different nonzero PARTs')
        if x['residue']!='0' or y['residue']!='0' or m.h[i] or m.h[j]:continue
        if x['encoded_sof']!=-y['encoded_sof'] or abs(x['encoded_sof'])<21 or abs(x['occupancy']+y['occupancy']-1)>.003:continue
        d=m.length(m.at[i],m.at[j])
        if d<=max_distance:pairs.append((i,j,d))
    return sorted(pairs,key=lambda v:v[2])

def merged(m,pairs):
    a_to_b=dict((a,b) for a,b,_ in pairs)
    reverse={b:a for a,b in a_to_b.items()};out=[];previous=0
    for r in m.rows:
        k=r[0].upper()
        if k=='PART':
            if len(r)!=2:raise ValueError('Explicit atom occupancies required')
            previous=int(r[1])
        if k in reverse:continue
        if k in a_to_b:
            out.extend([['PART','0'],[*r[:5],'11',*r[6:]],['PART',str(previous)]])
        elif k in ('SADI','DFIX','DANG','RIGU','SIMU','DELU','ISOR','FLAT'):
            if any(v in ('>','<') or '*' in v for v in r):raise ValueError('Atom-range restraints need review')
            row=[reverse.get(v.upper(),v) for v in r]
            if k=='SADI' and row[2:4]==row[4:6] and len(row)==6:continue
            out.append(row)
        elif any(v.upper() in reverse or v.upper() in a_to_b for v in r[1:]):
            raise ValueError('Other atom-specific control needs review: '+' '.join(r))
        else:out.append(r)
    return out

def compare(base,out,tools,groups):
    base=Path(base).resolve();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=False)
    from crystal_runtime import paired_bundle,sha
    audit=paired_bundle(base,'case')
    m=WorkingModel(base)
    pairs=candidates(m,groups)
    shortlisted=pairs[:3]
    tests=[(x,) for x in shortlisted]
    if len(shortlisted)>1:tests.append(tuple(shortlisted))
    result=dict(pairs=pairs,trials=[],source_hashes=audit['source_sha256'],adopted=False)
    result['control']=native(base,out/'control',m.rows,tools,14)
    for n,subset in enumerate(tests,1):
        branch=out/f'shared_{n}';item=dict(subset=subset)
        try:
            item['metrics']=native(base,branch,merged(m,subset),tools,18)
            check=paired_bundle(branch,'case')
            item.update(cif=str(branch/'case.cif'),unit_discrepancies=check['occupancy']['unit_discrepancies'])
        except (ValueError,KeyError,OSError,RuntimeError) as exc:item['error']=str(exc)
        result['trials'].append(item)
    assert all(sha(path)==audit['source_sha256'][k] for k,path in audit['files'].items())
    write_json(out/'result.json',result)
    return result

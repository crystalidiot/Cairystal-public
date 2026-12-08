"""Reuse a bounded TwinRotMat search within a job after hydrogen-only editing."""
import hashlib
import json
import math
import os
from pathlib import Path
from uuid import uuid4

import gemmi
from crystal_runtime import records, sha
from shelx_input_preflight import atom_row


def job_cache(output, job_root=None):
    """Only sibling revisions inside an explicitly shared job can reuse diagnostics."""
    output=Path(output).resolve()
    root=Path(job_root).resolve() if job_root else output
    if root!=output and root not in output.parents:
        raise ValueError('The twin diagnostic output must belong to the specified job')
    return root/'.cairystal-twin-search'


def snapshot(res):
    rows=records(Path(res).read_text('latin1'))
    sfacs=[r[1:] for r in rows if r[0].upper()=='SFAC']
    if len(sfacs)!=1 or any(not x.isalpha() for x in sfacs[0]):return None
    atoms={};hydrogens={};controls=[];restraints=[];weights=[];afix='0'
    for row in rows:
        k=row[0].upper()
        if k=='AFIX':
            afix=row[1];continue
        if atom_row(row):
            elem=sfacs[0][int(row[1])-1].upper()
            if elem in {'H','D'}:
                if k in hydrogens:return None
                hydrogens[k]=(elem,afix,tuple(float(x) for x in row[2:]))
                continue
            if k in atoms or afix!='0' or len(row) not in (7,12):return None
            values=[float(x) for x in row[2:]]
            if not all(map(math.isfinite,values)):return None
            atoms[k]=(elem,values)
        elif k=='DFIX':
            restraints.append(row)
        elif k=='WGHT':weights=list(map(float,row[1:]))
        elif k=='FVAR':
            if len(row)!=2:return None
        elif k in {'BOND','CONF','HTAB','L.S.','PLAN','FMAP','ACTA','LIST'}:continue
        elif k in {'CELL','ZERR','LATT','SYMM','SFAC','UNIT','HKLF','TEMP','SIZE','MERG','OMIT','SHEL','EXTI'}:
            controls.append(row)
        else:return None  # Unhandled constraints, PART/RESI, includes or masks.
    for r in restraints:
        start=2
        try:float(r[2]);start=3
        except ValueError:pass
        labels=[x.upper() for x in r[start:]]
        if not labels or len(labels)%2 or not all(
                {a,b} & hydrogens.keys() and {a,b} <= hydrogens.keys()|atoms.keys() for a,b in zip(labels[::2],labels[1::2])):
            controls.append(r)
    cell=next(r for r in rows if r[0].upper()=='CELL')
    return atoms,controls,gemmi.UnitCell(*map(float,cell[2:])),weights,hydrogens


def comparable(old,new):
    a=snapshot(old);b=snapshot(new)
    if not a or not b or a[1]!=b[1] or a[0].keys()!=b[0].keys() or not a[0]:return None
    if len(a[3])!=len(b[3]) or any(abs(x-y)>max(.002,.10*max(abs(x),abs(y))) for x,y in zip(a[3],b[3])):return None
    shift=adp=0.
    for label,(element,x) in a[0].items():
        elem,y=b[0][label]
        if elem!=element or len(x)!=len(y) or x[3]!=y[3]:return None
        diff=a[2].orthogonalize(gemmi.Fractional(*(i-j for i,j in zip(x[:3],y[:3]))))
        shift=max(shift,math.hypot(diff.x,diff.y,diff.z))
        adp=max(adp,max(abs(i-j) for i,j in zip(x[4:],y[4:])))
    if shift>.025 or adp>.0075:return None
    if a[4].keys()!=b[4].keys():return None
    changed_h=sum(a[4][k]!=b[4][k] for k in a[4])
    if not changed_h and (shift>1e-8 or adp>1e-8):return None
    return {'heavy_sites':len(a[0]),'changed_H_records':changed_h,'max_heavy_shift_A':shift,'max_ADP_change_A2':adp}


def location(cache,hkl,alerts,decision,software,seconds):
    # Intensity-outlier alerts can change their offending HKLs between fits.
    if not cache or not decision['run'] or any(str(a['code']).zfill(3) in {'919','934','939'} for a in alerts):return None
    from twin_quick import SIGNALS
    signals=sorted((str(a['code']).zfill(3),a.get('level','')) for a in alerts
                   if str(a['code']).zfill(3) in SIGNALS or a.get('level') in ('A','B'))
    key=[sha(hkl),signals,decision['signals'],seconds,sha(software['platon']),sha(software['shelxl'])]
    return Path(cache)/(hashlib.sha256(json.dumps(key).encode()).hexdigest()+'.json')


def lookup(entry,current_res):
    if not entry or not entry.is_file():return None
    try:
        ptr=json.loads(entry.read_text('utf8'))
        log=Path(ptr['result'])
        if sha(log)!=ptr['result_sha256']:return None
        last=json.loads(log.read_text('utf8'))
        old=log.parent/'baseline/case.res'
        if sha(old)!=ptr['res_sha256']:return None
        delta=comparable(old,current_res)
        if delta:return dict(previous_status=last['status'],previous_result=str(log),
                             previous_sha256=ptr['result_sha256'],**delta)
    except (OSError,RuntimeError,ValueError,TypeError,IndexError,KeyError,StopIteration):pass
    return None


def remember(entry,output,status):
    if not entry or status not in {'timeout','no_usable_candidate_output','twin_comparison_ready','law_requires_specialist_route'}:return
    path=(output/'result.json').resolve()
    receipt={'result':str(path),'result_sha256':sha(path),'res_sha256':sha(output/'baseline/case.res')}
    entry.parent.mkdir(parents=True,exist_ok=True)
    temp=entry.with_name(entry.name+uuid4().hex+'.tmp')
    temp.write_text(json.dumps(receipt),'utf8')
    os.replace(temp,entry)

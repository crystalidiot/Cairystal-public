"""Native current-model comparisons shared by symmetry and chain repair tools."""
from pathlib import Path
import json,math,re,shutil,time
import gemmi
from structure_diagnostics import structure,res_records,digest
from crystal_runtime import write_json,run_command,local_validation,paired_bundle
from crystal_session import logical_text
from audit_occupancy import audit
from refinement_gate import assess

def model(base):
    b,c,ops,atoms,p=structure(Path(base)/'case.cif',Path(base)/'case.res')
    return b,c,ops,{a['label'].upper():a for a in atoms},p

def children(parsed):
    out={};parent=None
    for a in parsed['atoms']:
        if a['element'].upper()!='H':parent=a['label'].upper();out[parent]=[]
        elif parent and a['afix'] in {3,13,23,33,43,83,93,123,133,137,147,163}:out[parent].append(a)
        else:raise ValueError('Unassigned or free H requires separate orientation review')
    return out

def replace_fragment(base,positions,hcounts,extra=(),parts=None):
    """Replace whole riding groups, retaining unrelated atoms and controls."""
    b,cell,ops,atoms,p=model(base);hs=children(p);keys={x.upper() for x in positions};allrows=p['rows'];by={a['label'].upper():a for a in p['atoms']}
    if not keys<=by.keys():raise ValueError('Unknown rebuild labels')
    removed=keys|{h['label'].upper() for k in keys for h in hs[k]};rows=[];skip_afix=False
    protected={'EADP','EXYZ','DFIX','DANG','SADI','SAME','FLAT','RIGU','DELU','SIMU','ISOR','BIND','FREE','CONN'}
    for row in allrows:
        k=row[0].upper()
        if k in protected and any(x.upper() in removed for x in row[1:]):raise ValueError('Existing target restraint/control needs explicit reconciliation: '+' '.join(row))
        if k in by and by[k]['element'].upper()!='H':skip_afix=k in keys
        if k in removed:continue
        if k=='AFIX' and skip_afix:continue
        if k=='HKLF':rows+=['AFIX 0']+list(extra)
        if k in {'L.S.','CGLS','ANIS'}:continue
        if k=='FVAR':rows+=['L.S. 20']+['HFIX '+str({1:43,2:23,3:33}[hcounts[x]])+' '+x for x in keys if hcounts.get(x)]
        rows.append(row)
    at=next(i for i,r in enumerate(rows) if isinstance(r,list) and r[0].upper()=='HKLF')
    insert=[]
    for k,xyz in positions.items():
        a=by[k.upper()];insert.append([a['label'],str(a['sfac_index']),*[f'{v:.8f}' for v in xyz],str(a['encoded_sof']),'.05'])
    rows[at:at]=insert
    return logical_text(rows)

def update_text(text,cycles=20,anis=False,weights=True):
    p=text.split('\nEND',1);w=re.findall(r'^WGHT\s+(.+)$',p[-1],re.M) if len(p)>1 else []
    from crystal_runtime import records
    rows=records(text);out=[]
    for row in rows:
        k=row[0].upper()
        if k in {'L.S.','CGLS','ANIS','LIST','ACTA','FMAP','PLAN'}:continue
        if k=='WGHT' and weights and w:row=['WGHT',*w[-1].split()]
        if k=='FVAR':out+=['L.S. '+str(cycles)]+(['ANIS'] if anis else [])
        if k=='HKLF':out+=['LIST 4','ACTA','FMAP 2','PLAN 60']
        out.append(row)
    return 'TITL Cairystal current-data disorder candidate\n'+logical_text(out)

def freeze_unstable_h(text,lst):
    matches=re.findall(r'Mean shift/esd.*?Maximum\s*=\s*([\d.]+)\s+for\s+tors\s+(\w+)',lst)
    if not matches or float(matches[-1][0])<=.1:return text,None
    target=matches[-1][1].upper();rows=text.splitlines();last=None;code=None;parent=None
    for i,line in enumerate(rows):
        f=line.split()
        if not f:continue
        if f[0].upper()=='AFIX':last=i;code=int(f[1])
        if f[0].upper()==target and code in {137,147}:
            rows[last]='AFIX 3';return '\n'.join(rows)+'\n',{'hydrogen':target,'old_afix':code,'new_afix':3,'reason':'Current last-cycle unstable rotating H torsion; geometry is provisional, not a proven donor orientation.'}
    return text,None

def run_native(base,out,text,software,cycles=20,full=True,defer_hfix=False):
    base=Path(base);out=Path(out);out.mkdir(parents=True,exist_ok=False);t=time.perf_counter();result={'status':'running','AB':None,'model_adopted':False,'freeze_events':[]}
    from native_resources import effective
    resource=effective();sourcehash={x.name:digest(x) for x in base.glob('case.*') if x.is_file()}
    try:
        from crystal_runtime import records
        if any(r[0].upper() in {'ABIN','TWIN','BASF'} or r[0].startswith('+') for r in records(text)):
            raise ValueError('FAB, twin or unresolved include inputs require their paired specialized runner')
        pending_hfix=[];saved_unit=None
        defer_hfix=bool(defer_hfix and re.search(r'(?mi)^HFIX\s',text))
        if defer_hfix:
            pending_hfix=re.findall(r'(?mi)^HFIX[^\r\n]*',text);saved_unit=re.search(r'(?mi)^UNIT[^\r\n]*',text).group(0)
            text=re.sub(r'(?mi)^HFIX[^\r\n]*\r?\n','',text)
            symbols=re.search(r'(?mi)^SFAC\s+([^\r\n]*)',text).group(1).upper().split();unit=saved_unit.split();unit[1+symbols.index('H')]='0';text=re.sub(r'(?mi)^UNIT[^\r\n]*',' '.join(unit),text)
        for turn in range(7 if defer_hfix else 5 if full else 1):
            if defer_hfix and turn==2:
                text=re.sub(r'(?mi)^FVAR','\n'.join(pending_hfix)+'\nFVAR',text);text=re.sub(r'(?mi)^UNIT[^\r\n]*',saved_unit,text)
            native=out/('cycle_'+str(turn));native.mkdir();(native/'case.ins').write_text(update_text(text,cycles,turn>0),encoding='ascii');shutil.copy2(base/'case.hkl',native/'case.hkl')
            process=run_command([software['shelxl'],'case',f"-t{resource['threads']}",f"-b{resource['matrix_parameters']}"],native,native/'process.log',180)
            write_json(native/'command.json',process);gate=assess(native,'case')
            if not gate['execution_complete']:raise ValueError('Native refinement incomplete: '+str(gate.get('failures')))
            text=(native/'case.res').read_text('latin1');text,event=freeze_unstable_h(text,(native/'case.lst').read_text('latin1'))
            if event:result['freeze_events'].append(event)
            if full and turn>=(4 if defer_hfix else 2) and not event and gate['metrics'].get('last_abs_max_shift_esd',999)<.01:break
        acc=audit(native/'case.res',gemmi)
        if acc['unit_discrepancies'] or acc['overlapping_orbit_groups']:raise ValueError('Post-refinement occupancy / UNIT / overlapping-orbit audit failed: '+str(acc.get('warnings')))
        paired=out/'paired';paired.mkdir()
        for ext in ['cif','res','ins','hkl','lst','fcf']:shutil.copy2(native/('case.'+ext),paired/('case.'+ext))
        # Carry only actual experimental metadata. Model tags, symmetry and formula are native.
        d=gemmi.cif.read_file(str(paired/'case.cif'));b=d.sole_block();old=gemmi.cif.read_file(str(base/'case.cif')).sole_block()
        for item in old:
            if item.pair and item.pair[0].startswith(('_exptl_','_diffrn_','_cell_measurement_','_computing_')):b.set_pair(*item.pair)
        d.write_file(str(paired/'case.cif'))
        result.update(status='refined_candidate',metrics=gate['metrics'],paired=str(paired),occupancy={'composition':acc['modeled_unit_cell_composition'],'warnings':acc['warnings']})
        if full:
            val=local_validation(software['platon'],paired,out/'validation','case',120)
            result.update(AB=val['validated_counts'],validation_complete=val['validation_complete'],validation=str(out/'validation'))
        result['scientific_acceptance']='not_established'
    except Exception as exc:result.update(status='failed',error=str(exc))
    result.update(seconds=time.perf_counter()-t,source_unchanged=all(digest(base/f)==h for f,h in sourcehash.items()))
    write_json(out/'result.json',result);return result

def score(result):
    m=result.get('metrics') or {};r=m.get('R1_observed');shift=m.get('last_abs_max_shift_esd')
    return (result['status']!='refined_candidate',result.get('chemical_conflicts',999),m.get('NPD_atoms',999) or 0,shift is None or shift>.1, r if r is not None else 999)

def finite_float(x):return isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x)

def viable_candidate(base,result):
    """Engineering promotion guard; promotion is not final chemical acceptance."""
    if result.get('status')!='refined_candidate' or result.get('validation_complete') is not True:return False
    m=result.get('metrics') or {};old=assess(Path(base),'case').get('metrics') or {}
    r=m.get('R1_observed');previous=old.get('R1_observed');shift=m.get('last_abs_max_shift_esd')
    if not all(finite_float(x) for x in [r,previous,shift]):return False
    return m.get('NPD_atoms')==0 and shift<.1 and r<=previous+.005

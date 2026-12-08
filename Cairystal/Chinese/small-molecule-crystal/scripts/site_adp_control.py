"""Compare a localized ADP simplification in both special-site center models."""
from collections import Counter
from pathlib import Path
import re
from convergence_trend import RECORD
from crystal_runtime import paired_bundle
from guest_paths import WorkingModel, native


def unstable_tips(text, permitted):
    rows=list(RECORD.finditer(text))[-4:]
    repeated=Counter()
    for row in rows:
        parameter=re.fullmatch(r'U(?:11|22|33|12|13|23)\s+([A-Za-z][A-Za-z0-9]{0,3})(?:\^\S+)?',row[3].strip())
        if parameter and abs(float(row[2]))>.1:
            label=parameter[1].upper()
            if label in permitted:repeated[label]+=1
    return {label for label,count in repeated.items() if count>=3}


def compare(report, labels, elements, branches, out, tools):
    controls=[v for v in report['controls'] if v['restraint_scale']==1]
    if len(controls)!=2 or any(c.get('error') or c.get('unit_discrepancies')!={} for c in controls):
        return []
    tips={group[j] for group in labels.values() for _,j in branches if elements[j]=='C'}
    chosen=set()
    for control in controls:
        met=control['metrics']
        if met.get('NPD_atoms')!=0 or met.get('last_abs_max_shift_esd') is None:return []
        if met['last_abs_max_shift_esd']>.1:
            log=(Path(control['directory'])/'case.lst').read_text('latin1')
            chosen.update(unstable_tips(log,tips))
    if not 1<=len(chosen)<=2:return []
    models=[]
    for control in controls:
        source=Path(control['directory']);model=WorkingModel(source)
        if any(model.atoms[k]['cartesian_tensor'] is None or not 0<model.atoms[k]['occupancy']<.6
               or not 0<model.atoms[k]['Ueq']<.40 for k in chosen):
            return []
        models.append(model)
    results=[]
    for control,model in zip(controls,models):
        source=model.directory
        rows=[]
        for raw in model.rows:
            row=list(raw);key=row[0].upper()
            if key in chosen:
                row=row[:6]+[f"{model.atoms[key]['Ueq']:.6f}"]
            elif key in {'ISOR','RIGU','DELU','SIMU','ANIS'} and chosen.intersection(row[1:]):
                # These instructions were generated with explicit per-group atom lists.
                row=[token for token in row if token not in chosen]
                if not set(row[1:]).intersection(model.heavy):continue
            rows.append(row)
        dest=out/('terminal_iso_shared' if control['shared'] else 'terminal_iso_split')
        item=dict(source=str(source),directory=str(dest),isotropic_labels=sorted(chosen),shared=control['shared'])
        try:
            item['metrics']=native(source,dest,rows,tools,60)
            check=paired_bundle(dest,'case')
            item['unit_discrepancies']=check['occupancy']['unit_discrepancies']
            final=WorkingModel(dest)
            item['terminal_Uiso']={k:final.atoms[k]['Ueq'] for k in chosen}
            item['metric_control']=control['metrics']
        except (ValueError,KeyError,OSError) as exc:item['error']=str(exc)
        results.append(item)
    return results

"""Bounded diagnostic screen for an involutory axis exchange in primitive P -1.

The predicted mate intensity and the residual share Fc in a naive regression.
Require improvement in two disjoint resolution bands and correlation with the
mate on reflections with weak calculated intensity. No claim of full overlap.
"""
from itertools import combinations

import gemmi
import numpy as np


def fit(reflections,cell):
    h=reflections[:,:3].astype(int)
    if not np.isfinite(reflections).all() or (h!=reflections[:,:3]).any():
        raise ValueError('Nonfinite or nonintegral reflection coordinates')
    calc,obs,sigma=reflections[:,3:].T
    if len(h)<500 or (sigma<=0).any() or (calc<0).any():
        return []
    table={tuple(x):i for i,x in enumerate(h.tolist())}
    table.update({tuple(x):i for i,x in enumerate((-h).tolist())})
    if len(table)!=2*len(h):
        return []
    test=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,0],[1,-1,0],[0,1,1],[0,1,-1],[1,0,1],[1,0,-1]])
    def spacing(arr):
        return np.array([cell.calculate_d(p) for p in arr.tolist()])
    d=spacing(h)
    candidates=[]
    for i,j in combinations(range(3),2):
        for sign in (1,-1):
            matrix=np.eye(3,dtype=int)
            matrix[[i,j]]=sign*matrix[[j,i]]
            mismatch=float(np.max(abs(spacing(test@matrix)/spacing(test)-1)))
            if mismatch>.020:
                continue
            indices=np.array([table.get(tuple(p),-1) for p in (h@matrix).tolist()])
            valid=(indices>=0)&(indices!=np.arange(len(indices)))
            if valid.sum()<max(.65*len(h),400):
                continue
            mate=calc[indices]
            scale=sigma+.04*(calc+mate)+.02*np.abs(obs)+.1
            x=(mate-calc)/scale
            y=(obs-calc)/scale
            bands=[]
            mid=np.median(d[valid])
            for band in (valid&(d>=mid),valid&(d<mid)):
                if band.sum()<150 or x[band]@x[band]<=0:
                    break
                f=float(x[band]@y[band]/(x[band]@x[band]))
                err=float(y[band]@y[band])
                gain=1-float(np.sum((y[band]-x[band]*f)**2))/err if err>0 else 0
                contrast=band&(mate>4*(calc+sigma))
                signal=float(np.mean(y[contrast]>0)) if contrast.any() else 0
                bands.append(dict(fraction=f,delta_loss=gain,strong_mates=int(contrast.sum()),positive_fraction=signal))
            if len(bands)!=2 or not all(.025<b['fraction']<.49 and b['delta_loss']>.075 and
                    b['strong_mates']>=20 and b['positive_fraction']>.68 for b in bands):
                continue
            estimates=[b['fraction'] for b in bands]
            if max(estimates)/min(estimates)>3:
                continue
            candidates.append(dict(matrix=matrix.ravel().tolist(),metric_deviation=mismatch,
                matched=int(valid.sum()),bands=bands,seed=round(sum(estimates)/2,5),
                full_overlap_established=False,check_unmerged_frames=True))
    return candidates


def propose(directory):
    from crystal_runtime import records
    rows=records((directory/'model.res').read_text('latin1'))
    if (any(r[0].upper() in {'TWIN','BASF','ABIN','SWAT','SYMM','OMIT','SHEL','PART','RESI'} for r in rows)
            or [r[1:] for r in rows if r[0].upper()=='HKLF']!=[['4']]
            or [r[1:] for r in rows if r[0].upper()=='LATT']!=[['1']]):
        return []
    block=gemmi.cif.read_file(str(directory/'model.fcf')).sole_block()
    tags=['index_h','index_k','index_l','F_squared_calc','F_squared_meas','F_squared_sigma','observed_status']
    data=[list(map(float,list(r)[:6])) for r in block.find(['_refln_'+k for k in tags]) if r[6].lower()=='o']
    if not data:
        return []
    cell=gemmi.UnitCell(*map(float,next(r[2:] for r in rows if r[0].upper()=='CELL')))
    return fit(np.asarray(data),cell)


def ring_evidence(directory,sites):
    """A narrow competing pyridyl C/N hypothesis only, not a universal C-N cutoff."""
    st=gemmi.read_small_structure(str(directory/'model.cif'))
    model={s.label.upper():s for s in st.sites}
    values=[]
    for original,a in sites.items():
        label=a['label']
        center=model[label]
        contacts=[model[l.upper()] for l,e,d in a['contacts_A'] if e.upper()=='C' and d<1.6]
        if len(contacts)!=2 or a['element'].upper() not in ('C','N') or a['charge']!=0:
            raise ValueError('Evidence outside neutral aromatic CN scope')
        if a['proposed_H']!=int(a['element'].upper()=='C'):
            raise ValueError('Expected aromatic CH or pyridyl nitrogen')
        distances=[st.cell.orthogonalize(s.fract-center.fract).length() for s in contacts]
        u=center.u_iso/(sum(s.u_iso for s in contacts)/2)
        good=(1.28<min(distances) and max(distances)<1.46 and .6<u<1.65 and
              (sum(distances)/2<1.372 if center.element.name=='N' else sum(distances)/2>1.36))
        values.append(dict(original=original,site=label,Ueq_ratio=round(u,4),bonds_A=distances,plausible=good))
    return values


def compare(stages,graph,trials,review,out,software,report,basis):
    from hypothesis_native import with_h,refine,valid,geometry,scalar
    from disorder_native import update_text
    from crystal_runtime import write_json
    from pathlib import Path
    known={t['id']:t['sites'] for t in review['trials']}
    if not known or any({s['element'].upper() for s in group.values()}!={'C','N'} for group in known.values()):
        raise ValueError('Outside mixed light-atom scope')
    laws=[]
    for t in trials:
        source=stages/t['stage']
        entry={'id':t['id']}
        report['trials'].append(entry)
        folder=out/('hydrogen_'+t['id'])
        text,h=with_h(source,stages.parent,graph,t['mapping'],basis)
        write_json(out/('H_'+t['id']+'.json'),h)
        row=entry['control']=refine(source,folder,text,software,'Compare all C/N assignments with graph-derived hydrogen sites')
        if not valid(row,t['metrics']):
            raise ValueError('Hydrogen control unstable')
        geometry(folder,graph,t['mapping'])
        entry['control_chemistry']=ring_evidence(folder,known[t['id']])
        entry['exchange_evidence']=propose(folder)
        laws.append(entry['exchange_evidence'])
    if any(len(a)!=1 or a[0]['matrix']!=laws[0][0]['matrix'] for a in laws):
        raise ValueError('No single shared reciprocal exchange across H-complete controls')
    if len({r['control']['hkl_sha256'] for r in report['trials']})!=1:
        raise ValueError('Candidate reflection sets differ')
    matrix=laws[0][0]['matrix']
    seed=float(np.mean([a[0]['seed'] for a in laws]))
    report.update(matrix=matrix,initial_BASF=seed,full_overlap_established=False,
        scope='Exploratory HKLF4 comparison only. Inspect raw frames and integration for partial overlap. '
              'BASF is model dependent, not a measured domain volume.')
    winners=[]
    for entry,t in zip(report['trials'],trials):
        control=entry['control']
        source=Path(control['path'])
        target=out/('exchange_'+t['id'])
        text=update_text((source/'model.res').read_text('latin1'),15,weights=False)
        cards='TWIN '+' '.join(map(str,matrix))+f'\nBASF {seed:.6f}\n'
        if text.count('HKLF 4')!=1:
            raise ValueError('HKLF 4 required')
        text=text.replace('HKLF 4',cards+'HKLF 4')
        row=entry['exchange']=refine(source,target,text,software,'Same WGHT, same HKL, test axis exchange as a diagnostic, not a verified twin law')
        if not valid(row,t['metrics']):
            raise ValueError('Incomplete exchange comparison')
        entry['BASF']=scalar(target,'BASF',1)
        geometry(target,graph,t['mapping'])
        chem=entry['exchange_chemistry']=ring_evidence(target,known[t['id']])
        m=row['metrics']
        entry['supported']=(all(s['plausible'] for s in chem)
             and all(s['plausible'] for s in entry['control_chemistry'])
             and m['R1_observed']<.85*control['metrics']['R1_observed'] and m['wR2']<control['metrics']['wR2']
             and max(abs(row[k]) for k in ('dmax','dmin'))<max(abs(control[k]) for k in ('dmax','dmin')))
        if entry['supported']:
            winners.append((entry,t,target))
    if len(winners)!=1:
        raise ValueError('CN geometry does not isolate one supported assignment')
    best,t,path=winners[0]
    for alt in report['trials']:
        if alt is best:
            continue
        if any(alt[r]['metrics']['R1_observed']-best[r]['metrics']['R1_observed']<.001
               or alt[r]['metrics']['wR2']<=best[r]['metrics']['wR2'] for r in ('control','exchange')):
            raise ValueError('No consistent C/N fit advantage')
    report['assignment']=t['id']
    return path,t['mapping'],[]


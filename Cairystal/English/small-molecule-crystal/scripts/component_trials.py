"""Bounded controls, always starting from the same unedited, current-run H-free model."""
from pathlib import Path
from itertools import combinations
import math,re
import gemmi
from molecular_parts import analyse,graph,terminal
from donor_competition import peaks
from riding_evidence import angle
from structure_diagnostics import nearest_images


def nitro_option(current,species):
    if 'N' not in species or current['plan']['element_changes']:
        return
    folder=Path(current['path'])
    st,sites,el,edges,h,coord,mult,links=graph(folder/'model.cif',current['plan'])
    if coord:
        return
    choices=[]
    for raw,k in current['plan']['rename'].items():
        if el[k]!='C':
            continue
        motif=terminal(k,el,edges,h)
        if not motif:continue
        ends,arm=motif
        if (not 1.39<=edges[k][arm]<=1.51 or len(edges[arm])!=3
                or not all(1.31<=d<=1.46 and el[j]=='C' for j,d in edges[arm].items() if j!=k)):
            continue
        hits=[q for q in peaks(folder,st,k,.55) if q['height']>=.4]
        if len({q['id'] for q in hits})<2:
            continue
        vec=[list(st.cell.orthogonalize(sites[j].fract-sites[k].fract)) for j in edges[k]]
        angles=[angle(a,b) for a,b in combinations(vec,2)]
        if sum(angles)<355 or not all(108<x<134 for x in angles):
            continue
        # Do not replace an acid, a metal-bound site or a plausible hydrogen-bonded carboxylate.
        if any(q['distance']<(2.10 if el[j]=='H' else 2.95) for o in ends for j,s in sites.items()
               if j not in ends and el[j] in ('O','N','H')
               for q in nearest_images(st.cell,st.spacegroup.operations(),list(sites[o].fract),list(s.fract),2.95)):
            continue
        choices.append(dict(source=raw,original=k,oxygens=ends,distances=edges[k],
                            control=current['name'],positive_peaks=hits))
    if len(choices)==1:
        return choices[0]


def nitro_support(control,candidate,option):
    path=Path(candidate['path'])
    st=gemmi.read_small_structure(str(path/'model.cif'))
    name=candidate['plan']['rename'][option['source']]
    near=list(peaks(path,st,name,.55))
    check=analyse(path/'model.cif',candidate['plan'])
    option.update(new_label=name,nearby_after=near,closed=check.get('all_fragments_close',False))
    return (option['closed'] and any(g['center']==name for g in check.get('nitro',[]))
            and not any(q['height']>=.4 for q in near)
            and control['hkl_sha256']==candidate['hkl_sha256']
            and control['hydrogen']['count']==candidate['hydrogen']['count']
            and max(abs(candidate['dmin']),abs(candidate['dmax']))<max(abs(control['dmin']),abs(control['dmax']))
            and candidate['metrics']['R1_observed']+.001<control['metrics']['R1_observed']
            and candidate['metrics']['wR2']<control['metrics']['wR2'])


def exchange_plan(current):
    """Move one proton at a time on a ring salt, preserving cell inventory."""
    if current['name']!='ring_NH':
        return
    parts=analyse(Path(current['path'])/'model.cif',current['plan'])
    zinc=parts.get('zinc')
    if not zinc or not parts['all_fragments_close']:
        return
    inverse={label:orig for orig,label in current['plan']['rename'].items()}
    empty=[inverse[k] for k in zinc['ring_sites'] if k not in zinc['donors']]
    donors=[inverse[k] for k in zinc['donors']]
    if len(empty)!=1 or not 1<=len(donors)<=4:
        return
    for k in donors:
        g=current['groups'][k]
        if (g['hfix']!=43 or not g.get('peak') or g['peak']['height']<.4
                or not .72<=g['peak']['distance']<=1.1):
            return
    return dict(assumptions=zinc,empty=empty[0],donors=donors,control=current['name'],alternatives=[])


def exchanges(start,plan):
    for i,key in enumerate(plan['donors'],1):
        name='exchange_'+str(i)
        groups=dict(start['groups'])
        del groups[key]
        groups[plan['empty']]=dict(element='N',count=1,hfix=43,peak=None)
        plan['alternatives'].append(dict(name=name,removed=key,added=plan['empty']))
        yield name,groups,start['plan']['element_changes']


def site_signal(incumbent,alternative,raw):
    """Positive difference density at the vacancy, with a single matched H in the incumbent."""
    src=gemmi.read_small_structure(str(Path(incumbent['path'])/'model.cif'))
    other=Path(alternative['path'])
    st=gemmi.read_small_structure(str(other/'model.cif'))
    key=incumbent['plan']['rename'][raw]
    site=next(x for x in src.sites if x.label.upper()==key)
    h=[list(t.fract) for t in src.sites if t.element.name=='H' and
       src.cell.orthogonalize(t.fract-site.fract).length()<1.13]
    if len(h)!=1:
        return []
    out=[]
    for q in peaks(other,st,key,1.10):
        if q['height']<.4 or q['distance']<.72:
            continue
        parent=next(x for x in st.sites if x.label.upper()==key)
        vec=st.cell.orthogonalize(gemmi.Fractional(*h[0])-parent.fract)
        dist=math.dist(list(vec),q['vector_cart'])
        if dist<.36:
            out.append(dict(peak=q['id'],height=q['height'],distance_to_H=dist))
    return out


def verify_exchanges(trials,plan):
    rows={t['name']:t for t in trials}
    start=rows[plan['control']]
    for item in plan['alternatives']:
        alt=rows[item['name']]
        if (alt.get('held') or not alt.get('hydrogen') or not alt.get('comparison_only') or
                alt['hkl_sha256']!=start['hkl_sha256'] or alt['plan']['rename']!=start['plan']['rename']
                or alt['plan']['element_changes']!=start['plan']['element_changes']
                or set(alt['groups'])!=(set(start['groups'])-{item['removed']})|{plan['empty']}
                or any(alt['groups'][k]!=start['groups'][k] for k in set(start['groups']) & set(alt['groups']))
                or alt['hydrogen']['count']!=start['hydrogen']['count']):
            return False
        signals=item['vacancy_peaks']=site_signal(start,alt,item['removed'])
        if (len(signals)!=1 or alt['metrics']['R1_observed']<=start['metrics']['R1_observed']+.0003
                or alt['metrics']['wR2']<=start['metrics']['wR2']):
            return False
    return bool(plan['donors']) and sorted(t['removed'] for t in plan['alternatives'])==sorted(plan['donors'])


def low_angle(folder,alert):
    """Recover the actual list below the measured theta minimum; no extrapolation."""
    import numpy as np
    from symmetry_evidence import observations,fcf_map
    from crystal_runtime import sha
    if alert['code']!='910' or alert['level']!='B' or alert['type']!=3:
        return
    match=re.search(r'Below Theta\(Min\)\D+(\d+)\s+Note',alert['text'],re.I)
    if not match:
        return
    path=folder/'model.hkl'
    st=gemmi.read_small_structure(str(folder/'model.cif'))
    cell,sg=st.cell,st.spacegroup
    if not sg.is_centrosymmetric():
        return
    raw=observations(path,sha(path))
    idx=raw['h'][~sg.operations().systematic_absences(raw['h'])]
    if raw['skipped'] or len(idx)<100:return
    dmax=float(np.max(cell.calculate_d_array(idx)))
    fcf=fcf_map(folder/'model.fcf',sg)
    if not fcf or abs(max(cell.calculate_d(h) for h in fcf)-dmax)>.0001:
        return
    if dmax<2 or max(cell.a,cell.b,cell.c)/dmax>35:return
    missing=gemmi.make_miller_array(cell,sg,dmax+1e-5,unique=True).tolist()
    theta=math.degrees(math.asin(st.wavelength/(2*dmax)))
    if not missing or len(missing)!=int(match[1]) or not theta>0:
        return
    return dict(count=len(missing),indices=missing,theta_min=theta,source='absent_in_input_HKL',
                cause_unknown=True,alert_retained=True,observations_changed=False)

"""Local N/O trials in matching substituted aromatic rings, without a reference graph."""
from collections import Counter
from pathlib import Path
import re

import gemmi
from riding_evidence import donor_code, angle
from structure_diagnostics import nearest_images


def ring_signature(k, elements, edges):
    """Describe the anchored six-carbon ring, reversing direction when necessary."""
    if len(edges[k])!=1:
        return None
    carbon,d=next(iter(edges[k].items()))
    if elements[carbon]!='C' or not 1.32<=d<=1.41:
        return None
    def walk(path):
        end=path[-1]
        for other,distance in edges[end].items():
            if elements[other]!='C' or not 1.33<=distance<=1.45:
                continue
            if len(path)==6:
                if other==carbon:
                    yield path
            elif other not in path:
                yield from walk(path+[other])
    paths=list(walk([carbon]))
    if len(paths)!=2 or len(edges[carbon])!=3:
        return None
    ring=set(paths[0])
    if any(len(edges[x])>3 or len(ring.intersection(edges[x]))!=2 for x in ring):
        return None
    def types(path):
        return tuple(tuple(sorted(elements[i] for i in edges[x] if i not in ring)) for x in path[1:])
    return ring,min(map(types,paths))


def peaks(folder,st,label,radius):
    site=next(s for s in st.sites if s.label.upper()==label)
    for line in (folder/'model.res').read_text('latin1').splitlines():
        fields=line.split()
        if len(fields)!=8 or not re.fullmatch(r'Q\d+',fields[0],re.I):
            continue
        xyz=list(map(float,fields[2:5]))
        for hit in nearest_images(st.cell,st.spacegroup.operations(),list(site.fract),xyz,radius):
            yield dict(hit,id=fields[0],height=float(fields[-1]))


def option(current,species):
    """Two matching aromatic environments and positive near-site density only trigger a trial."""
    from working_decision import inspect_cif
    if current['plan']['element_changes'] or not {'C','N','O','H'}<=set(species):
        return
    plans=current['groups']
    if not any(v['element']=='O' and v['peak'] for v in plans.values()):
        return
    folder=Path(current['path'])
    path=folder/'model.cif'
    data=inspect_cif(path,current['plan'],species)
    if data.get('issue')!='valence' or not data.get('bonds'):
        return
    st=gemmi.read_small_structure(str(path))
    el={s.label.upper():s.element.name for s in st.sites if s.element.name!='H'}
    if Counter(el.values())['N']<2:
        return
    edges={k:{} for k in el}
    for a,b,d in data['bonds']:
        edges[a][b]=edges[b][a]=d
    lookup=current['plan']['rename']
    controls=[(lookup[k],ring_signature(lookup[k],el,edges)) for k,v in plans.items()
              if v['element']=='O' and v['peak']]
    results=[]
    for raw,k in lookup.items():
        if el[k]!='N' or raw in plans:
            continue
        motif=ring_signature(k,el,edges)
        if not motif:
            continue
        same=[o for o,ref in controls if ref and motif[1]==ref[1] and motif[0].isdisjoint(ref[0])
              and abs(next(iter(edges[o].values()))-next(iter(edges[k].values())))<.04]
        if not same:
            continue
        signals=[p for p in peaks(folder,st,k,.56) if p['height']>=.40]
        if signals:
            results.append(dict(source=raw,previous_label=k,matching_O=same,nearby=signals,
                                control=current['name'],alternatives=['aryl_NH2','aryl_O','aryl_OH']))
    if len(results)==1:
        return results[0]


def observed_oh(row,key):
    """Only peaks from the independently refined oxygen trial can support the OH direction."""
    if row.get('name')!='aryl_O' or row.get('held') or not row.get('hydrogen'):
        return
    label=row['plan']['rename'][key]
    folder=Path(row['path'])
    st=gemmi.read_small_structure(str(folder/'model.cif'))
    site=next(s for s in st.sites if s.label.upper()==label)
    hits=[dict(h,element=s.element.name,label=s.label.upper()) for s in st.sites
          for h in nearest_images(st.cell,st.spacegroup.operations(),list(site.fract),list(s.fract),3.2)]
    nn=[h for h in hits if h['distance']<1.67]
    qs=[p for p in peaks(folder,st,label,1.10) if p['height']>=.30]
    result=donor_code('O',nn,qs)
    if not result:
        return
    code,peak=result
    acceptors=[h for h in hits if h['element'] in ('N','O') and 2.50<h['distance']<3.18
               and angle(peak['vector_cart'],h['vector_cart'])<22]
    if len(acceptors)!=1:
        return
    return dict(element='O',hfix=code,count=1,peak=peak,peak_source='aryl_O',acceptor=acceptors[0])


def variants(start,control,trials):
    k=control['source']
    # NH2 is a countermodel. Never adopt its idealised H positions from geometry alone.
    neutral=start['groups']
    yield 'aryl_NH2',dict(neutral,**{k:dict(element='N',count=2,hfix=93,peak=None)}),{}
    yield 'aryl_O',neutral,{k:'O'}
    oh=observed_oh(trials[-1],k)
    if oh:
        control['donor']=oh
        yield 'aryl_OH',dict(neutral,**{k:oh}),{k:'O'}


def supports_oh(rows,control):
    """Require an actual comparison against chemically plausible NH2, not just an empty N site."""
    trials={r['name']:r for r in rows}
    names=[control['control'],*control['alternatives']]
    if any(k not in trials or trials[k].get('held') or not trials[k].get('hydrogen') for k in names):
        return False
    base,amino,oxygen,oh=[trials[k] for k in names]
    key=control['source']
    residual=oh['hydrogen']['donors'][key]['residual_distance']
    def peak(r):
        return max(abs(r['dmin']),abs(r['dmax']))
    return (residual<=.30 and len({t['hkl_sha256'] for t in [base,amino,oxygen,oh]})==1
            and oh['metrics']['R1_observed']+.001<amino['metrics']['R1_observed']
            and peak(oh)<peak(amino) and peak(oh)<peak(oxygen)
            and all(oh['metrics']['R1_observed']<other['metrics']['R1_observed']
                    and oh['metrics']['wR2']<other['metrics']['wR2'] for other in [base,amino,oxygen]))


def donor_valence(row,key,species):
    """Require neutral valence closure of the fragment being edited, even in a co-crystal."""
    from working_decision import inspect_cif, valence
    cif=Path(row['path'])/'model.cif'
    report=inspect_cif(cif,row['plan'],species)
    if report['issue'] not in (None,'components'):
        return False
    elements={s.label.upper():s.element.name for s in gemmi.read_small_structure(str(cif)).sites
              if s.element.name!='H'}
    site=row['plan']['rename'][key]
    if elements[site]!='O' or report['hydrogens'].get(site)!=1:
        return False
    edges={k:set() for k in elements}
    for a,b,d in report['bonds']:
        edges[a].add(b)
        edges[b].add(a)
    todo=[site]
    fragment=set()
    while todo:
        x=todo.pop()
        if x not in fragment:
            fragment.add(x)
            todo.extend(edges[x]-fragment)
    part=valence({x:elements[x] for x in fragment},
                 {x:n for x,n in report['hydrogens'].items() if x in fragment},
                 [(a,b,d) for a,b,d in report['bonds'] if a in fragment])
    return part['issue'] is None and not part['formal_charge']

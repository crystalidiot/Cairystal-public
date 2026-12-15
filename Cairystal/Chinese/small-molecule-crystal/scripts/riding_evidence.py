"""Reversible riding-H proposals on fresh, H-free models without a chemical graph."""
from itertools import combinations
import math
import re

import gemmi
from structure_diagnostics import nearest_images

# Screening windows, not a bond-order dictionary. All results require chemical review.
COUNTS = {13: 1, 23: 2, 43: 1, 93: 2, 137: 3, 147: 1}


def angle(v,w):
    cosine = sum(a*b for a,b in zip(v,w))/(math.hypot(*v)*math.hypot(*w))
    return math.degrees(math.acos(max(-1., min(1.,cosine))))


def inversion_bridge(label,nn):
    """A planar aryl C joined to its inversion mate already has three C neighbours."""
    if len(nn)!=3 or any(x['element']!='C' for x in nn):
        return False
    mates=[x for x in nn if x['label']==label and x['symmetry']=='-x,-y,-z']
    ring=[x for x in nn if x['label']!=label and x['symmetry']=='x,y,z' and not any(x['translation'])]
    if (len(mates)!=1 or len(ring)!=2 or not 1.45<=mates[0]['distance']<=1.56
            or any(not 1.33<=x['distance']<=1.44 for x in ring)):
        return False
    angles=[angle(a['vector_cart'],b['vector_cart']) for a,b in combinations(nn,2)]
    return all(108<=a<=132 for a in angles) and sum(angles)>=356


def carbon_code(contacts):
    if not contacts or any(c['element'] not in ('C','N','O') for c in contacts):
        return None
    d = [c['distance'] for c in contacts]
    angles = [angle(x['vector_cart'],y['vector_cart']) for x,y in combinations(contacts,2)]
    if len(d)==1 and 1.43<=d[0]<=1.59 and (d[0]>=1.46 or contacts[0]['element']!='C'):
        return 137
    if len(d)==2 and 106<=angles[0]<=133 and 1.29<=min(d)<=1.42 and max(d)<=1.49:
        if all(c['element'] in ('C','N') for c in contacts):
            return 43
    if len(d) in (2,3) and all(97<=a<=120 for a in angles) and sum(angles)<348:
        if all((1.46 if c['element']=='C' else 1.41)<=c['distance']<=1.62 for c in contacts):
            return 23 if len(d)==2 else 13
    return None


def extra_carbon(contacts,hits):
    """Require directional peaks before extending to vinyl or alkyl halide geometry."""
    if len(contacts)!=2:
        return None
    a,b=sorted(contacts,key=lambda x:x['distance'])
    theta=angle(a['vector_cart'],b['vector_cart'])
    if (a['element']==b['element']=='C' and 1.28<=a['distance']<=1.37
            and 1.49<b['distance']<=1.56 and 112<=theta<=132):
        match=[q for q in hits if .75<=q['distance']<=1.14 and q['height']>=.30 and all(
            100<=angle(q['vector_cart'],x['vector_cart'])<=138 for x in contacts)]
        if len(match)==1:
            return 43,match
    bounds={'Cl':(1.68,1.88),'Br':(1.82,2.03),'I':(2.05,2.27)}
    if (a['element'] not in ('C','N') or not 1.44<=a['distance']<=1.60
            or b['element'] not in bounds or not 99<=theta<=120):
        return None
    lo,hi=bounds[b['element']]
    match=[q for q in hits if .78<=q['distance']<=1.19 and q['height']>=.24 and all(
        90<=angle(q['vector_cart'],x['vector_cart'])<=130 for x in contacts)]
    if (lo<=b['distance']<=hi and len(match)==2 and match[0]['id']!=match[1]['id']
            and 85<=angle(*[q['vector_cart'] for q in match])<=135):
        return 23,match


def supported_extension(contacts,hits):
    """One bounded trial, never assign from an intermediate C-C distance alone."""
    if len(contacts)!=2:
        return None
    a,b=sorted(contacts,key=lambda v:v['distance'])
    theta=angle(a['vector_cart'],b['vector_cart'])
    if (a['element']=='O' and b['element']=='C' and 1.17<=a['distance']<=1.26
            and 1.40<=b['distance']<=1.55 and 112<=theta<=130):
        aim=[-v/a['distance']-w/b['distance'] for v,w in zip(a['vector_cart'],b['vector_cart'])]
        peaks=[q for q in hits if .76<=q['distance']<=1.12 and q['height']>=.30
               and angle(q['vector_cart'],aim)<=16]
        if len(peaks)==1:
            return 43,peaks,'formyl'
    if (sorted([a['element'],b['element']])==['C','N'] and 101<=theta<=116
            and all(1.43<=c['distance']<=1.57 for c in contacts)):
        peaks=[q for q in hits if .78<=q['distance']<=1.14 and q['height']>=.30
               and all(94<=angle(q['vector_cart'],c['vector_cart'])<=125 for c in contacts)]
        if (len(peaks)==2 and peaks[0]['id']!=peaks[1]['id']
                and 91<=angle(*[q['vector_cart'] for q in peaks])<=125):
            return 23,peaks,'methylene_CN'


def amide_pair(nn,peaks,bonds,metals):
    """A terminal amide hypothesis needs a carbonyl and two distinct coplanar peaks."""
    if (len(nn)!=1 or nn[0]['element']!='C' or not 1.29<=nn[0]['distance']<=1.39):
        return None
    c=nn[0]['label']
    arm=bonds[c]
    oxygen=[v for v in arm if v['element']=='O' and 1.17<=v['distance']<=1.29]
    if (len(arm)!=3 or len(oxygen)!=1 or not any(v['element']=='C' for v in arm) or metals[c]
            or any(v['symmetry']!='x,y,z' or any(v['translation']) for v in arm)):
        return None
    x=nn[0]['vector_cart']
    y=oxygen[0]['vector_cart']
    if not 45<=angle(x,y)<=75:
        return None
    normal=[x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]
    found=[q for q in peaks if .72<=q['distance']<=1.08 and q['height']>=.32
           and 105<=angle(x,q['vector_cart'])<=135
           and abs(angle(normal,q['vector_cart'])-90)<=19]
    if (len(found)==2 and found[0]['id']!=found[1]['id']
            and 105<=angle(*[q['vector_cart'] for q in found])<=135):
        return found


def donor_code(element,contacts,peaks):
    """Require an appropriately directed positive peak. Leave ambiguous directions open."""
    matched=[]
    if element=='N' and len(contacts)==2 and all(
            x['element'] in ('C','N') and 1.28<=x['distance']<=1.51 for x in contacts):
        a,b=[x['vector_cart'] for x in contacts]
        if not 100<=angle(a,b)<=133:
            return None
        aim=[-v/math.hypot(*a)-w/math.hypot(*b) for v,w in zip(a,b)]
        code=43
        for peak in peaks:
            # Bound the offset from an idealized N-H; demand stronger support off-axis.
            limit=24 if peak['height']>=.50 else 18
            if .72<=peak['distance']<=1.09 and angle(aim,peak['vector_cart'])<=limit:
                matched.append(peak)
    elif (element=='O' and len(contacts)==1 and contacts[0]['element']=='C'
          and 1.31<=contacts[0]['distance']<=1.49):
        code=147
        for peak in peaks:
            if .67<=peak['distance']<=1.03 and 94<=angle(contacts[0]['vector_cart'],peak['vector_cart'])<=122:
                matched.append(peak)
    if len(matched)==1:
        return code,matched[0]


def oxygen_contrast(neighbors, metals, elements):
    """Compare one anomalous N site to multiple equivalent-looking O-C-O bridges."""
    groups=[]
    for label,nn in neighbors.items():
        if elements[label]!='C' or len(nn)!=3:
            continue
        ends=[x['label'] for x in nn if x['element'] in ('N','O') and 1.19<=x['distance']<=1.31]
        if (len(ends)==2 and all(len(neighbors[s])==1 and len(metals[s])==1 for s in ends)
                and sum(x['element']=='C' for x in nn)==1):
            groups.append(ends)
    controls=[pair for pair in groups if all(elements[k]=='O' for k in pair)]
    suspects=[k for pair in groups for k in pair if elements[k]=='N']
    if len(controls)>=2 and len(suspects)==1:
        return dict(label=suspects[0],alternative='O',controls=controls,
                    reason='One short metal-bound O-C-N terminus resembles multiple O-C-O bridges. Compare with O; check charge.')


def ring_contrasts(bonds,atoms,plans):
    """Two short edges and low relative U in a six-membered ring justify a nitrogen control."""
    def ring(path):
        for edge in bonds[path[-1]]:
            n=edge['label']
            if (edge['element'] not in ('C','N') or not 1.27<=edge['distance']<=1.47
                    or edge['symmetry']!='x,y,z' or any(edge['translation'])):
                continue
            if len(path)==6:
                if n==path[0]:
                    return True
            elif n not in path and ring(path+[n]):
                return True
        return False
    result=[]
    for k,p in plans.items():
        if p['element']!='C' or p['hfix']!=43:
            continue
        edges=bonds[k]
        if len(edges)!=2 or any(e['element']!='C' or not 1.30<=e['distance']<=1.37 for e in edges):
            continue
        mean=sum(atoms[e['label']].u_iso for e in edges)/2
        if 0<atoms[k].u_iso<.78*mean and ring([k]):
            result.append(dict(site=k,ratio=round(atoms[k].u_iso/mean,3),contacts=p['contacts']))
    return result


def tilted_nh(st,s,contacts,hits):
    """A unique off-bisector peak directed at a nearby oxygen can justify an AFIX 3 control."""
    if len(contacts)!=2 or any(x['element'] not in ('C','N') or not 1.28<=x['distance']<=1.51 for x in contacts):
        return None
    possible=[]
    for peak in hits:
        if not .76<=peak['distance']<=1.03 or peak['height']<.45:
            continue
        if any(not 100<=angle(peak['vector_cart'],c['vector_cart'])<=134 for c in contacts):
            continue
        for a in st.sites:
            if a.element.name!='O':
                continue
            for im in nearest_images(st.cell,st.spacegroup.operations(),list(s.fract),list(a.fract),3.05):
                if im['distance']>2.55 and angle(im['vector_cart'],peak['vector_cart'])<15:
                    possible.append(dict(peak,acceptor=a.label,DA=round(im['distance'],3),
                                         symmetry=im['symmetry'],translation=im['translation']))
    return possible[0] if len(possible)==1 else None


def propose(source,account):
    st=gemmi.read_small_structure(str(source/'model.cif'))
    cell=st.cell
    ops=st.spacegroup.operations()
    atoms={s.label.upper():s for s in st.sites}
    el={n:s.element.name for n,s in atoms.items()}
    raw={a['label'].upper():a for a in account['atoms']}
    if (len(atoms)!=len(st.sites) or len(raw)!=len(account['atoms']) or set(atoms)!=set(raw)
            or any(el[k].upper()!=a['element'].upper() or a['part'] or a['residue']!='0'
                   or not abs(a['inferred_cif_occupancy']-1)<1e-4
                   or not abs(atoms[k].occ-1)<1e-4 for k,a in raw.items())):
        raise ValueError('Ambiguous labels, partial occupancy, PART or RESI need dedicated review')
    q=[]
    for line in (source/'model.res').read_text('latin1').splitlines():
        if re.match(r'^\s*Q\d+\s+',line):
            t=line.split()
            if len(t)==8 and float(t[-1])>=.24:
                q.append((t[0],list(map(float,t[2:5])),float(t[-1])))
    bonds={};metals={};plans={};skipped={}
    for label,s in atoms.items():
        nn=bonds[label]=[]
        metals[label]=[]
        if el[label] not in ('C','N','O'):
            continue
        f=list(s.fract)
        for n,x in atoms.items():
            cutoff=(2.70 if x.element.is_metal else s.element.covalent_r+x.element.covalent_r+.27)
            for hit in nearest_images(cell,ops,f,list(x.fract),cutoff):
                hit.update(label=n,element=el[n])
                (metals[label] if x.element.is_metal else nn).append(hit)
        a=raw[label]
        if a['general_multiplicity']!=a['geometric_site_multiplicity'] or metals[label]:
            skipped[label]='metal contact or special site'
            continue
        if any(x['distance']<1.10 or x['symmetry']!='x,y,z' or any(x['translation']) for x in nn):
            skipped[label]='short or cross-boundary contact'
            continue
        peak=None
        supporting=[]
        extension=None
        if el[label]=='C':
            code=carbon_code(nn)
            if not code and len(nn)==2:
                hits=[dict(h,id=k,height=z) for k,xyz,z in q for h in nearest_images(cell,ops,f,xyz,1.20)]
                code,supporting=extra_carbon(nn,hits) or (None,[])
                if not code:
                    code,supporting,extension=supported_extension(nn,hits) or (None,[],None)
        else:
            hits=[dict(h,id=k,height=z) for k,xyz,z in q if z>=.30 for h in nearest_images(cell,ops,f,xyz,1.10)]
            proposal=donor_code(el[label],nn,hits)
            code,peak=proposal or (None,None)
            if not code and el[label]=='N':
                peak=tilted_nh(st,s,nn,hits)
                if peak:
                    code=3
        if code:
            plans[label]=dict(element=el[label],hfix=code,count=1 if code==3 else COUNTS[code],peak=peak,supporting=supporting,
                              contacts=[(x['label'],round(x['distance'],4)) for x in nn])
            if extension:
                plans[label]['extension']=extension
        elif (el[label]=='C' and len(nn)<3) or (el[label] in ('N','O') and len(nn)<3):
            skipped[label]='no unambiguous riding proposal'
    for k,reason in list(skipped.items()):
        if el[k]!='N' or reason!='no unambiguous riding proposal':
            continue
        f=list(atoms[k].fract)
        hits=[dict(h,id=label,height=z) for label,xyz,z in q
              for h in nearest_images(cell,ops,f,xyz,1.10)]
        pair=amide_pair(bonds[k],hits,bonds,metals)
        if pair:
            plans[k]=dict(element='N',hfix=93,count=2,peak=None,supporting=pair,extension='amide_NH2',
                          contacts=[(b['label'],round(b['distance'],4)) for b in bonds[k]])
            del skipped[k]
    def peak_ids(p):
        return [v['id'] for v in p['supporting']+([p['peak']] if p['peak'] else [])]
    sources=[q for p in plans.values() for q in peak_ids(p)]
    for k,p in list(plans.items()):
        if any(sources.count(q)>1 for q in peak_ids(p)):
            skipped[k]='shared peak'
            del plans[k]
    bridges={k:bonds[k] for k,reason in skipped.items() if el[k]=='C'
             and reason=='short or cross-boundary contact' and inversion_bridge(k,bonds[k])}
    for k in bridges:
        del skipped[k]
    contrast=oxygen_contrast(bonds,metals,el)
    return dict(groups=plans,unassigned=skipped,inversion_bridges=bridges,oxygen_contrast=contrast,
                ring_contrasts=ring_contrasts(bonds,atoms,plans),
                metal_contacts={n:[(m['label'],round(m['distance'],4)) for m in rows]
                                for n,rows in metals.items() if rows})

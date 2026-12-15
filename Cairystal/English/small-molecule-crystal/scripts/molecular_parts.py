"""Reconstruct ordered fragments, accounting for a single inversion bond and site orbits."""
from collections import Counter
from itertools import combinations
import gemmi

from graph_components import components
from riding_evidence import angle, inversion_bridge
from structure_diagnostics import nearest_images
from working_decision import valence, VALENCE


def graph(path,plan):
    """Do not silently drop bonds through symmetry. Unsupported networks remain open."""
    st=gemmi.read_small_structure(str(path))
    ops=st.spacegroup.operations()
    sites={s.label.upper():s for s in st.sites}
    if (len(sites)!=len(st.sites) or any(s.disorder_group or not abs(s.occ-1)<.0001
            or not s.u_iso>0 for s in sites.values())):
        raise ValueError('Require unique ordered sites and full CIF occupancies')
    el={k:s.element.name for k,s in sites.items()}
    if set(el.values())-set(VALENCE)-{'H','Zn','Cu'}:
        raise ValueError('Unsupported elements')
    metal={k for k,s in sites.items() if s.element.is_metal}
    heavy=sorted(k for k in sites if k not in metal and el[k]!='H')
    h=Counter()
    edges={k:{} for k in heavy}
    coord={}
    cc={}
    multiplicity={}
    def find(k,j,cut):
        return nearest_images(st.cell,ops,list(sites[k].fract),list(sites[j].fract),cut)
    for k,s in sites.items():
        m=len(ops)//(1+st.cell.is_special_position(s.fract,.2))
        if k not in metal and m!=len(ops):
            raise ValueError('Special ligand site')
        multiplicity[k]=m
        if k in metal:
            coord[k]=[(j,a) for j in sites for a in find(k,j,2.75)]
    for k in heavy:
        nn=[]
        for j,s in sites.items():
            if j in metal:
                continue
            for hit in find(k,j,1.16 if el[j]=='H' else sites[k].element.covalent_r+s.element.covalent_r+.25):
                if j==k:
                    cc[k]=hit
                elif hit['symmetry']!='x,y,z' or any(hit['translation']):
                    raise ValueError('Additional symmetry contact')
                if el[j]=='H':
                    h[k]+=1
                else:
                    nn.append(dict(hit,label=j,element=el[j]))
                    if k!=j:
                        edges[k][j]=hit['distance']
        if k in cc and (el[k]!='C' or h[k] or not inversion_bridge(k,nn)):
            raise ValueError('Unsupported self contact')
    if len(cc)>1 or h!=Counter(plan['riding_h_counts']) or sum(h.values())!=list(el.values()).count('H'):
        raise ValueError('Check periodic connectivity or H parents')
    return st,sites,el,edges,h,coord,multiplicity,cc


def equivalent(part,peer,edges,el,h,budget=1500):
    """Find an explicit bijection preserving elements, H counts, edges and near bond lengths."""
    def attr(x):
        return el[x],h.get(x,0),tuple(sorted(el[y] for y in edges[x]))
    if len(part)!=len(peer) or Counter(map(attr,part))!=Counter(map(attr,peer)):
        return None
    options={x:[y for y in peer if attr(x)==attr(y)] for x in part}
    def visit(match):
        nonlocal budget
        budget-=1
        if budget<0:
            raise ValueError('Fragment correspondence budget')
        if len(match)==len(part):
            return dict(match)
        x=min((i for i in part if i not in match),
              key=lambda i:(-len(edges[i].keys() & match.keys()),len(options[i]),i))
        for y in options[x]:
            if y in match.values() or any(abs(edges[x].get(i,0)-edges[y].get(j,0))>.075
                                         for i,j in match.items()):
                continue
            hit=visit(dict(match,**{x:y}))
            if hit:
                return hit
    return visit({})


def ring_n(k,el,edges):
    if (el[k]!='N' or len(edges[k])!=2 or
            not all(el[x]=='C' and 1.29<=d<=1.41 for x,d in edges[k].items())):
        return False
    def extend(chain):
        if len(chain)==6:
            return k in edges[chain[-1]]
        return any(extend(chain+[j]) for j,d in edges[chain[-1]].items() if j not in chain
                   and el[j]=='C' and 1.29<=d<=1.46)
    return extend([k])


def terminal(k,el,edges,h):
    if el[k] not in ('C','N') or len(edges[k])!=3 or h.get(k):
        return
    ends=sorted(j for j in edges[k] if el[j]=='O' and len(edges[j])==1 and not h.get(j))
    carbon=[j for j in edges[k] if el[j]=='C']
    if len(ends)!=2 or len(carbon)!=1:
        return
    d1,d2=[edges[k][x] for x in ends]
    if 1.18<=min(d1,d2)<=max(d1,d2)<=1.29 and abs(d1-d2)<=.045:
        return ends,carbon[0]


def zinc_balance(el,edges,h,coord,mult,order):
    """Bounded working hypothesis for isolated tetrahalozincate(II) salts."""
    if not coord or any(el[k]!='Zn' for k in coord):
        return
    bound=Counter()
    for k,contacts in coord.items():
        if len(contacts)!=4:
            return
        for j,hit in contacts:
            if el[j] not in {'Cl','Br'} or not 2.05<hit['distance']<2.64 or edges[j]:
                return
            bound[j]+=mult[k]
        if any(not 92<angle(x[1]['vector_cart'],y[1]['vector_cart'])<127
               for x,y in combinations(contacts,2)):
            return
    if bound!={j:mult[j] for j in edges if el[j] in {'Cl','Br'}}:
        return
    cations=sorted(j for j in edges if j not in bound)
    if (not cations or set(el[j] for j in cations)-{'C','N'} or
            len(components({j:set(edges[j]) for j in cations}))!=1):
        return
    nitrogens=sorted(k for k in cations if el[k]=='N')
    if not all(ring_n(k,el,edges) and h[k] in (0,1) for k in nitrogens):
        return
    occupied=sorted(k for k in nitrogens if h[k])
    required=sum(bound.values())-2*sum(mult[k] for k in coord)
    if required<=0 or required!=len(occupied)*order:
        return
    return dict(hypothesis='Zn(II) and four terminal halides per Zn',metal_multiplicities={k:mult[k] for k in coord},
                cell_negative_charge=-required,ring_sites=nitrogens,donors=occupied,charge_per_cation=len(occupied))


def analyse(path,plan):
    st,sites,el,edges,h,coord,mult,cc=graph(path,plan)
    order=len(st.spacegroup.operations())
    zinc=zinc_balance(el,edges,h,coord,mult,order)
    if coord and not zinc and not all(el[k]=='Cu' for k in coord):
        return dict(status='metal_review')
    parts=components({k:set(v) for k,v in edges.items() if not zinc or el[k] not in {'Cl','Br'}})
    if len(parts)>12:
        return dict(status='many_components')
    nitro=[]
    bridges=[]
    rows=[]
    for part in parts:
        atoms={k:el[k] for k in part}
        parents={k:h[k] for k in part if h[k]}
        bonds=[(k,j,d) for k in part for j,d in edges[k].items() if k<j]
        through=[k for k in part if k in cc]
        if through:
            k=through[0]
            # Account for both halves of one finite dimer without altering the saved ASU.
            if any('~' in j for j in part):
                raise ValueError('Reserved image symbol in labels')
            atoms.update({'~'+j:el[j] for j in part})
            parents.update({'~'+j:h[j] for j in part if h[j]})
            bonds=bonds+[('~'+x,'~'+y,d) for x,y,d in bonds]+[(k,'~'+k,cc[k]['distance'])]
        fixed={}
        net=0
        if zinc:
            net=zinc['charge_per_cation']
            fixed={k:1 for k in zinc['donors']}
        if not through:
            for k in part:
                motif=terminal(k,el,edges,h)
                if not motif:continue
                ends,attached=motif
                if el[k]=='N' and 1.38<=edges[k][attached]<=1.53 and not coord:
                    # One resonance witness only. The O charges are interchangeable.
                    fixed.update({k:1,ends[0]:-1})
                    nitro.append(dict(center=k,oxygens=ends))
                elif el[k]=='C' and coord and not zinc:
                    hits=[[m for m,c in coord.items() for j,x in c if j==o and 1.80<x['distance']<2.35] for o in ends]
                    if all(len(v)==1 for v in hits) and hits[0]!=hits[1]:
                        fixed[ends[0]]=-1
                        net-=1
                        bridges.append(dict(center=k,oxygens=ends,metals=[v[0] for v in hits]))
        val=valence(atoms,parents,bonds,fixed=fixed,total_charge=net)
        formula=Counter(atoms.values())
        formula['H']+=sum(parents.values())
        rows.append(dict(sites=part,formula=dict(formula),assumed_charge=net,
                         inversion_links=through,valence_issue=val['issue'],pi_witness=val.get('one_possible_pi_matching')))
    copper=None
    if coord and not zinc:
        # This is conditional bookkeeping, never a measured oxidation state.
        copper=dict(hypothesis='Cu(II) with bridging carboxylates',bridges=bridges,
                    cell_balance=2*sum(mult[k] for k in coord)+order*sum(t['assumed_charge'] for t in rows))
    matches=[]
    for a,b in combinations(parts,2):
        if any(k in cc for k in a+b):continue
        mapping=equivalent(a,b,edges,el,h)
        if mapping:
            matches.append(mapping)
    closed=not any(t['valence_issue'] for t in rows)
    return dict(status='conditional_metal' if coord else 'closed' if closed else 'review',
                all_fragments_close=closed,components=rows,equivalent_pairs=matches,
                zinc=zinc,copper=copper,nitro=nitro,space_group_order=order,model_modified=False)

"""Compare independent, ordered covalent fragments before selecting a guest hypothesis."""
from collections import Counter
from pathlib import Path

import gemmi

from crystal_runtime import sha
from graph_components import components
from host_copy_review import compare


ORGANIC = {'B','C','N','O','F','SI','P','S','CL','BR','I'}


def single_edge_witnesses(graph, elements, lengths):
    """Find same-sized connected fragments whose role signatures match after dropping one edge."""
    groups=[group for group in components(graph) if len(group)>=8]
    witnesses=[]
    for i,left in enumerate(groups):
        for right in groups[i+1:]:
            if len(left)!=len(right) or len(left)>200:continue
            counts=[sum(len(graph[k]) for k in group)//2 for group in (left,right)]
            if abs(counts[0]-counts[1])!=1:continue
            # A difference in two provisional atom types can also occur in true homologues.
            a=Counter(elements[k] for k in left);b=Counter(elements[k] for k in right)
            if sum((a-b).values())>2:continue
            dense=left if counts[0]>counts[1] else right
            pair={k:set(graph[k]) for k in left+right}
            degrees=sorted(len(graph[k]) for k in (right if dense is left else left))
            edges=sorted((k,j) for k in dense for j in graph[k] if k<j)
            for k,j in edges:
                if sorted(len(graph[n])-int(n in (k,j)) for n in dense)!=degrees:continue
                pair[k].remove(j);pair[j].remove(k)
                hits=compare(pair,elements,lengths,include_agreements=True)
                pair[k].add(j);pair[j].add(k)
                if any(h['atoms_per_component']==len(left) and len(h['components'])==2 for h in hits):
                    witnesses.append(dict(components=[left,right],contact=[k,j],length_A=round(lengths[k,j],3),
                        interpretation='One graph witness. Equivalent contacts may yield the same signature. Verify the bond and its counterpart in the map.'))
                    break
    return witnesses


def inspect_block(block):
    small=gemmi.make_small_structure_from_block(block)
    sites=small.sites
    active={i:s.label for i,s in enumerate(sites) if s.element.name.upper() in ORGANIC
            and .98<=s.occ<=1.02 and not s.disorder_group}
    if len(active)<16:return None
    if len(set(active.values()))!=len(active):return None
    el={label:sites[i].element.name.upper() for i,label in active.items()}
    neighbours=gemmi.NeighborSearch(small,2.55).populate()
    lengths={}
    for i,k in active.items():
        s=sites[i];cart=small.cell.orthogonalize(s.fract)
        for mark in neighbours.find_site_neighbors(s,.90,2.55):
            j=active.get(mark.atom_idx)
            if j is None or j<=k:continue
            d=neighbours.dist(cart,mark.pos)
            if el[k] in {'C','N','O'} and el[j] in {'C','N','O'}:
                if not 1.10<d<1.80:continue
            else:
                radii=s.element.covalent_r+sites[mark.atom_idx].element.covalent_r
                if not .78*radii<d<radii+.20:continue
            key=(k,j);lengths[key]=min(d,lengths.get(key,d))
    findings=[];last_graph=None;concordant=[]
    for cutoff in (1.68,1.80):
        graph={k:set() for k in el}
        for (a,b),distance in lengths.items():
            if distance>=cutoff and {el[a],el[b]}<={'C','N','O'}:continue
            graph[a].add(b);graph[b].add(a)
        if graph==last_graph:continue
        last_graph=graph
        families=compare(graph,el,lengths,include_agreements=True)
        conflicts=[family for family in families if family['discordant_roles']]
        if conflicts:
            return dict(status='review_before_guest',contact_cutoff_CNO_A=cutoff,element_conflicts=conflicts,
                        connectivity_checks=single_edge_witnesses(graph,el,lengths),model_modified=False)
        if families:concordant=families
        if not findings:findings=single_edge_witnesses(graph,el,lengths)
    # A borderline contact can restore both copies at the wider distance cutoff.
    # Only keep a one-contact discrepancy that remains unresolved at that cutoff.
    matched=[set(map(tuple,f['components'])) for f in concordant]
    findings=[f for f in findings if not any(set(map(tuple,f['components']))<=family for family in matched)]
    if findings:
        return dict(status='review_before_guest',element_conflicts=[],connectivity_checks=findings,model_modified=False)
    if concordant:
        return dict(status='consistent_screen',groups=[v['components'] for v in concordant],model_modified=False)
    return None


def host_first(stage,stem='model',review=None,initial=None):
    stage=Path(stage);cif=stage/(stem+'.cif');res=stage/(stem+'.res')
    if not cif.is_file() or not res.is_file():return None
    hashes=(initial or {}).get('source_hashes') or {}
    if initial and 'repeated_host' in initial and hashes.get(cif.name)==sha(cif) and hashes.get(res.name)==sha(res):
        result=initial['repeated_host']
    else:
        try:
            blocks=[b for b in gemmi.cif.read_file(str(cif)) if list(b.find_values('_atom_site_label'))]
            if len(blocks)!=1:return None
            result=inspect_block(blocks[0])
        except (RuntimeError,ValueError,IndexError):
            return None
    if not result or result['status']!='review_before_guest':return result
    cif_hash,res_hash=sha(cif),sha(res)
    result=dict(result,cif_sha256=cif_hash,res_sha256=res_hash,
                  action='Check the proposed corresponding sites against the supplied chemistry, valence, bond lengths and local density. Genuine coformers, protonation or conformation can differ. Resolve the host or document the difference before a guest trial.')
    if review is None and (stage/'host_review.json').is_file():
        from residual_route import read_host_review
        try:
            review,_=read_host_review(stage/'host_review.json')
        except (ValueError,OSError):
            review=None
    note=review.get('repeated_host_basis') if isinstance(review,dict) else None
    if (isinstance(note,str) and note.strip() and review.get('res_sha256')==res_hash
            and review.get('cif_sha256')==cif_hash):
        result.update(status='reviewed_exceptions',basis=note)
    return result

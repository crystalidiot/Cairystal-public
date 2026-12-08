"""Locate C/N/O assignment conflicts in repeated, similarly connected organic fragments."""
from collections import Counter, defaultdict
import gemmi
from graph_components import components


def compare(graph, elements, lengths, *, include_agreements=False):
    groups=[g for g in components(graph) if len(g)>=8]
    if len(groups)<2:return []
    active=[k for group in groups for k in group]
    color={k:len(graph[k]) for k in active}
    for _ in range(len(active)):
        keys={k:(color[k],tuple(sorted(color[n] for n in graph[k]))) for k in active}
        index={v:i for i,v in enumerate(sorted(set(keys.values())))}
        new={k:index[keys[k]] for k in active}
        stable=len(set(new.values()))==len(set(color.values()))
        color=new
        if stable:break
    families=defaultdict(list)
    for group in groups:families[tuple(sorted(color[k] for k in group))].append(group)
    result=[]
    for copies in families.values():
        if len(copies)<2:continue
        conflicts=[]
        for role in sorted({color[k] for k in copies[0]}):
            by_copy=[[k for k in group if color[k]==role] for group in copies]
            mixtures=[dict(Counter(elements[k] for k in sites)) for sites in by_copy]
            if len({tuple(sorted(v.items())) for v in mixtures})<2:continue
            conflicts.append(dict(sites=by_copy,element_counts=mixtures,
                bond_lengths_A={k:sorted(round(lengths[tuple(sorted((k,j)))],3) for j in graph[k])
                                for sites in by_copy for k in sites}))
        if conflicts or include_agreements:
            result.append(dict(atoms_per_component=len(copies[0]),components=copies,discordant_roles=conflicts))
    return result


def inspect(model, omitted):
    active=sorted(k for k in model.heavy-set(omitted) if model.atoms[k]['element'].upper() in {'C','N','O'})
    xyz={k:gemmi.Fractional(*model.at[k]) for k in active}
    images={k:[gemmi.Fractional(*op.apply_to_xyz(model.at[k])) for op in model.ops] for k in active}
    lengths={}
    cell=model.cell
    for idx,k in enumerate(active):
        for j in active[idx+1:]:
            # The input model supplies the space-group operations. Only the shortest
            # periodic contact is used to propose a topology for chemical review.
            d=min(cell.find_nearest_pbc_image(xyz[k],image,0).dist() for image in images[j])
            if 1.10<d<1.80:lengths[(k,j)]=d
    for cutoff in (1.68,1.80):
        graph={k:set() for k in active}
        for (a,b),distance in lengths.items():
            if distance<cutoff:graph[a].add(b);graph[b].add(a)
        comparisons=compare(graph,{k:model.atoms[k]['element'].upper() for k in active},lengths)
        if comparisons:break
    for record in comparisons:
        members=set().union(*record['components'])
        record['long_contacts_to_verify']=[dict(labels=[a,b],length_A=round(d,3)) for (a,b),d in lengths.items()
                                            if a in members and b in members and 1.68<=d<cutoff]
    return dict(candidates=comparisons,contact_screen_A=cutoff,model_modified=False,
        scope='Matching connectivity signatures suggest repeated C/N/O fragments; confirm chemistry, including inequivalent protonation or coformers, with density and geometry.',
        next_action='Review corresponding bond lengths, valence, hydrogen count and current maps; test supported atom-type assignments before interpreting guest signals or releasing the host.')

"""Classify tool applicability from the current model, not chemical identity.

Read-only hints for cluster/coordination/native continuation. A contact graph is
not a bond-order graph. This module never authorizes masking or changes atoms.
"""
import argparse
import json
from pathlib import Path
import gemmi

def known_structure_route(atoms, known, source_directory=None):
    """Select an optional 2D-assisted route without classifying a material as MOF.

    Counts are used only within an explicitly declared scope. A supplied molecule
    is not automatically the entire asymmetric unit, and a route is not acceptance.
    """
    from hydrogen_plan import parse_graph
    from crystal_runtime import sha
    result={'owner':'assistant','material_class_gate':False,'automatic_model_edit':False,
            'scientific_acceptance':False,'reference':'references/known-structure-routing.md'}
    if known.get('connectivity_reviewed') is not True:
        return dict(result,route='review_2d_connectivity',reason='Resolve image/OCR connectivity and charge uncertainty before using a chemical template.')
    if not known.get('source'):raise ValueError('Known structure source required')
    graph=known.get('graph');byid,adj=parse_graph(graph)
    scope=known.get('scope')
    if scope not in {'whole_asymmetric_unit','selected_fragment'}:
        raise ValueError('Declare graph scope; a molecular drawing is not automatically the whole asymmetric unit')
    heavy={a['label'].upper():a for a in atoms if a['element'].upper() not in {'H','D'}}
    if scope=='selected_fragment':
        labels=known.get('model_labels',[])
        if not labels or len(set(x.upper() for x in labels))!=len(labels):raise ValueError('Unique current model_labels required for selected fragment')
        selected={x.upper() for x in labels}
        if not selected<=set(heavy):raise ValueError('Unknown selected model label')
    else:
        if known.get('model_labels'):raise ValueError('whole_asymmetric_unit must not silently use a subset')
        selected=set(heavy)
    delta=len(byid)-len(selected)
    result.update(scope=scope,source=known['source'],expected_heavy_sites=len(byid),current_selected_sites=len(selected),
                  model_labels=sorted(selected),missing_site_difference=delta)
    if delta==0:
        route='match' if scope=='whole_asymmetric_unit' else 'native_component_assignment'
        return dict(result,route=route,fragment_search_needed=False,
                    reason='Compare connectivity and element assignment first; equal site counts do not prove a complete or correct structure.')
    if delta<0:
        return dict(result,route='review_composition_or_disorder',fragment_search_needed=False,
                    reason='Current scoped sites exceed the supplied graph: review solvent, disorder and drawing scope; do not delete sites to match a drawing.')
    fragment=known.get('fragment_file')
    if not fragment:
        return dict(result,route='prepare_rigid_fragment',fragment_search_needed=True,
                    reason='Prepare independent plausible rigid geometry and trustworthy current anchors; image pixels do not contain crystal coordinates.')
    p=Path(fragment)
    if not p.is_absolute():
        if source_directory is None:raise ValueError('Relative fragment path requires known-structure file directory')
        p=Path(source_directory)/p
    spec=json.loads(p.read_text('utf-8-sig'))
    template={a['id']:a['element'].upper() for a in spec.get('atoms',[])}
    if len(template)!=len(spec.get('atoms',[])) or not set(template)<=set(byid):raise ValueError('Template IDs must correspond to supplied graph IDs')
    if any(e!=byid[k]['element'].upper() for k,e in template.items()):raise ValueError('Template elements conflict with supplied graph')
    if not str(spec.get('provenance','')).strip() or spec.get('schema')!=1:raise ValueError('Independent template provenance required')
    anchors=spec.get('anchors',[])
    if len(anchors)<2:
        return dict(result,route='prepare_fragment_anchors',fragment_search_needed=True,reason='At least two trustworthy correspondences are required by local fragment-place; continue native modeling if unavailable.')
    if any(a['id'] not in template or a['model'].upper() not in selected for a in anchors):raise ValueError('Template anchors must refer to current selected sites')
    result.update(route='fragment-place',fragment_search_needed=True,fragment_file=str(p.resolve()),fragment_sha256=sha(p),
                  reason='Known incomplete rigid fragment with explicit anchors; applicable to ordinary molecules, coordination compounds, clusters and MOFs alike.',
                  next_step='Run fragment-place in a new directory on current paired case.res/cif/hkl, then review native candidates and continue normal refinement/AB/official/bilingual delivery.')
    return result

def contact_blocks(adjacency):
    """Biconnected blocks keep a cage hint out of singly attached substituents."""
    order={};low={};edges=[];blocks=[]
    def visit(v,parent=None):
        order[v]=low[v]=len(order)
        for w in sorted(adjacency[v]):
            if w not in order:
                edges.append((v,w));visit(w,v);low[v]=min(low[v],low[w])
                if low[w]>=order[v]:
                    block=set()
                    while edges:
                        edge=edges.pop();block.update(edge)
                        if edge==(v,w):break
                    blocks.append(block)
            elif w!=parent and order[w]<order[v]:
                edges.append((v,w));low[v]=min(low[v],order[w])
    for v in sorted(adjacency):
        if v not in order:visit(v)
    return blocks

def close_contacts(atom):
    return [n for n in atom.get('neighbors',[]) if n.get('part_compatible') is True
            and n.get('within_covalent_radius_screen') is True
            and n.get('element') not in ('H','D')]

def classify(packet, allowed):
    atoms=packet.get('all_atoms',[]);by={a['label']:a for a in atoms}
    elements={a['element'] for a in atoms};allowed=set(allowed)
    regions={a['label']:a for a in packet.get('regions',[])}
    metals=sorted(a['label'] for a in atoms if gemmi.Element(a['element']).is_metal)
    boron=sorted(a['label'] for a in atoms if a['element']=='B')
    # A cyclic, B-rich B/C contact component is a routing hint. It does not
    # assign a closo/nido identity, vertex count, charges or cage B/C positions.
    adjacency={a['label']:set() for a in atoms if a['element'] in {'B','C'}}
    for label,row in regions.items():
        if label not in adjacency:continue
        for n in close_contacts(row):
            other=n['label']
            if other in adjacency and other!=label:
                adjacency[label].add(other);adjacency[other].add(label)
    components=[]
    for group in contact_blocks(adjacency):
        nb=sum(by[x]['element']=='B' for x in group);edges=sum(len(adjacency[x]&group) for x in group)//2
        if len(group)>=4 and nb>=2 and edges>=len(group):
            components.append({'atoms':sorted(group),'B_sites':nb,'contact_edges':edges,
                               'classification':'possible_multicenter_B_C_fragment','chemical_identity_confirmed':False})
    cage_sites=sorted({x for c in components for x in c['atoms']})
    coordination_sites=sorted(label for label,row in regions.items()
                              if any(gemmi.Element(n['element']).is_metal for n in close_contacts(row)))
    missing_b='B' in allowed and 'B' not in elements
    special=bool(metals or boron or missing_b)
    return {'schema':1,'owner':'assistant','route':'native_candidate_comparison' if special else 'graph_or_native_candidate_comparison',
            'graph_required_to_continue':False,'metal_sites':metals,'coordination_sites':coordination_sites,
            'residual_density_screen':packet.get('residual_density_screen'),
            'known_structure_assistance':{'tool':'fragment-place','material_class_gate':False,
                'condition':'Known rigid fragment is incomplete and current trustworthy anchors are available; otherwise prefer graph/element comparison or native modeling.',
                'reference':'references/known-structure-routing.md'},
            'boron_sites':boron,'possible_cage_components':components,'possible_cage_sites':cage_sites,
            'allowed_B_absent_from_model':missing_b,
            'ordinary_organic_valence_not_applicable_to':cage_sites,
            'automatic_B_C_assignment':False,'automatic_H_generation_for_cage':False,
            'automatic_model_edit':False,'scientific_acceptance':False,
            'tools':['stage','diagnose','occupancy','complete'],
            'reference':'references/adaptive-science.md',
            'next_actions':[
                'Check the current scattering types against all allowed elements; a missing allowed element is a hypothesis to investigate, not proof it must be present.',
                'Use current full fragments, symmetry, signed density and ADP to compare supported identities. B/C cage contacts are not ordinary carbon valence counts.',
                'Keep a baseline and prepare an explicit native INS in a new directory when graph/H templates do not apply; stage runs SHELXL without requiring a complete organic graph.',
                'Use complete with a current-model review after choosing a candidate. It retains refinement, local AB, authorized exact-CIF IUCr and bilingual Word.',
                'If the host is supported and separate diffuse solvent remains difficult, assess SQUEEZE in parallel; reuse existing case authorization or ask once. Zero AB is not a prerequisite.'],
            'solvent_branch':{'tool':'squeeze','requires_zero_AB':False,'automatic_masking':False,
                'eligibility':'Current host/mask separation, charge/composition, low-order data and evidence review; never infer missing cage atoms are solvent from Q peaks alone.'},
            'limits':['Contact-component thresholds route work; they do not recognize a compound or validate a cage.',
                      'B/C, disorder, solvent identity and hydrogen chemistry remain current-data decisions.']}

def handoff_routes(root, category, first_models):
    """Concrete fallback from the existing coordinator's current model checkpoint."""
    if category not in {'chemical_graph_required','scientific_decision','initial_model_review_unavailable','whole_orientation_review'}:
        return None
    root=Path(root)
    result={'owner':'assistant','script_limitation_is_not_structure_failure':True,
            'complete_organic_graph_is_optional':True,'reference':'references/adaptive-science.md','candidates':[],
            'return_to_coordinator':{'tool':'autorun','arguments':['continue-native','--run',str(root),
                '--candidate','SELECTED_CURRENT_CANDIDATE','--review','CURRENT_MODEL_REVIEW.json','--name','UNIQUE_BRANCH_NAME'],
                'placeholders_require_preparation':True,'reuses_current_specimen_and_consent':True,'replays_solution_or_graph':False}}
    for entry in first_models or []:
        model=entry.get('model')
        if not model:continue
        p=Path(model);folder=p.parent
        result['candidates'].append({'stage':entry.get('stage'),'model':model,
            'strategy':entry.get('model_strategy'),
            'trial':{'tool':'stage','arguments':['--executable','SHELXL_FROM_PROFILE','--ins','NEW_CURRENT_CANDIDATE.ins','--hkl',str(folder/'model.hkl'),'--output','NEW_TRIAL_DIRECTORY','--reason','CURRENT_EVIDENCE_BASIS'],
                     'placeholders_require_preparation':True},
            'finish':{'tool':'complete','arguments':['--input','SELECTED_CURRENT_TRIAL','--profile',str(root/'inputs/profile.json'),'--review','CURRENT_MODEL_REVIEW.json','--output','NEW_COMPLETION_DIRECTORY'],
                      'profile_lookup':'Use the coordinator options.profile binding; do not assume this illustrative profile path exists.',
                      'upload_authorization_added':False,'placeholders_require_preparation':True}})
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory',required=True,type=Path);p.add_argument('--stem',default='model')
    p.add_argument('--elements',nargs='+',required=True);p.add_argument('--output',required=True,type=Path)
    p.add_argument('--known-structure',type=Path,help='Optional reviewed 2D graph/scope and independently prepared fragment file')
    p.add_argument('--host-review',type=Path,help='Current host evidence: basis, host_supported and res_sha256; see references/residual-route.md')
    p.add_argument('--compare',action='store_true',help='Run the supported preserved-control comparison')
    p.add_argument('--profile',type=Path)
    p.add_argument('--brief',action='store_true',help='Print the decision and key observations; keep the full record at --output.')
    a=p.parse_args()
    if a.compare and not (a.profile and a.host_review):p.error('--compare requires --profile and --host-review')
    from initial_model_review import review
    if a.output.exists():p.error('Choose a new output file')
    inspected=review(a.directory,a.stem,a.elements)
    result=inspected['model_strategy']
    from residual_route import decide,compare,brief_decision,read_host_review
    host,source=read_host_review(a.host_review)
    if a.host_review and host.get('res_sha256')!=inspected['source_hashes'][a.stem+'.res']:
        p.error('Host review does not match current RES')
    decision=decide(result['residual_density_screen'],host)
    if decision['route'] in {'inspect_guest_density','squeeze_comparison'}:
        from repeated_host import host_first
        repeats=host_first(a.directory,a.stem,host,inspected)
        if repeats and repeats['status']=='review_before_guest':
            decision.update(route='review_repeated_host',next=repeats['action'],repeated_host=repeats)
    decision['source_hashes']=inspected['source_hashes']
    decision['host_review_source']=source
    result['density_decision']=decision
    if a.compare:
        decision['trial']=compare(a.directory,a.stem,decision,host,a.host_review,a.profile,a.output.with_suffix('.trial'))
    if a.known_structure:
        from structure_diagnostics import res_records,digest
        spec=json.loads(a.known_structure.read_text('utf-8-sig'))
        result['known_structure_route']=known_structure_route(res_records(a.directory/(a.stem+'.res'))['atoms'],spec,a.known_structure.parent)
        result['known_structure_source_sha256']=digest(a.known_structure)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n','utf-8')
    if a.brief:
        summary=brief_decision(decision)
        summary['record']=str(a.output)
        if a.known_structure:
            summary['known_structure_route']=result['known_structure_route']['route']
        print(json.dumps(summary,ensure_ascii=False,separators=(',',':')))
    else:
        print(json.dumps(result,ensure_ascii=False))
    return 0

if __name__=='__main__':raise SystemExit(main())

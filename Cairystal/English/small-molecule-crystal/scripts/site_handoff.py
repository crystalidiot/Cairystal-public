"""Recognize unresolved special-site fragments in initial solutions without guessing the guest identity."""
from pathlib import Path


def inspect(root, candidates, profile):
    from crystal_pipeline import bootstrap, read
    folder=root/'pipeline'
    if not (folder/'runtime_profile.json').is_file():
        return []
    bootstrap(read(folder/'runtime_profile.json'))
    from guest_paths import WorkingModel,image_near
    from site_fragment_fit import site_rotations
    proposals=[]
    for item in candidates:
        stage=item['stage']
        directory=folder/'session/stages'/stage
        if item.get('hydrogen_sites') != 0 or (item.get('metrics',{}).get('R1_observed') or 0)<.08 or not (directory/'model.cif').is_file():
            continue
        try:
            m=WorkingModel(directory,'model')
        except (ValueError,KeyError):
            continue
        heavy_host=[k for k in m.heavy if m.atoms[k]['element'].upper() in {'MN','FE','CO','NI','CU','ZN','CD','HG','PB','IN','SN','AG','ZR','TI','IR','PT','PD','RU'}]
        if not heavy_host:
            halogens=[k for k in m.heavy if m.atoms[k]['element'].upper() in {'CL','BR'}]
            if len(halogens)<2:continue
            def separation(a,b):
                return min(m.length(m.at[a],image_near(m.cell,m.at[a],op.apply_to_xyz(m.at[b]))) for op in m.ops)
            sites=[]
            for k in sorted(m.heavy):
                if m.atoms[k]['element'].upper()!='C':continue
                bonded=[h for h in halogens if 1.58<separation(k,h)<2.10]
                if len(bonded) not in (2,3):continue
                neighbors=sorted((round(d,3),v) for v in m.heavy-{k} if (d:=separation(k,v))<2.14)
                if len(neighbors)==3 and all(d>1.55 for d,v in neighbors):
                    sites.append(dict(center=k,nearby_sites=neighbors))
            if sites:proposals.append(dict(route='haloform_graph_review',stage=stage,space_group=item.get('space_group'),
                possible_sites=sites,model_modified=False,next_actions=['Verify the isolated guest and the identity of its third scatterer with a guest-omit map.',
                'If CHCl3 or CHBr3 is chemically supported, compare identities and occupancies in the same host. Fit a second orientation to residual density after the major one.',
                'When the host itself is unstable, a fixed-host comparison only supports local guest placement. Release the host for a complete refinement.'],
                initial_map_tool=['run','density-disorder','--','site-map','--baseline',str(directory),'--stem','model',
                                  '--profile',str(profile),'--recipe','GUEST_RECIPE.json','--output',str(root/('guest_map_'+stage))],
                secondary_tool='density-disorder -- haloform-secondary; use a paired, partially occupied single-orientation CHX3 baseline.'))
            continue
        potential=[]
        for k in sorted(m.heavy):
            if m.atoms[k]['element'].upper() not in {'C','N','O'}:continue
            order=len(site_rotations(m.cell,m.ops,m.at[k],.001))
            if order not in (2,4,8):continue
            dist=min(m.length(m.at[k],image_near(m.cell,m.at[k],op.apply_to_xyz(m.at[h]))) for h in heavy_host for op in m.ops)
            if dist>3.3:
                potential.append(dict(label=k,site_order=order,nearest_metal_A=round(dist,3)))
        if not potential:continue
        proposals.append(dict(stage=stage,space_group=item.get('space_group'),possible_sites=potential,
            next_actions=['Inspect the guest-omit map. A partial light-atom label is a putative anchor; confirm it and the set to replace.',
                          'Check the charge of the host and possible guest graphs. Halogens may be covalently bonded to an organic guest as well as coordinated to a metal.',
                          'Compare special-site multiplicities, full/shared and off-site positions, alternative arm orientations and restraint sensitivity.',
                          'If extra rotations are supported but contradict the measured cell, compare systematic absences and indexing. Retain both hypotheses pending raw frames.'],
            tool=['run','density-disorder','--','site-fragment','--baseline',str(directory),'--stem','model',
                  '--recipe','USER_REVIEWED_FRAGMENT.json','--profile',str(profile),'--output',str(root/('guest_'+stage))],
            required_recipe=['centers','remove','site_basis','chemical_basis','template','z'],
            supported_native_scope='One or two full special-site centers, each bearing a nine-heavy-atom four-arm ammonium graph; use native comparison for other graphs.',
            model_modified=False))
    return proposals

"""Chemical reporting checks before freezing/uploading, without changing the model."""
from pathlib import Path
import re
import gemmi
from crystal_runtime import sha

def normalize_sg_name(name):
    """Normalize SHELXT screw-axis parentheses only; do not infer/change setting."""
    return name.replace('(', '').replace(')', '')

def misplaced_density_note(block):
    """Recognise composition-only prose, without treating an unfamiliar measurement as an error."""
    token = block.find_value('_exptl_crystal_density_method')
    if not token:
        return None
    note = gemmi.cif.as_string(token).strip()
    parts = re.split(r'\s*[;,]\s*', note.casefold().strip(' .'))
    if not all(re.fullmatch(r'(?:host[ -]only(?: formula)?|host formula only|(?:masked|disordered|squeezed) solvent excluded)', part) for part in parts):
        return None
    return note

def move_density_note(block):
    note = misplaced_density_note(block)
    if note is None:
        return None
    if block.find_value('_exptl_crystal_density_meas') not in (None, '?', '.'):
        raise ValueError('Measured density is present: verify the experimental method from the specimen record before freezing.')
    tag = '_refine_special_details'
    details = gemmi.cif.as_string(block.find_value(tag) or '?').strip()
    if note.casefold() not in details.casefold():
        details = (details + '\nCalculated density: ' + note + '.').strip()
        block.set_pair(tag, gemmi.cif.quote(details))
    block.set_pair('_exptl_crystal_density_method', '?')
    return {'original_method_text': note, 'retained_in': tag, 'measured_density_unchanged': True}

def review_contacts(path):
    path=Path(path);before=sha(path);doc=gemmi.cif.read_file(str(path));b=doc.sole_block()
    density_note=move_density_note(b)
    atom_types={r[0]:r[1].upper() for r in b.find(['_atom_site_label','_atom_site_type_symbol'])}
    oxy_neighbors={k:set() for k,v in atom_types.items() if v=='CL'}
    for row in b.find(['_geom_bond_atom_site_label_1','_geom_bond_atom_site_label_2','_geom_bond_distance']):
        for c,o in [(row[0],row[1]),(row[1],row[0])]:
            if c in oxy_neighbors and atom_types.get(o)=='O' and 1.2<gemmi.cif.as_number(row[2])<1.7:oxy_neighbors[c].add(o)
    excluded={c for c,neighbors in oxy_neighbors.items() if len(neighbors)==4}
    loop=b.find_loop('_geom_hbond_atom_site_label_A').get_loop();removed=[];retained=0
    if loop:
        tags=list(loop.tags);width=len(tags);index=tags.index('_geom_hbond_atom_site_label_A')
        rows=[list(loop.values[i:i+width]) for i in range(0,len(loop.values),width)]
        removed=[r for r in rows if r[index] in excluded];kept=[r for r in rows if r[index] not in excluded];retained=len(kept)
        if removed:
            if kept:loop.set_all_values(list(map(list,zip(*kept))))
            else:b.find_loop('_geom_hbond_atom_site_label_A').erase()
    if removed or density_note:
        doc.write_file(str(path))
    return {'before_sha256':before,'after_sha256':sha(path),'density_method_correction':density_note,'excluded_central_ClO4_acceptors':sorted(excluded),'removed_reporting_rows':removed,'retained_rows':retained,'scope':'Reporting metadata and contacts. Central Cl with four short O bonds is not a conventional hydrogen-bond acceptor. Free halides are not excluded. All atom/ADP/reflection and embedded native records preserved.'}

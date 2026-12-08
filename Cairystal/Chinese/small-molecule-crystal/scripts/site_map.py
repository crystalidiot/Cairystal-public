"""Map-supported placement of a supplied isolated molecule. Outputs seeds, not a refined model."""
from pathlib import Path
import shutil
import numpy as np

from crystal_runtime import paired_bundle, sha, write_json
from guest_paths import WorkingModel, native, edited_text
from chain_scope import density_grid
from site_fragment_fit import site_rotations, fit


def omit_rows(m,omit):
    # AFIX 3 permits manually positioned riding H. The common-fragment editor
    # normally recognizes only conventional idealized HFIX groups.
    # Associate explicit H only when the preceding parent and PART/RESI agree.
    parent=None
    for atom in m.parsed['atoms']:
        if atom['element'].upper()!='H':
            parent=atom
            continue
        if parent is None or parent['label'].upper() not in omit:continue
        key=parent['label'].upper()
        if atom in m.h[key]:continue
        if atom['afix']==3 and (atom['part'],atom['residue'])==(parent['part'],parent['residue']):
            m.h[key].append(atom)
        else:raise ValueError('Unresolved H attachment at '+key+'; identify it before making the guest-omit map.')
    return edited_text(m,remove=omit)


def run(base,stem,out,tools,sheet):
    anchors=[v.upper() for v in sheet['centers']]
    omit=[v.upper() for v in sheet['remove']]
    if not anchors or not set(anchors)<=set(omit) or not sheet.get('chemical_basis') or not sheet.get('site_basis'):
        raise ValueError('Identify candidate centers, map omissions and their basis.')
    fragment=sheet['template']
    if not fragment.get('conformers'):
        raise ValueError('A coordinate-free chemical graph must be converted to isolated conformers first.')
    base=Path(base);out=Path(out);audit=paired_bundle(base,stem)
    m=WorkingModel(base,stem)
    if not set(omit)<=m.heavy:
        raise ValueError('Restrict the omit set to known guest sites.')
    rotations={a:site_rotations(m.cell,m.ops,m.at[a],.001) for a in anchors}
    if fragment.get('specified_chirality') and any(np.linalg.det(r)<0 for ops in rotations.values() for r in ops):
        raise ValueError('Check enantiomer identity: this site generates an opposite hand.')
    rows=omit_rows(m,omit)
    out.mkdir(parents=True,exist_ok=False);source=out/'source';source.mkdir()
    shutil.copyfile(audit['files']['hkl'],source/'case.hkl')
    native(source,out/'omit_map',rows,tools,0,map_only=True)
    grid=density_grid(out/'omit_map/case.fcf')
    poses={k:fit(grid,m.cart@m.at[k],rotations[k],fragment['conformers'],fragment['el']) for k in anchors}
    report=dict(status='map_starts_only' if all(poses.values()) else 'local_density_unresolved',
                centers=anchors,removed=omit,chemical_basis=sheet['chemical_basis'],
                site_basis=sheet['site_basis'],poses=poses,frame='Cartesian angstroms in the input cell setting',
                source_sha256=audit['source_sha256'],model_adopted=False)
    if any(sha(v)!=audit['source_sha256'][e] for e,v in audit['files'].items()):
        raise ValueError('Baseline changed during map fitting.')
    write_json(out/'result.json',report)
    return report

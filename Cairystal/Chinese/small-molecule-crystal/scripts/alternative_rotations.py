"""A diffraction control for apparently monoclinic models in a higher-metric lattice."""
import math
import statistics
from pathlib import Path

import gemmi
from measured_seed import read_general, test_rotation


def evidence(intake):
    meta = intake.get('metadata', {})
    declaration = meta.get('bravais', '').casefold().split()
    if declaration not in (['monoclinic(b-unique)', 'p'], ['monoclinic(b-unique)', 'c']):
        return None
    cell = gemmi.UnitCell(*meta['cell'])
    centring = declaration[-1].upper()
    group = gemmi.find_lattice_symmetry(cell, centring, 0.6)
    extra = [op for op in group.sym_ops if op.det_rot()>0 and op.triplet() not in ('x,y,z','-x,y,-z')]
    if not extra:
        return None
    source = intake['inputs']['hkl']
    data, digest = read_general(Path(source['path']))
    if digest != source['sha256']:
        return {'status':'input_changed','expected_sha256':source['sha256'],'read_sha256':digest}
    rejected = [idx for idx,(value,sigma) in data.items() if centring=='C' and (idx[0]+idx[1])%2 and value>5*sigma]
    # Fractional matrices in a C setting act on the integral centred sublattice.
    if centring=='C':
        data = {idx:value for idx,value in data.items() if (idx[0]+idx[1])%2==0}
    results = []
    for op in extra:
        row = test_rotation(op,data)
        sigmas = []
        for idx,(a,sa) in data.items():
            mate = tuple(op.apply_to_hkl(idx))
            if idx>=mate or mate not in data:continue
            b,sb = data[mate]
            sigma = math.hypot(sa,sb)
            if a+b>=4*sigma:sigmas.append(abs(a-b)/sigma)
        row['median_abs_dI_over_sigma'] = statistics.median(sigmas) if sigmas else None
        row['pairs_over_3sigma'] = sum(t>3 for t in sigmas)
        results.append(row)
    candidate = any(row['decision']=='supported' for row in results)
    status = 'review_extra_rotations' if candidate and not rejected else 'review_centring' if rejected else 'no_supported_extra_rotation'
    return dict(status=status,hkl_sha256=digest,centring=centring,angular_tolerance_deg=.6,
                strong_forbidden_general_indices=len(rejected),operations=results,
                action='Compare an alternative conventional setting with the current space group, including disorder or twinning when supported. Test absences, atomic multiplicities and the same observations before selecting a model.')

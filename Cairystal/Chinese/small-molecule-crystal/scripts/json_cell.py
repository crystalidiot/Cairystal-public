"""Read experimental cell metadata for a native trial. Never import a structural model."""
import json
import math

import gemmi

CELL_KEYS = ('a', 'b', 'c', 'alpha', 'beta', 'gamma')


def load_record(data, hkl_name, hkl_hash):
    record = json.loads(data.decode('utf-8-sig'))
    reflections = record.get('reflections', {})
    if not isinstance(reflections, dict):
        raise ValueError('Expected reflections object in input.json')
    for name in (record.get('hkl_file'), reflections.get('file')):
        if name is not None and (not isinstance(name, str) or name.casefold() != hkl_name.casefold()):
            raise ValueError('JSON names a different HKL')
    for digest in (record.get('hkl_sha256'), reflections.get('sha256')):
        if digest is not None and (not isinstance(digest, str) or digest.lower() != hkl_hash):
            raise ValueError('JSON reflection hash does not match original HKL')

    def number(v):
        if isinstance(v, bool):
            raise ValueError('Boolean is not a cell or wavelength value')
        x = gemmi.cif.as_number(str(v))
        if not math.isfinite(x):
            raise ValueError('Missing or nonnumeric cell or wavelength')
        return x

    values = record.get('cell')
    if isinstance(values, dict):
        values = [values.get(k) for k in CELL_KEYS]
    if not isinstance(values, list) or len(values) != 6:
        raise ValueError('JSON requires an indexed six-parameter cell')
    cell = [number(v) for v in values]
    fields = record.get('experimental_metadata') or {}
    if not isinstance(fields,dict):
        raise ValueError('Expected experimental_metadata object')
    wavelengths = [number(v) for v in (record.get('wavelength_angstrom'), record.get('wavelength'),
                   fields.get('_diffrn_radiation_wavelength')) if v not in (None,'?','.')]
    if not wavelengths or any(v <= 0 or not math.isclose(v, wavelengths[0], rel_tol=1e-5, abs_tol=1e-7) for v in wavelengths):
        raise ValueError('Missing, nonpositive or conflicting wavelength in angstroms')
    if min(cell[:3]) <= 0 or any(not 0 < v < 180 for v in cell[3:]):
        raise ValueError('Nonphysical JSON cell')
    volume = gemmi.UnitCell(*cell).volume
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError('Nonphysical JSON cell volume')
    result = {'source_kind':'input_json', 'cell':cell, 'wavelength':wavelengths[0],
              'field_provenance':{'cell':'input.json cell','wavelength':'input.json (angstroms)'},
              'warnings':[], 'declared_symmetry':[]}
    if 'cell_su' in record:
        raw = record['cell_su']
        if isinstance(raw, dict):
            raw = [raw.get(k) for k in CELL_KEYS]
        if not isinstance(raw,list) or len(raw)!=6 or any(number(x)<0 for x in raw):
            raise ValueError('Expected six nonnegative cell standard uncertainties')
        result['cell_su'] = [number(x) for x in raw]
    return result


def experimental_fields(record):
    from prepare_validation_metadata import TAGS
    from experiment_metadata_state import validate
    fields={}
    for key,value in (record.get('experimental_metadata') or {}).items():
        if key not in TAGS or value in (None,'?','.',''):continue
        if isinstance(value,bool) or not isinstance(value,(str,int,float)):
            raise ValueError('Expected experimental scalar for '+key)
        fields[key]=gemmi.cif.quote(str(value))
    errors=validate(fields)
    if errors:raise ValueError('Invalid experimental metadata in input.json: '+str(errors))
    return fields


def trial_seed(meta,hkl,measured=None):
    """Use measured rotations in the supplied setting. Separately label ambiguous centring."""
    from measured_seed import read_general, test_rotation, MIN_PAIRS
    data,digest=measured if measured is not None else read_general(hkl)
    strong=[idx for idx,(v,s) in data.items() if v>5*s]
    rules={'A':lambda h,k,l:(k+l)%2,'B':lambda h,k,l:(h+l)%2,'C':lambda h,k,l:(h+k)%2,
           'I':lambda h,k,l:(h+k+l)%2,'F':lambda h,k,l:(h-k)%2 or (k-l)%2}
    violations={name:sum(bool(test(*idx)) for idx in strong) for name,test in rules.items()}
    compatible=[name for name in rules if len(strong)>=MIN_PAIRS and violations[name]==0]
    centring='F' if 'F' in compatible else compatible[0] if len(compatible)==1 else 'P'
    # A strong primitive/triclinic candidate remains possible when coverage is missing.
    lattice={'P':1,'I':2,'F':4,'A':5,'B':6,'C':7}[centring]
    metric=gemmi.find_lattice_symmetry(gemmi.UnitCell(*meta['cell']),centring,0.5)
    ops=[gemmi.Op('x,y,z')]
    evidence=[]
    for op in metric.sym_ops:
        if op.det_rot()<=0 or op.triplet()=='x,y,z':
            continue
        score=test_rotation(op,data)
        evidence.append(score)
        if score['decision']=='supported':ops.append(op)
    group=gemmi.GroupOps(ops)
    group.add_missing_elements()
    closed=len(group)==len(ops)
    inferred=[]
    if not closed and centring=='F' and len(group)==24 and len(ops)>12:
        # On partially merged data a product may lack direct mates. A tested
        # contradiction or a borderline correlation must not be filled by closure.
        direct={op.triplet() for op in ops}
        implied={op.triplet() for op in group.sym_ops}-direct
        sparse={r['rotation'] for r in evidence if r['decision']=='inconclusive' and r['pairs']<MIN_PAIRS}
        parity={tuple(i%2 for i in idx) for idx in strong}
        if implied<=sparse and {(0,0,0),(1,1,1)}<=parity:
            from audit_occupancy import check_cell_metric
            try:check_cell_metric(gemmi.UnitCell(*meta['cell']),list(group.sym_ops))
            except ValueError:pass
            else:
                inferred=sorted(implied)
                closed=True
    symmetry=[op.triplet().upper() for op in ops[1:]]+[s.upper() for s in inferred] if closed else []
    meta['laue_screen']={'hkl_sha256':digest,'operations':evidence,'strong_general_indices':len(strong),
                         'centring_violations':violations,'trial_centring':centring,
                         'rotations_closed':closed,'inferred_by_closure':inferred,'passed':closed,'scope':'Search seed only; missing index classes can also arise during reduction.'}
    return lattice,symmetry,f'Indexed cell; {centring} trial centring with {len(symmetry)-len(inferred)} measured and {len(inferred)} closure-derived rotations. Review alternative symmetry after phasing.'

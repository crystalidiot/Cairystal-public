"""Native RESI scopes and auditable CIF identities, without changing atom order."""
import re
from audit_occupancy import CARDS


def scope(tokens):
    if not tokens or tokens == ['0']:
        return 0, ''
    numbers = [int(t) for t in tokens if re.fullmatch(r'\d{1,4}', t)]
    names = [t.upper() for t in tokens if re.fullmatch(r'[A-Za-z][A-Za-z0-9]{0,3}', t)]
    if len(numbers) != 1 or numbers[0] < 1 or len(names) > 1 or len(names) + 1 != len(tokens):
        raise ValueError('Need a unique explicit RESI number (1..9999), with an optional class; aliases require separate mapping')
    return numbers[0], names[0] if names else ''


def identity(label, number):
    return label.upper() + (f'_{number}' if number else '')


def audit_key(atom):
    return identity(atom['label'], scope(atom.get('residue','0').split())[0])


def atom_records(rows):
    number, cls, part, afix = 0, '', 0, 0
    classes, sites = {}, {}
    sfac = next(row[1:] for row in rows if row[0].upper() == 'SFAC')
    for row in rows:
        card = row[0].upper().split('_')[0]
        if card == 'RESI':
            number, cls = scope(row[1:])
            if number in classes and cls and classes[number] and classes[number] != cls:
                raise ValueError(f'Conflicting classes for RESI {number}')
            classes[number] = cls or classes.get(number,'')
        elif card == 'PART':
            part = int(row[1])
        elif card == 'AFIX':
            afix = int(row[1])
        elif card in {'FRAG','FEND'} or row[0].startswith(('+','@')):
            raise ValueError('External/template atom records need expansion before residue mapping')
        elif card not in CARDS and len(row) >= 7:
            try:
                idx=int(row[1])
                xyz=[float(v) for v in row[2:5]]
            except ValueError as exc:
                raise ValueError('Unsupported record in residue model: '+row[0]) from exc
            if not 1<=idx<=len(sfac) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9]{0,3}',row[0]):
                raise ValueError('Invalid residue atom label or SFAC index: '+row[0])
            key=identity(row[0],number)
            if key in sites:raise ValueError('Duplicate residue atom identity: '+key)
            sites[key]=dict(label=row[0].upper(),number=number,element=sfac[idx-1].upper(),part=part,afix=afix,xyz=xyz,row=row)
    for site in sites.values():site['class']=classes.get(site['number'],'')
    return sites


def names_for_delivery(rows, text):
    sites = atom_records(rows)
    if not sites:raise ValueError('Residue model contains no atoms')
    return dict(schema=1,status='ready',changed=False,native_order_preserved=True,scientific_model_changed=False,
                grouping='Preserve native residue-local names and references; sort exported CIF rows by element and label.',
                mapping={key:key for key in sites},atoms=[{'old':k,'new':k,'element':v['element'],'residue':v['number'],'class':v['class'],'part':v['part']} for k,v in sites.items()],native_input=text)


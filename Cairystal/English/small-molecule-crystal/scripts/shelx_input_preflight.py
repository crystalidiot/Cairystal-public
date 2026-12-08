"""Mechanical SHELX input checks and bounded formatting, no chemical decisions."""
import math
import re
from decimal import Decimal
from audit_occupancy import CARDS


CONTINUABLE = {'SFAC','UNIT','DFIX','DANG','SADI','SAME','SIMU','DELU','RIGU',
               'ISOR','EADP','EXYZ','ANIS','BOND','CONF','HTAB','OMIT','CELL','ZERR','WGHT','HFIX','FVAR','SUMP'}


EXPONENT = re.compile(r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)[eEdD][+-]?\d+')
NUMERIC_CARDS = {'CELL','ZERR','UNIT','TEMP','SIZE','FVAR','WGHT','BASF','TWIN','EXTI',
                 'DFIX','DANG','SADI','SAME','SIMU','DELU','RIGU','ISOR','AFIX','HFIX','PART','OMIT','SUMP'}


def atom_row(row):
    if len(row) < 7 or row[0].upper().split('_')[0] in CARDS or not re.fullmatch(r'[A-Za-z][A-Za-z0-9]{0,3}', row[0]):
        return False
    return re.fullmatch(r'\d+', row[1]) is not None


def native_number(token):
    if not EXPONENT.fullmatch(token):
        return token
    value = Decimal(token.upper().replace('D','E'))
    # Refuse impractically large fixed-point fields before allocating them.
    if abs(value.as_tuple().exponent) > 75 or abs(value.adjusted()) > 75:
        raise ValueError('Numeric field does not fit a SHELX record: '+token)
    return format(value, 'f')


def numeric_line(line):
    body, mark, comment = line.partition('!')
    return re.sub(r'\S+', lambda m: native_number(m[0]), body) + mark + comment


def wrap_expanded_line(original, normalized):
    """Keep a formerly valid physical line readable to SHELX after decimal expansion."""
    body=normalized.rstrip('\r\n')
    if len(body.expandtabs(8))<=80 or len(original.rstrip('\r\n').expandtabs(8))>80 or '!' in body:
        return normalized
    ending=normalized[len(body):]
    pieces=[]
    while len(body.expandtabs(8))>80:
        cuts=[m.start() for m in re.finditer(r'\s+',body)
              if body[:m.start()].strip() and len(body[:m.start()].expandtabs(8))<=74]
        if not cuts:
            raise ValueError('Expanded SHELX numeric field cannot fit on a physical line')
        cut=cuts[-1]
        pieces.append(body[:cut]+' =')
        body='    '+body[cut:].lstrip()
    return (ending or '\n').join([*pieces,body])+ending


def zerr_card(rows):
    cards = [r for r in rows if r[0].upper() == 'ZERR']
    if not cards:
        return None
    if len(cards) != 1 or len(cards[0]) not in (2, 8):
        raise ValueError('Expected one ZERR Z, optionally followed by all six cell uncertainties')
    values = [float(v) for v in cards[0][1:]]
    if not all(math.isfinite(v) and v >= 0 for v in values) or values[0] <= 0:
        raise ValueError('Invalid ZERR value or cell uncertainties')
    return cards[0]


def restore_zerr(text, parent):
    from crystal_runtime import records
    rows = records(text)
    if zerr_card(rows):
        return text
    source = records(parent)
    def setting(block):
        return [(r[0].upper(), ''.join(r[1:]).upper() if r[0].upper()=='SYMM'
                 else tuple(Decimal(v) for v in r[1:])) for r in block
                if r[0].upper() in {'CELL','LATT','SYMM','HKLF'}]
    if setting(rows) != setting(source) or not zerr_card(source):
        raise ValueError('Missing ZERR: need a parent with matching CELL, symmetry and HKLF')
    # Insert before LATT or another following record, including a continued CELL.
    lines=text.splitlines(keepends=True)
    in_cell=False
    for i,line in enumerate(lines):
        body=line.partition('!')[0].strip()
        if not body:continue
        in_cell=in_cell or body.split()[0].upper()=='CELL'
        if in_cell and not body.endswith('='):
            lines.insert(i+1,' '.join(zerr_card(source))+'\n')
            return ''.join(lines)
    raise ValueError('Cannot locate a complete CELL')


def prepare_native_input(text):
    """Mechanical changes on the working INS only, bounded by CELL/HKLF."""
    lines = text.splitlines(keepends=True)
    blocks = []
    start = None
    active = False
    numeric_changes = []
    for i,line in enumerate(lines):
        code = line.partition('!')[0].strip()
        if not active and re.match(r'^CELL\s', code, re.I):
            active = True
        if not active or not code:
            continue
        if start is None:
            start = i
        if code.endswith('='):
            continue
        row = ' '.join(l.partition('!')[0].strip().removesuffix('=') for l in lines[start:i+1]).split()
        card = row[0].upper().split('_')[0]
        is_atom = atom_row(row)
        if is_atom or card in NUMERIC_CARDS:
            for j in range(start,i+1):
                normalized = numeric_line(lines[j])
                if normalized != lines[j]:
                    numeric_changes.append(j+1)
                    lines[j] = wrap_expanded_line(lines[j],normalized)
        blocks.append((start,i+1,row,is_atom))
        start = None
        if card == 'HKLF':
            break

    atoms = [b for b in blocks if b[3]]
    first = atoms[0][0] if atoms else len(lines)
    generators = [b for b in blocks if b[2][0].upper().split('_')[0]=='HFIX']
    late = [b for b in generators if b[0]>first]
    if late:
        labels = [b[2][0].upper() for b in atoms]
        existing_riders = {block[2][0].upper() for block,following in zip(blocks,blocks[1:])
                           if block[3] and following[2][0].upper()=='AFIX' and following[2][1:]!=['0']}
        targets = set()
        scoped = any(b[2][0].startswith(('+','@')) or b[2][0].upper().split('_')[0] in {'RESI','FRAG','FEND'} for b in blocks)
        for _,_,r,_ in generators:
            explicit = [word.upper() for word in r[2:]]
            if (scoped or r[0].upper()!='HFIX' or not re.fullmatch(r'\d+',r[1] if len(r)>1 else '')
                    or not explicit or any(labels.count(v)!=1 for v in explicit)
                    or len(set(explicit))!=len(explicit) or targets.intersection(explicit) or existing_riders.intersection(explicit)):
                raise ValueError('HFIX must precede all atoms; place scoped, overlapping or non-explicit generators in the header with their intended targets')
            targets.update(explicit)
        # A named global generator can precede PART/AFIX without changing the atom blocks.
        dest = min([first]+[a for a,_,r,_ in blocks if r[0].upper() in {'PART','AFIX'}])
        moved = [line for a,b,_,_ in late for line in lines[a:b]]
        for a,b,_,_ in reversed(late):
            del lines[a:b]
        lines[dest:dest] = moved
    # Rewrap only HFIX records. Continuations preserve optional d/U/numeric
    # fields, RESI-qualified instructions and atom-range syntax as a single card.
    fixed = []
    active = False
    hfix_continues=False
    comment_lines={}
    for i,raw in enumerate(lines):
        code = raw.split('!',1)[0].strip().split()
        if not code:continue
        key = code[0].upper().split('_')[0]
        if key == 'CELL':active = True
        if key == 'HKLF':break
        in_hfix=(hfix_continues or key=='HFIX')
        continuation_line=hfix_continues
        if in_hfix and not continuation_line:
            hfix_start=i
        hfix_continues=in_hfix and code[-1]=='='
        if active and in_hfix and len(raw.rstrip('\r\n').expandtabs(8)) > 80:
            body, mark, comment = raw.rstrip('\r\n').partition('!')
            words = body.split()
            continued = words[-1] == '='
            if continued:words.pop()
            pieces = [('    ' if continuation_line else '')+(words.pop(0) if words else '')]
            for word in words:
                if len(word)>72:raise ValueError('Unbreakable HFIX field')
                if len(pieces[-1])+len(word)+1>76:pieces.append('    '+word)
                else:pieces[-1]+=' '+word
            wrapped=' =\n'.join(pieces)+(' =' if continued else '')+'\n'
            if mark:
                comment_lines.setdefault(hfix_start,[]).append('REM '+comment.strip())
            lines[i]=wrapped
            fixed.append(i+1)
    for index, comments in comment_lines.items():
        lines[index]=render_records(comments)+lines[index]
    return ''.join(lines), {'fixed_numeric_lines':numeric_changes,'relocated_hfix_lines':[a+1 for a,_,_,_ in late],'wrapped_hfix_lines':fixed}


def render_records(rows):
    output = []
    for row in rows:
        line = row if isinstance(row, str) else ' '.join(row)
        if '\n' in line or '\r' in line:
            raise ValueError('Each input item must be one SHELX logical record')
        if not line.strip():
            output.append(''); continue
        key = line.split()[0].upper()
        if key.split('_')[0] in NUMERIC_CARDS or atom_row(line.split()):
            line = numeric_line(line)
        comment = key in {'REM', 'TITL'}
        while len(line) > 76:
            cut = line.rfind(' ', 0, 72)
            if cut < 1:
                raise ValueError('Unbreakable SHELX record')
            if comment:
                output.append(line[:cut]); line = 'REM ' + line[cut:].lstrip()
            else:
                atom = False
                parts = line.split()
                if len(parts) >= 7:
                    try:
                        atom = int(parts[1]) > 0
                        list(map(float, parts[2:7]))
                    except ValueError:
                        pass
                if key.split('_')[0] not in CONTINUABLE and not atom:
                    raise ValueError('Long instruction needs an explicit formatting rule: ' + key)
                output.append(line[:cut] + ' ='); line = '    ' + line[cut:].lstrip()
        output.append(line)
    return '\n'.join(output) + '\n'


def validate_native_input(text):
    from crystal_runtime import check_instructions
    active = False
    for index, raw in enumerate(text.splitlines(), 1):
        if len(raw.expandtabs(8)) > 80:
            raise ValueError(f'SHELX physical line {index} exceeds 80 columns; reformat the derived input')
        if re.match(r'^\s*REM\b', raw, re.I) and raw.rstrip().endswith('='):
            raise ValueError(f'REM continuation is unsafe at line {index}; use repeated REM lines')
        if re.match(r'^\s*CELL\b', raw, re.I): active = True
        if active and re.match(r'^\s*HKLF\b', raw, re.I): break
    rows = check_instructions(text)
    zerr_card(rows)
    names = [r[0].upper() for r in rows]
    seen_atom = False
    for row in rows:
        if seen_atom and row[0].upper().split('_')[0]=='HFIX':
            raise ValueError('HFIX must precede all atoms')
        seen_atom |= atom_row(row)
        if (row[0].upper().split('_')[0] in NUMERIC_CARDS or atom_row(row)) and any(EXPONENT.fullmatch(t) for t in row[1:]):
            raise ValueError('Use fixed-point numeric fields in the native SHELX input')
    for key in ['CELL','LATT','UNIT','TEMP','SIZE','WGHT','LIST']:
        if names.count(key) > 1:
            raise ValueError('Duplicate active SHELX instruction: ' + key)
    sfac = [r[1:] for r in rows if r[0].upper() == 'SFAC']
    simple = all(re.fullmatch(r'[A-Za-z]{1,2}', v) for r in sfac for v in r)
    count = sum(map(len, sfac)) if simple else None
    unit = next(r[1:] for r in rows if r[0].upper() == 'UNIT')
    if count is not None and len(unit) != count:
        raise ValueError('UNIT count does not match SFAC order')
    if any(not math.isfinite(float(v)) or float(v) < 0 for v in unit):
        raise ValueError('Invalid UNIT values')
    checked_atoms = 0
    for r in rows:
        if r[0].upper().split('_')[0] in CARDS or len(r) < 7 or not re.fullmatch(r'\d+', r[1]): continue
        values = list(map(float, r[2:7]))
        if not all(map(math.isfinite, values)):
            raise ValueError('Non-finite atom parameters: ' + r[0])
        if count is not None and not 1 <= int(r[1]) <= count:
            raise ValueError('Atom SFAC index out of range: ' + r[0])
        checked_atoms += 1
    return {'status': 'passed', 'sfac_count': count, 'checked_atom_records': checked_atoms,
            'scope': 'Syntax and active controls, not structural correctness'}

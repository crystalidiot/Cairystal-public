"""Propose neutral conjugated C/N/O assignments for a paired orientation comparison."""
import itertools
import numpy as np


def rings(neighbours):
    """Unique short cycles. Only simple disjoint rings qualify for this chemistry shortcut."""
    found = {}
    def extend(path):
        for nxt in neighbours[path[-1]]:
            if nxt == path[0] and len(path) in (5, 6):
                key = frozenset(path)
                found.setdefault(key, tuple(path))
            elif nxt > path[0] and nxt not in path and len(path) < 6:
                extend(path + [nxt])
    for i in range(len(neighbours)):
        extend([i])
    return list(found.values())


def proposals(xyz, edges, initial, allowed):
    """Return bounded hypotheses, or no plan for unfamiliar bonding/protonation."""
    near = [set() for _ in xyz]
    for i, j in edges:
        near[i].add(j)
        near[j].add(i)
    distance = np.linalg.norm(xyz[:, None] - xyz[None, :], axis=-1)
    cycles = rings(near)
    if not cycles or any(set(a) & set(b) for a, b in itertools.combinations(cycles, 2)):
        return []
    for ring in cycles:
        if any(not 1.22 <= distance[i, j] <= 1.57 for i, j in zip(ring, ring[1:] + ring[:1])):
            return []
    ring_atoms = set().union(*cycles)
    symbols = [None] * len(xyz)
    hfix = [0] * len(xyz)
    ambiguous = []
    for i, ns in enumerate(near):
        ds = sorted(distance[i, j] for j in ns)
        if len(ns) == 1:
            j = next(iter(ns))
            if ds[0] < 1.25 and len(near[j]) == 2:
                k = next(iter(near[j] - {i}))
                u, v = xyz[i] - xyz[j], xyz[k] - xyz[j]
                if np.dot(u,v) / (np.linalg.norm(u)*np.linalg.norm(v)) > -.94:
                    return []
                symbols[i], symbols[j] = 'N', 'C'
            elif ds[0] < 1.29 and len(near[j]) == 3:
                symbols[i] = 'O'
            elif 1.39 <= ds[0] <= 1.59 and initial[i] == 'C' and len(near[j]) == 3:
                symbols[i], hfix[i] = 'C', 137
            else:
                return []
        elif len(ns) == 3:
            leaves = [j for j in ns if len(near[j]) == 1 and distance[i, j] > 1.39]
            if len(leaves) == 2 and min(ds) < 1.42 and i not in ring_atoms:
                symbols[i] = 'N'
                ambiguous.append((i, 'C', 13))
            elif i in ring_atoms:
                symbols[i] = 'C'
            else:
                return []
        elif len(ns) == 2:
            if initial[i] == 'O' and i in ring_atoms and all(1.28 < d < 1.54 for d in ds):
                symbols[i] = 'O'
            elif min(ds) < 1.25 and any(len(near[j]) == 1 for j in ns):
                symbols[i] = 'C'
            elif (i in ring_atoms or (ds[0] < 1.39 and ds[1] < 1.56)):
                symbols[i], hfix[i] = 'C', 43
                if initial[i] == 'N' and i in ring_atoms:
                    ambiguous.append((i, 'N', 0))
            else:
                return []
        else:
            return []
    if any(s not in allowed for s in symbols) or 'H' not in allowed or len(ambiguous) > 2:
        return []
    # Donor hydrogens, counterions, fused rings and uncertain valence need a separate assessment.
    result = []
    for flags in itertools.product((False, True), repeat=len(ambiguous)):
        el, mode = symbols.copy(), hfix.copy()
        for use, (idx, alternate, h) in zip(flags, ambiguous):
            if use:
                el[idx], mode[idx] = alternate, h
        if set(el) <= set(allowed):
            result.append(dict(elements=el, hfix=mode, cycles=cycles))
    return result


def apply(rows, groups, plan):
    """Mirror atom types and riding-H decisions. UNIT counts refer to the unsplit molecule."""
    from collections import Counter
    sfac = next(r[1:] for r in rows if r[0].upper() == 'SFAC')
    z = float(next(r[1] for r in rows if r[0].upper() == 'ZERR'))
    el, hfix = plan['elements'], plan['hfix']
    if not z.is_integer() or z < 1:
        raise ValueError('Positive integral formula-unit count required')
    z = int(z)
    names = [[f'{e}{i+1}{suffix}' for i, e in enumerate(el)] for suffix in 'AB']
    old = {label: (j, i) for j, group in enumerate(groups) for i, label in enumerate(group)}
    counts = Counter(el)
    counts['H'] = sum({0: 0, 13: 1, 43: 1, 137: 3}[h] for h in hfix)
    new = []
    for record in rows:
        row = list(record)
        key = row[0].upper()
        if key == 'FVAR':
            for ring in plan['cycles']:
                new.append(['EADP', *[names[1][i] for i in ring]])
            for group in names:
                for mode in (13, 43, 137):
                    labels = [group[i] for i, h in enumerate(hfix) if h == mode]
                    if labels:
                        new.append(['HFIX', str(mode), *labels])
        if key == 'UNIT':
            row = ['UNIT', *[str(z * counts[e.upper()]) for e in sfac]]
        if key in old:
            j, i = old[key]
            row[1] = str([s.upper() for s in sfac].index(el[i]) + 1)
            if j and len(row) == 7:
                row[6] = str(float(np.clip(float(row[6]), .035, .14)))
        new.append([names[old[x][0]][old[x][1]] if x in old else x for x in row])
    return new, names


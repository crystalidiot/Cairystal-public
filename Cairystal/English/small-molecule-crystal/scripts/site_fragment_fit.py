"""Fit coordinate-free chemical hypotheses (isolated conformers) to an omit Fourier map."""
import numpy as np


def site_rotations(cell, ops, center, tolerance=.04):
    from guest_paths import image_near
    cart = np.asarray(cell.orth.mat)
    center = np.asarray(center, dtype=float)
    accepted = []
    for op in ops:
        near = image_near(cell,center,op.apply_to_xyz(center))
        if np.linalg.norm(cart @ (near-center)) <= tolerance:
            accepted.append((cart @ (np.asarray(op.rot)/op.DEN) @ np.linalg.inv(cart)).T)
    return np.array(accepted)


def rotations(axes, angles):
    axes = axes/np.linalg.norm(axes,axis=1)[:,None]
    x,y,z = axes.T
    zero = np.zeros(len(axes))
    cross = np.array([[zero,-z,y],[z,zero,-x],[-y,x,zero]]).transpose(2,0,1)
    outer = axes[:,:,None]*axes[:,None,:]
    return (np.eye(3)[None]*np.cos(angles)[:,None,None]+outer*(1-np.cos(angles))[:,None,None]
            +cross*np.sin(angles)[:,None,None])


def diverse_starts(candidates, values):
    """Greedy selection in score order, with the same per-coordinate RMS cutoff."""
    remaining = np.argsort(-values)
    selected = []
    while len(remaining) and len(selected) < 16:
        best = remaining[0]
        selected.append(best)
        others = remaining[1:]
        mean_squared = np.mean(np.square(candidates[others] - candidates[best]), axis=(1, 2))
        remaining = others[mean_squared >= .11**2]
    return candidates[selected]


def fit(grid, center, stabilizer, conformers, elements, seed=21453):
    """Return map-ranked starts. Neither orientations nor atom occupancies are taken from a model."""
    rng = np.random.default_rng(seed)
    center = np.asarray(center, dtype=float)
    scatterers = {'B':5,'C':6,'N':7,'O':8,'F':9,'P':15,'S':16,'Cl':17,'Br':35}
    if any(s not in scatterers for s in elements):
        raise ValueError('Unsupported fragment scattering element')
    weights = np.array([scatterers[s] for s in elements],dtype=float)/6
    if not len(stabilizer) or not 2 <= len(elements) <= 40:
        raise ValueError('A site stabilizer and 2–40 supported non-H atoms are required')
    from guest_fourier import directions
    probe=directions(256)[:,None,:]*np.linspace(.4,3.4,12)[None,:,None]
    sample=grid.interpolate_position_array(np.ascontiguousarray((probe+center).reshape(-1,3)))
    if not np.isfinite(sample).all() or np.percentile(sample,98)-np.median(sample)<.15:
        return []
    pair_weights = weights[:,None]*weights
    identity_count = sum(np.allclose(r, np.eye(3), atol=1e-12, rtol=0) for r in stabilizer)
    other_operations = [r for r in stabilizer if not np.allclose(r, np.eye(3), atol=1e-12, rtol=0)]
    def score_exact(c, self_overlap):
        # Relative squared norm of a symmetrized, broadened model. Repeated images are
        # legitimate here; a coincident site must not score four times as well by itself.
        denominator = np.full(len(c), self_overlap)
        for r in other_operations:
            distances = c[:,:,None,:] - (c @ r)[:,None,:,:]
            squared = np.einsum('...k,...k->...',distances,distances)
            denominator += (np.exp(-squared/.64) * pair_weights).sum(axis=(1,2))
        positions = np.ascontiguousarray((c+center).reshape(-1,3))
        rho = grid.interpolate_position_array(positions).reshape(len(c),-1)
        return (rho @ weights)/np.sqrt(denominator)
    def scores(c, self_overlap):
        if not other_operations:
            return score_exact(c, self_overlap)
        return np.concatenate([score_exact(c[i:i+96], self_overlap) for i in range(0,len(c),96)])
    results = []
    for index,xyz in enumerate(conformers):
        xyz = np.array(xyz, dtype=float)
        if xyz.shape != (len(elements),3) or not np.isfinite(xyz).all():
            raise ValueError('Invalid conformer coordinates')
        xyz -= np.average(xyz,axis=0,weights=weights)
        # Distances inside a rigid conformer are invariant under translation and rotation.
        internal = xyz[:,None,:] - xyz[None,:,:]
        self_overlap = identity_count * np.sum(np.exp(-np.sum(internal**2, axis=2)/.64) * pair_weights)
        count = 4200
        # Uniform SO(3) from normalized Gaussian quaternions.
        q = rng.normal(size=(count,4));q /= np.linalg.norm(q,axis=1)[:,None]
        rots = rotations(q[:,1:],2*np.arccos(q[:,0]))
        shift = rng.normal(size=(count,3)) * rng.uniform(.05,1.2,size=(count,1))
        starts = xyz @ rots + shift[:,None,:]
        values = scores(starts, self_overlap)
        parents = starts[np.argsort(values)[-18:]]
        for scale in (.46,.26,.14,.075,.04):
            cur = np.repeat(parents,22,axis=0)
            mid = cur.mean(axis=1,keepdims=True)
            rs = rotations(rng.normal(size=(len(cur),3)),rng.normal(0,scale,size=len(cur)))
            cur = (cur-mid)@rs+mid+rng.normal(0,scale*.60,size=(len(cur),1,3))
            cur = np.concatenate([parents,cur])
            values = scores(cur, self_overlap)
            parents = diverse_starts(cur, values)
        for c in parents[:2]:
            results.append(dict(conformer=index,score=float(scores(c[None], self_overlap)[0]),cartesian=(c+center).tolist()))
    return sorted(results,key=lambda row:-row['score'])

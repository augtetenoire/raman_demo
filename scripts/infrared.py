"""Calculated infrared intensities from the Born effective charges and the eigenvectors of the source.
Intensity of a vibration = sum over x, y, z of [ sum over atoms and directions of Z* . e / sqrt(mass) ]^2 (powder average, harmonic)."""
import itertools
import numpy as np
from ase.data import atomic_masses, chemical_symbols
import raman as R

def operations(cell, frac, Z, tol=.02):
    """Rotations (cartesian, column convention) and atom permutations of the space group. Brute force, small cells."""
    g, inv, out = cell @ cell.T, np.linalg.inv(cell), []
    ref = min(set(Z), key=list(Z).count); a0 = np.flatnonzero(Z == ref)
    for w in itertools.product((-1, 0, 1), repeat=9):
        W = np.array(w).reshape(3, 3)
        if abs(W @ g @ W.T - g).max() > 1e-2 or abs(round(np.linalg.det(W))) != 1: continue
        for j in a0:
            q = frac @ W; q = q + frac[j] - q[a0[0]]
            d = q[:, None] - frac[None]; d -= np.round(d); L = np.linalg.norm(d @ cell, axis=2); L[Z[:, None] != Z[None]] = 9
            p = L.argmin(1)
            if L.min(1).max() < tol: out.append(((inv @ W @ cell).T, p))
    return out

def born_all(rec):
    """Tensors of all the atoms, from those of the first atom of each symmetry orbit. Also returns the errors of the checks."""
    Z = np.array(rec['numbers']['__ndarray__'][2]); pos, cell = R.num(rec['positions']), R.num(rec['cell']['array'])
    ops = operations(cell, pos @ np.linalg.inv(cell), Z); n = len(Z)
    first = np.array([min(p[i] for _, p in ops) for i in range(n)]); orbits = sorted(set(first.tolist()))
    rows = [R.num(b).reshape(3, 3) for b in rec['data']['born']]
    assert len(rows) == len(orbits), (len(rows), orbits)
    out, site = np.zeros((n, 3, 3)), 0.
    for b, o in zip(rows, orbits):
        for i in np.flatnonzero(first == o):
            T = np.array([r @ b @ r.T for r, p in ops if p[o] == i]); out[i] = T.mean(0); site = max(site, abs(T - out[i]).max())
    total = out.sum(0)
    return out, dict(orbits=[(chemical_symbols[Z[o]], round(float(np.trace(b)) / 3, 2)) for o, b in zip(orbits, rows)], operations=len(ops), site_error=float(site), sum_rule=float(abs(total).max()))

def intensities(rec, born, transpose=False):
    """One value per vibration, in e^2 per atomic mass unit. The mean charge is removed first (acoustic sum rule)."""
    Z = np.array(rec['numbers']['__ndarray__'][2]); b = born - born.mean(0)
    if transpose: b = b.transpose(0, 2, 1)
    u = np.array(rec['data']['eigenvec'], float).reshape(-1, len(Z), 3) / np.sqrt(atomic_masses[Z])[None, :, None]
    return (np.einsum('iab,mib->ma', b, u) ** 2).sum(1)

"""Structures and vibrations of the calculations that have a measured spectrum (about 1 min).
Output: docs/data/structures/<id>.json (3D view) and docs/data/structures.json (list of the identifiers).
Input: raw/computed/matched.json and docs/data/phases.json (03_build_database.py), and the PBE0 and aromatic archives.
PBEsol: the stored eigenvectors are orthonormal, displacement = e / sqrt(mass).
PBE0: displacements given by the source. Aromatic molecules: no displacement in the source.
Checked for each crystal: the three acoustic modes move all the atoms together."""
import itertools, json, os, sys, zipfile
import numpy as np
from ase import Atoms
from ase.build import make_supercell
from ase.data import atomic_names, atomic_numbers, covalent_radii
from ase.data.colors import jmol_colors
sys.path.insert(0, 'scripts')
import raman as R, sources as Q
OUT = 'docs/data/structures/'; os.makedirs(OUT, exist_ok=True)
CENTER = {'R': [[[1, -1, 0], [0, 1, -1], [1, 1, 1]]], 'I': [[[0, 1, 1], [1, 0, 1], [1, 1, 0]]], 'F': [[[-1, 1, 1], [1, -1, 1], [1, 1, -1]]],
          'C': [[[1, 1, 0], [-1, 1, 0], [0, 0, 1]], [[1, -1, 0], [1, 1, 0], [0, 0, 1]]], 'A': [[[1, 0, 0], [0, 1, 1], [0, -1, 1]], [[1, 0, 0], [0, 1, -1], [0, 1, 1]]]}
IONIC = set('Li Na K Rb Cs Mg Ca Sr Ba Y La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Th Tl Pb'.split())     # drawn without bonds
ANION = set('O F Cl Br I S Se Te N'.split())
phases = {m['id']: m for m in json.load(open('docs/data/phases.json'))['materials']}
M = json.load(open('raw/computed/matched.json'))
ev = lambda x: eval(x, {'None': None}) if isinstance(x, str) else x

def conventional(p, sg_name, number):
    """Conventional cell when the usual transformation gives the expected angles. Otherwise the cell of the source."""
    want = {True: (90, 90, 120)}.get(143 <= number <= 194, (90, 90, 90))
    def good(c): a = c.cell.angles(); return (abs(a - want) < .5).all() if number >= 16 else (abs(a - 90) < .5).sum() >= 2
    if good(p) and sg_name[:1] == 'P': return p, 'Conventional cell'
    for P in CENTER.get(sg_name[:1], []):
        for s in (1, -1):
            c = make_supercell(p, s * np.array(P))
            if np.linalg.det(np.array(c.cell)) > 0 and good(c): return c, 'Conventional cell'
    return p, 'Primitive cell'
def bonded(a, b, d):
    if a in IONIC or b in IONIC: return False
    if a in ANION and b in ANION and not (a == b and a in 'S Se Te N'.split() or {a, b} & {'S', 'Se', 'Te', 'N'} and 'O' in (a, b)): return False
    return .5 < d < 1.18 * (covalent_radii[atomic_numbers[a]] + covalent_radii[atomic_numbers[b]])
def drawn(p, c):
    """Atoms of the cell and of its faces, completed by the atoms bonded to the cations, and the bonds."""
    C, pi, pc = np.array(c.cell), np.linalg.inv(np.array(p.cell)), np.array(p.cell)
    def base(x):
        q = (x - p.positions) @ pi; q -= np.round(q); L = np.linalg.norm(q @ pc, axis=1); assert L.min() < .02; return int(L.argmin())
    s = c.get_scaled_positions(wrap=True); s[abs(s - 1) < 1e-3] = 0; sy = c.get_chemical_symbols()
    img = [(sy[i], (s[i] + t) @ C, s[i] + t) for i in range(len(c)) for t in itertools.product((-1, 0, 1), repeat=3)]
    X = np.array([a[1] for a in img]); inside = [i for i, a in enumerate(img) if (a[2] > -1e-3).all() and (a[2] < 1 + 1e-3).all()]
    near = lambda i: [int(j) for j in np.flatnonzero(np.linalg.norm(X - X[i], axis=1) < 3.4) if j != i and bonded(img[i][0], img[j][0], np.linalg.norm(X[i] - X[j]))]
    nb = {i: near(i) for i in inside}; cat = [i for i in inside if img[i][0] not in ANION]; keep = list(cat)
    for i in cat: keep += [j for j in nb[i] if j not in keep]
    keep += [i for i in inside if i not in keep and not any(img[j][0] not in ANION for j in nb[i])]     # atoms bonded to nothing
    pos = {i: n for n, i in enumerate(keep)}; bonds = {tuple(sorted((pos[i], pos[j]))) for i in keep if i in nb for j in nb[i] if j in pos}
    return [[img[i][0], *np.round(img[i][1], 3).tolist(), base(img[i][1])] for i in keep], sorted(bonds)
US = {'aluminium': 'aluminum', 'caesium': 'cesium'}
def named(e): n = atomic_names[atomic_numbers[e]].lower(); return US.get(n, n)
def look(symbols): return {e: ['#' + ''.join(f'{int(v * 255):02x}' for v in jmol_colors[atomic_numbers[e]]), round(float(covalent_radii[atomic_numbers[e]]), 2), named(e)] for e in dict.fromkeys(symbols)}
def vectors(v): return [np.round(x / np.linalg.norm(x, axis=1).max(), 3).tolist() for x in v]
def save(i, p, modes, extra):
    c, kind = conventional(p, phases[i]['sg_name'], phases[i]['sg']); atoms, bonds = drawn(p, c)
    json.dump({'id': i, 'name': phases[i]['name'], 'method': phases[i]['method'], 'formula': phases[i]['formula'], 'sg_name': phases[i]['sg_name'], 'sg': phases[i]['sg'], 'cell': np.round(np.array(c.cell), 4).tolist(),
               'cell_kind': kind, 'lengths': np.round(c.cell.cellpar(), 3).tolist(), 'atoms': atoms, 'bonds': bonds, 'look': look([a[0] for a in atoms]), 'modes': modes, **extra}, open(f'{OUT}{i}.json', 'w'), separators=(',', ':'), allow_nan=False)
    return kind
def check(i, modes):
    for b in phases[i]['bands']: assert any(abs(q['f'] - b[0]) < .3 and q['raman'] == b[2] for q in modes), ('band without vibration', b)

done, problems = {}, []

for i, r in M['records'].items():
    if i not in phases: continue
    try:
        k, d = r['key_value_pairs'], r['data']
        p = Atoms(numbers=r['numbers']['__ndarray__'][2], positions=R.num(r['positions']), cell=R.num(r['cell']['array']), pbc=True); N, el = len(p), p.get_chemical_symbols()
        f = R.num(k['frequencies_cm']); act = R.num(d['Ramanactive']).astype(int)
        e = np.array(d['eigenvec'], float).reshape(-1, N, 3); u = e / np.sqrt(p.get_masses())[None, :, None]; ac = set(np.argsort(abs(f))[:3].tolist())
        assert all(np.ptp(u[a], axis=0).max() < .02 * abs(u[a]).max() for a in ac), 'acoustic modes'
        modes = []
        groups = list(zip(ev(k['IRlabels']), ev(k['IRbands']))) if k['IRlabels'] and k['IRbands'] else [(None, [j]) for j in np.argsort(f)]
        for l, q in groups:
            q = [j for j in q if j not in ac]
            if not q: continue
            sh = {x: float(sum((e[j][n] ** 2).sum() for j in q for n in range(N) if el[n] == x) / len(q)) for x in dict.fromkeys(el)}
            modes.append({'f': round(float(f[q[0]]), 1), 'label': l, 'raman': int(act[q[0]]), 'share': {x: round(y, 3) for x, y in sh.items()}, 'u': vectors(u[q])})
        assert sum(len(m['u']) for m in modes) == 3 * N - 3, 'number of modes'; check(i, modes)
        done[i] = save(i, p, modes, {})
    except Exception as x: problems.append((i, phases[i]['name'], f'{type(x).__name__} {x}'[:110]))

for r in Q.pbe0(True):
    i = r['id']
    if i not in phases: continue
    try:
        assert 'error' not in r, r.get('error')
        p = Atoms(r['el'], positions=r['pos'], cell=r['cell'], pbc=True); N, U, m = len(p), r['U'], p.get_masses(); L = [q for q in r['modes'] if q['f'] > .05]
        ac = [a for q in r['modes'] if abs(q['f']) <= .05 for a in range(q['first'] - 1, q['last'])]; assert len(ac) == 3 and max(np.ptp(U[a], axis=0).max() for a in ac) < .002, 'acoustic modes'
        unstable = [round(q['f'], 1) for q in r['modes'] if q['f'] < -.05]
        modes = []
        for q in L:
            v = U[q['first'] - 1:q['last']]; w = [(m[:, None] * x ** 2).sum(1) / (m[:, None] * x ** 2).sum() for x in v]
            modes.append({'f': round(q['f'], 1), 'label': q['label'], 'raman': int(q['raman']), 'share': {x: round(float(np.mean([sum(y[n] for n in range(N) if r['el'][n] == x) for y in w])), 3) for x in dict.fromkeys(r['el'])}, 'u': vectors(v)})
        check(i, modes); done[i] = save(i, p, modes, {'unstable': unstable})
    except Exception as x: problems.append((i, phases[i]['name'], f'{type(x).__name__} {x}'[:110]))

z = zipfile.ZipFile(Q.PAH)
for i in [q for q in phases if q.startswith('PAH_')]:
    el, X = Q.pah_xyz(z, i); f, a, b = Q.pah_bands(z, i); X = X - X.mean(0)
    D = np.linalg.norm(X[:, None] - X[None], axis=2); bonds = [[int(q), int(w)] for q in range(len(el)) for w in range(q + 1, len(el)) if bonded(el[q], el[w], D[q, w])]
    modes = [{'f': round(float(f[j]), 1), 'label': None, 'raman': int(a[j] > .002), 'share': None, 'u': None} for j in np.argsort(f)]
    check(i, modes)
    json.dump({'id': i, 'name': phases[i]['name'], 'method': 'B3LYP', 'formula': phases[i]['formula'], 'sg_name': None, 'sg': None, 'cell': None, 'cell_kind': 'Isolated molecule', 'atoms': [[e, *np.round(x, 3).tolist(), n] for n, (e, x) in enumerate(zip(el, X))],
               'bonds': bonds, 'look': look(el), 'modes': modes}, open(f'{OUT}{i}.json', 'w'), separators=(',', ':'), allow_nan=False)
    done[i] = 'molecule'

for f in os.listdir(OUT):
    if f[:-5] not in done: os.remove(OUT + f)                # files of an earlier run of this script
json.dump(sorted(done), open('docs/data/structures.json', 'w'), separators=(',', ':'))
print(len(done), 'structures', {k: list(done.values()).count(k) for k in set(done.values())})
print('problems', len(problems)); [print('  ', q) for q in problems]
print('primitive shown', [(i, phases[i]['name'], phases[i]['sg_name']) for i, k in done.items() if k == 'Primitive cell'])

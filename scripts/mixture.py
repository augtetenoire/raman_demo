"""Probability that a measured band comes from a calculated vibration, without any cut on the distance.
Each measured band has two possible origins: one of the calculated vibrations of the crystal, or something else (impurity, overtone, noise).
  - from vibration j: the position follows a Student law around the predicted position of j
  - something else:   any position of the measured range is equally likely
The parameters are learned on the spectra (maximum likelihood). Each compound counts as the square root of its number of bands."""
import collections, json
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln
D = 'docs/data/'; L = lambda f: json.load(open(D + f)); SAME = 8.; EDGE = 30.
phase = lambda s: (s['formula'], s['sg']) if s['kind'] == 'mineral' and s['formula'] and s['sg'] else s['id']
sample = lambda s: (s['place'], (s['sample'] or '').strip().lower())
CLASS = ['no other sample covers the region', 'most of the other samples do not show the band', 'at least half of the other samples show the band']

def load(method='PBEsol'):
    """One row for each measured band of a spectrum linked to a calculation, up to 60 cm-1 above the highest calculated vibration."""
    S = L('spectra.json')['spectra']; P = {m['id']: m for m in L('phases.json')['materials'] if m['method'] == method}; by = collections.defaultdict(list)
    for s in S: by[phase(s)].append(s)
    rows = []
    for s in S:
        m = next((P[i] for i in s['calculated'] if i in P), None)
        if not m or s['flag'] or s['kind'] != 'mineral': continue
        top = max(b[0] for b in m['bands']) + 60; lo, hi = s['range'][0], min(s['range'][1], top)
        for b in s['bands']:
            if lo <= b[0] <= hi: rows.append(dict(id=s['id'], mat=m, band=b[0], height=b[1], lo=lo, hi=hi, cls=agree(by[phase(s)], s, b[0])))
    return rows, P
def agree(group, s, band):
    seen = collections.defaultdict(bool)
    for o in group:
        if sample(o) == sample(s) or o['flag'] or not o['range'][0] <= band <= o['range'][1]: continue
        seen[sample(o)] |= any(abs(b[0] - band) <= SAME for b in o['bands'])
    return 0 if not seen else 2 if 2 * sum(seen.values()) >= len(seen) else 1

class Bands:
    """Arrays of the rows: predicted positions C, widths S and intensities I of the vibrations of each crystal (one line for each band)."""
    def __init__(s, rows, mats=None):
        mats = mats or [r['mat'] for r in rows]; n = max(len(m['bands']) for m in mats); s.mats = mats
        C = np.full((len(rows), n), np.nan); I = C.copy()
        for k, m in enumerate(mats): C[k, :len(m['bands'])] = [b[0] for b in m['bands']]; I[k, :len(m['bands'])] = [b[1] if b[1] is not None else .05 for b in m['bands']]
        s.raw, s.I = C, I; s.b, s.lo, s.hi = (np.array([r[k] for r in rows], float) for k in ('band', 'lo', 'hi')); s.cls = np.array([r['cls'] for r in rows])
        s.key = np.array([r['mat']['formula'] for r in rows]); c = collections.Counter(s.key); s.w = np.array([c[k] ** -.5 for k in s.key])
        s.ok = (C >= s.lo[:, None] - EDGE) & (C <= s.hi[:, None] + EDGE)
    def take(s, k):
        o = object.__new__(Bands); o.mats = [m for m, q in zip(s.mats, k) if q]
        for a in ('raw', 'I', 'b', 'lo', 'hi', 'cls', 'key', 'w', 'ok'): setattr(o, a, getattr(s, a)[k])
        return o
def parts(B, th, C, S):
    """Density of each vibration (times its prior) and of the other origins. th: 3 log-odds of the classes, log scale, log(nu - 2), power of the intensity."""
    pi = 1 / (1 + np.exp(-th[B.cls])); sc = np.exp(th[3]) * S; nu = 2 + np.exp(th[4]); x = (B.b[:, None] - C) / sc
    t = np.exp(gammaln((nu + 1) / 2) - gammaln(nu / 2)) / np.sqrt(nu * np.pi) / sc * (1 + x * x / nu) ** (-(nu + 1) / 2)
    g = np.where(B.ok, (B.I + .01) ** th[5], 0); tot = g.sum(1, keepdims=True); g = np.divide(g, tot, out=np.zeros_like(g), where=tot > 0)
    return np.where(B.ok, pi[:, None] * g * np.nan_to_num(t), 0), (1 - pi) / (B.hi - B.lo)
def fit(B, C, S, start=(1, 0, 2, 2.5, 1, .3), free=True):
    """With free, the scaling factor of the calculated positions is learned too (last parameter, in %)."""
    i, j = np.nonzero(B.ok); c0, s0, lI, bb, n = C[i, j], S[i, j], np.log(B.I[i, j] + .01), B.b[i], len(B.b); span = B.hi - B.lo        # filled cells only
    def f(q):
        pi = 1 / (1 + np.exp(-q[B.cls])); sc = np.exp(q[3]) * s0; nu = 2 + np.exp(q[4]); x = (bb - (c0 * (1 + q[6] / 100) if free else c0)) / sc; g = np.exp(q[5] * lI)
        t = g * np.exp(gammaln((nu + 1) / 2) - gammaln(nu / 2)) / np.sqrt(nu * np.pi) / sc * (1 + x * x / nu) ** (-(nu + 1) / 2)
        a = np.bincount(i, t, n) / np.maximum(np.bincount(i, g, n), 1e-300); return -(B.w * np.log(pi * a + (1 - pi) / span + 1e-300)).sum() + .05 * (q[:3] ** 2).sum()
    lim = [(-5, 5)] * 3 + [(-3, 4), (-3, 5), (0, 2)] + ([(-3, 8)] if free else [])
    return min((minimize(f, np.array([*start[:3], s, *start[4:], *([1.5] if free else [])]), method='L-BFGS-B', bounds=lim) for s in ((1.5, 2.7) if free else (0., .5))), key=lambda o: o.fun).x
def folds(keys, n, seed):
    u = sorted(set(keys)); p = np.random.default_rng(seed).permutation(len(u)); f = {u[i]: k % n for k, i in enumerate(p)}; return np.array([f[k] for k in keys])

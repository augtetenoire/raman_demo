"""Reliability score of each assignment, from 0 to 5: the probability that the assignment is right, translated into a score (about 10 s).
Output: fields "score", "checks", "probability", "more_probable" and "evidence" in docs/data/assignments.json, and docs/data/reliability.json (numbers of the Method page).
The same rules are written in docs/reliability.js, for the live version of the site. The browser test t_a.py compares the two.

1. Probability that the band comes from this vibration (scripts/mixture.py), from the positions, the calculated intensities and the agreement between samples.
2. The other checks multiply the odds by a weight (WEIGHT below).
3. Score = 5 x probability, rounded to the nearest integer, and 4 at most without a direct test.
No probability, no score (None): the model covers the minerals with a PBEsol calculation only, up to 60 cm-1 above their highest vibration.

The five checks. True: supports the assignment. False: does not support it. None: not available in the database.
  sample       at least half of the other samples that cover the region show the band, within 8 cm-1
  calculation  one calculated vibration only is close enough (tolerance 30 cm-1)
  second       a second functional also gives a vibration there
  handbook     the band is inside the region expected for the chemical group
  direct       direct test, as isotopic labeling (none in the database)
Independent witness = another sample. Spectra of one sample count once. The cited article does not show who made the
measurement: many entries of the Raman Open Database cite an article on the structure of the mineral.
"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[v] = '2'
import re, sys
from multiprocessing import Pool
sys.path.insert(0, 'scripts'); from mixture import *
# WEIGHT: factor on the odds when the check supports the assignment, and when it does not. Outside the handbook: no penalty, because it does not list every vibration
TOL = 30.; WEIGHT = dict(second=[1.5, 1 / 3], handbook=[3, 1], direct=[20, 1]); CHECKS = ('sample', 'calculation', 'second', 'handbook', 'direct')
S = {s['id']: s for s in L('spectra.json')['spectra']}; P = {m['id']: m for m in L('phases.json')['materials']}
books = [l for l in L('literature.json') if l['raman']]
NOT = {'H', 'B', 'F', 'Si', 'P', 'S', 'Cl', 'As', 'Se', 'Br', 'I'}
def ion(f):
    """Carbonate or nitrate: three oxygen atoms for each carbon or nitrogen, and only metals besides."""
    if f == 'Ca H8 N2 O10': return 'nitrate'
    n = {e: float(q or 1) for e, q in re.findall(r'([A-Z][a-z]?)([\d.]*)', f or '')}
    if NOT & set(n) or ('C' in n and 'N' in n): return None
    return 'carbonate' if 'C' in n and abs(n.get('O', 0) - 3 * n['C']) < 1e-6 else 'nitrate' if 'N' in n and n.get('O') == 3 * n['N'] else None
by = collections.defaultdict(list)
for s in S.values(): by[phase(s)].append(s)

def weigh(s, mat, band, tol=TOL):
    seen = collections.defaultdict(bool)
    for o in by[phase(s)]:
        if sample(o) == sample(s) or o['flag'] or not o['range'][0] <= band <= o['range'][1]: continue
        seen[sample(o)] |= any(abs(b[0] - band) <= SAME for b in o['bands'])
    cover, found = len(seen), sum(seen.values()); labs = len({k[0] for k, v in seen.items() if v} | {s['place']}) if found else 1
    rivals = sum(abs(b[0] - band) <= tol for b in mat['bands']); g = ion(s['formula']); book = [l for l in books if l['group'] == g and l['range'][0] <= band <= l['range'][1]]
    other = [P[i] for i in s['calculated'] if P[i]['method'] != mat['method']]; second = None if not other else any(abs(b[0] - band) <= tol for b in other[0]['bands'])
    checks = dict(sample=None if not cover else 2 * found >= cover, calculation=rivals == 1, second=second, handbook=None if g is None else bool(book), direct=None)
    return dict(checks=checks, evidence=dict(samples=[found, cover], laboratories=labs, candidates=rivals, handbook=[l['id'] for l in book]))

def probability(th, s, mat, calc, band, checks):
    """[comes from this crystal, comes from this vibration, the same with the weights of the other checks], and the position of the most probable vibration if it is another one. None outside the field of the model."""
    top = max(b[0] for b in mat['bands']) + 60; lo, hi = s['range'][0], min(s['range'][1], top)
    if mat['method'] != 'PBEsol' or s['kind'] != 'mineral' or not lo <= band <= hi: return None, None
    c = 0 if checks['sample'] is None else 2 if checks['sample'] else 1
    B = Bands([dict(mat=mat, band=band, lo=lo, hi=hi, cls=c)]); a, o = parts(B, th, B.raw * (1 + th[6] / 100), np.ones_like(B.raw)); t = a.sum() + o[0]
    at = [b[0] for b in mat['bands']]; best = at[int(a[0].argmax())]; one = a[0, at.index(calc)] / t; f = np.prod([WEIGHT[k][0 if checks[k] else 1] for k in WEIGHT if checks[k] is not None]); odds = one / (1 - one) * f
    return [float(v) for v in (a.sum() / t, one, odds / (1 + odds))], best if best != calc else None
def translate(p, checks): return None if p is None else min(int(np.floor(5 * p[2] + .5)), 5 if checks['direct'] else 4)

def second_weight(A):
    """How informative is the second functional? Share of the bands with a vibration within the tolerance: in the second calculation of the right crystal, and in those of ten wrong crystals
    with about the same number of vibrations and the same highest one. Each compound counts as the square root of its number of bands. Intervals: bootstrap on the compounds."""
    top = lambda m: max(b[0] for b in m['bands']); pool = [m for m in L('calculated.json')['materials'] if m['method'] == 'PBE0' and m['bands']]; near = lambda m, b: any(abs(q[0] - b) <= TOL for q in m['bands']); rows = collections.defaultdict(list); wrong = {}
    for a in A:
        if not a['probability'] or a['checks']['second'] is None: continue
        o = next(P[i] for i in S[a['spectrum']]['calculated'] if P[i]['method'] == 'PBE0')
        if o['id'] not in wrong: wrong[o['id']] = sorted((m for m in pool if m['formula'] != o['formula']), key=lambda m: abs(np.log(len(m['bands']) / len(o['bands']))) + 2 * abs(np.log(top(m) / top(o))))[:10]
        rows[o['formula']].append((a['checks']['second'], np.mean([near(m, a['band']) for m in wrong[o['id']]])))
    x = np.array([[*np.mean(v, 0), len(v) ** .5] for v in rows.values()]); g = np.random.default_rng(0)
    def f(i): r, c = (x[i, :2] * x[i, 2:]).sum(0) / x[i, 2].sum(); return r, c, r / c, (1 - r) / (1 - c)
    b = np.percentile([f(g.integers(0, len(x), len(x))) for _ in range(3000)], [2.5, 97.5], axis=0); r, c, yes, no = f(np.arange(len(x))); z = lambda v, k: [round(float(q), 2) for q in (v, *b[:, k])]
    return dict(bands=sum(map(len, rows.values())), compounds=len(x), right=round(float(r), 2), wrong=round(float(c), 2), yes=z(yes, 2), no=z(no, 3))

def calibration(seed):
    """Spectra of compounds that the model never saw. Observed share: 1 - expected number of chance matches / number of bands, measured with wrong crystals."""
    rows, M = load(); B = Bands(rows); one = np.ones_like(B.raw); wrong = {}; top = lambda q: max(b[0] for b in q['bands'])
    for r in rows:                                                     # four wrong crystals, with about the same number of vibrations and the same highest one
        m = r['mat']
        if m['id'] not in wrong: wrong[m['id']] = [M[i] for _, i in sorted((abs(np.log(len(q['bands']) / len(m['bands']))) + 2 * abs(np.log(top(q) / top(m))), q['id']) for q in M.values() if q['formula'] != m['formula'])[:4]]
    F = folds(B.key, 5, seed); T, none, W = np.zeros(len(rows)), np.zeros(len(rows)), np.zeros((len(rows), 4)); bad = [Bands(rows, [wrong[r['mat']['id']][k] for r in rows]) for k in range(4)]
    def prob(b, th): a, o = parts(b, th, b.raw * (1 + th[6] / 100), np.ones_like(b.raw)); return a.sum(1) / (a.sum(1) + o)
    for n in range(5):
        th = fit(B.take(F != n), B.raw[F != n], one[F != n]); te = F == n; T[te] = prob(B.take(te), th); none[te] = 1 - 1 / (1 + np.exp(-th[B.cls[te]]))
        for k in range(4): W[te, k] = prob(bad[k].take(te), th)
    return [[int(t.sum()), float(T[t].mean()), float(1 - (((W >= a) & (W < b)).mean(1) * none).sum() / t.sum())] for a, b in BINS for t in [(T >= a) & (T < b)]]
BINS = ((0, .3), (.3, .5), (.5, .7), (.7, .8), (.8, .9), (.9, 1.01))

def scatter(key):
    """Scatter of one band between two samples. Pairs of nearest bands, within 15 cm-1. Each compound gets one value, so that a compound with many spectra does not dominate."""
    every, mean = [], []
    for g in by.values():
        d = []
        for i, a in enumerate(g):
            for b in g[i + 1:]:
                if a['kind'] != 'mineral' or not key(a, b): continue
                x, y = [np.array([q[0] for q in o['bands']]) for o in (a, b)]
                if not len(x) or not len(y): continue
                M = abs(x[:, None] - y[None]); j = M.argmin(1); d += [M[i, k] for i, k in enumerate(j) if M[i, k] <= 15 and M[:, k].argmin() == i]
        if d: every += d; mean.append(np.median(d))
    p = np.percentile(every, [50, 95]); return dict(pairs=len(every), compounds=len(mean), median=round(float(p[0]), 1), p95=round(float(p[1]), 1), median_of_compounds=round(float(np.median(mean)), 1))

if __name__ == '__main__':
    with Pool(4) as pool:
        test = pool.map_async(calibration, range(3)); rows, _ = load(); B = Bands(rows); th = fit(B, B.raw, np.ones_like(B.raw))
        model = dict(log_odds=[round(float(v), 4) for v in th[:3]], scale=round(float(np.exp(th[3])), 3), nu=round(float(2 + np.exp(th[4])), 3), power=round(float(th[5]), 4), shift_percent=round(float(th[6]), 3))
        th = np.array([*model['log_odds'], np.log(model['scale']), np.log(model['nu'] - 2), model['power'], model['shift_percent']])      # the rounded values, as in the browser
        A = L('assignments.json'); n = collections.Counter(); passed = {k: collections.Counter() for k in CHECKS}
        for a in A:
            f, i = re.match(r'calculated mode ([\d.]+) cm-1 of (\S+)', a['proposal']).groups(); s, mat = S[a['spectrum']], P[i]; a.pop('reliability', 0); a.pop('why', 0); a.update(weigh(s, mat, a['band']))
            p, a['more_probable'] = probability(th, s, mat, float(f), a['band'], a['checks']); a['score'] = translate(p, a['checks']); a['probability'] = p and [round(v, 3) for v in p]; n[a['score']] += 1
            for k, v in a['checks'].items(): passed[k][{True: 'yes', False: 'no', None: 'not available'}[v]] += 1
        test = np.array(test.get())
    json.dump(A, open(D + 'assignments.json', 'w'), separators=(',', ':'), ensure_ascii=False, allow_nan=False)
    out = dict(counts={str(k): n[k] for k in range(6)}, not_calculated=n[None], more_probable=sum(a['more_probable'] is not None for a in A), checks=passed, rules=dict(same_band=SAME, tolerance=TOL), weights=WEIGHT, highest_without_direct_test=4, second_functional=second_weight(A),
               model=model, prior=[round(float(1 / (1 + np.exp(-v))), 2) for v in th[:3]], classes=CLASS,
               calibration=dict(bands=len(rows), compounds=len(set(B.key)), fields=['announced between', 'bands', 'mean announced', 'observed, lowest and highest of 3 divisions'], bins=[[a, min(b, 1), int(round(test[:, k, 0].mean())), round(float(test[:, k, 1].mean()), 2), round(float(test[:, k, 2].min()), 2), round(float(test[:, k, 2].max()), 2)] for k, (a, b) in enumerate(BINS)]),
               between_samples=scatter(lambda a, b: sample(a) != sample(b)), between_laboratories=scatter(lambda a, b: bool(a['place'] and b['place']) and a['place'] != b['place']), places=collections.Counter(s['place'] for s in S.values() if s['kind'] == 'mineral').most_common(1)[0])
    json.dump(out, open(D + 'reliability.json', 'w'), indent=1, ensure_ascii=False); print(json.dumps(out))
    for k, b in (('3500023', 713), ('3500023', 1086), ('1000438', 280)): print(k, b, [(a['band'], a['score'], a['checks'], a['probability'], a['more_probable']) for a in A if a['spectrum'] == k and abs(a['band'] - b) < 6])

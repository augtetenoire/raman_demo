"""Measured position of a band, predicted from its calculated position: scaling factor, random forest and Bayesian model (Gaussian process).
Each compound is predicted by models that never saw it. No cut on the distance: a measured band counts by its probability (scripts/mixture.py).
Usage: python scripts/11_position.py [number of processes, 8 by default]   -> docs/data/prediction_position.json (about 1 min)"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[v] = '1'
import re, sys, time, warnings
from multiprocessing import Pool
from ase.data import atomic_masses, atomic_numbers
from scipy import stats
from sklearn.ensemble import RandomForestRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, ConstantKernel, WhiteKernel
sys.path.insert(0, 'scripts'); from mixture import *
warnings.filterwarnings('ignore'); MODELS = ('scaling', 'forest', 'bayesian'); K = 5
content = lambda f: {e: float(q or 1) for e, q in re.findall(r'([A-Z][a-z]?)([\d.]*)', f)}
def describe(m, b):
    n = content(m['formula']); N = sum(n.values()); w = {e: atomic_masses[atomic_numbers[e]] for e in n}
    return [b[0], -1 if b[1] is None else b[1], b[3], sum(n[e] * w[e] for e in n) / N, max(w.values()), min(w.values()), m['vol_fu'] / N, n.get('O', 0) / N, b[0] / max(q[0] for q in m['bands']), len(m['bands'])]
def init():
    global ROWS, B, X, OF, MAT, IDX
    ROWS, P = load(); B = Bands(ROWS); seen = {r['mat']['id'] for r in ROWS}; MAT = list({r['mat']['id']: r['mat'] for r in ROWS}.values()) + [m for m in P.values() if m['id'] not in seen]; OF, x = {}, []   # the last crystals have no measured band
    for m in MAT: OF[m['id']] = len(x); x += [describe(m, b) for b in m['bands']]
    X = np.array(x); IDX = np.full(B.raw.shape, -1)                                    # number of each vibration in X
    for k, r in enumerate(ROWS): IDX[k, :len(r['mat']['bands'])] = OF[r['mat']['id']] + np.arange(len(r['mat']['bands']))

def learn(model, x, y, w, keys, seed):
    """Returns a function x -> (shift, relative width), and the same values for the training vibrations, predicted without their compound."""
    def once(x, y, w, keys, kernel=None):
        k = (w * x[:, 0] @ y) / (w * x[:, 0] @ x[:, 0]); r = y - k * x[:, 0]
        if model == 'scaling': return (lambda q: (k * q[:, 0], np.full(len(q), 10.))), None
        if model == 'forest':
            m = RandomForestRegressor(200, min_samples_leaf=5, oob_score=True, random_state=seed).fit(x, r, w)
            s = RandomForestRegressor(100, min_samples_leaf=15, random_state=seed).fit(x, (r - m.oob_prediction_) ** 2, w)
            return (lambda q: (k * q[:, 0] + m.predict(q), np.sqrt(s.predict(q)) + 1)), None
        c, d = x.mean(0), x.std(0) + 1e-9; z = (x - c) / d
        g = GaussianProcessRegressor(kernel or ConstantKernel(50, (1, 1e3)) * RBF(3., (.3, 30)) + WhiteKernel(80, (5, 1e3)), alpha=100 * (1 / w - 1) + 1e-6, optimizer=None if kernel else 'fmin_l_bfgs_b').fit(z, r)
        def go(q): a, s = g.predict((q - c) / d, return_std=True); return k * q[:, 0] + a, s
        return go, g.kernel_
    f, kernel = once(x, y, w, keys); F = folds(keys, 4, seed); a, s = np.zeros(len(y)), np.zeros(len(y))
    for n in range(4): a[F == n], s[F == n] = once(x[F != n], y[F != n], w[F != n], keys[F != n], kernel)[0](x[F == n])
    return f, a, s
def targets(b, idx, W):
    """One target for each vibration: mean shift of its bands, and its weight (probability that it was seen, averaged over the spectra)."""
    ok = idx >= 0; n = len(X); s = np.bincount(idx[ok], W[ok], n); y = np.bincount(idx[ok], (W * np.nan_to_num(b.b[:, None] - b.raw))[ok], n)
    u = np.unique(np.array([(hash(r), j) for r, l, o in zip(b.sid, idx, b.ok) for j in l[o]]), axis=0); cover = np.bincount(u[:, 1].astype(int), minlength=n)
    w = np.divide(s, cover, out=np.zeros(n), where=cover > 0); use = np.flatnonzero(w > .05); return use, y[use] / s[use], np.minimum(w[use], .99)
def job(a):
    model, seed, n, size = a; F = folds(B.key, K, seed); tr = F != n; te = F == n
    if size:
        u = sorted(set(B.key[tr])); tr &= np.isin(B.key, [u[i] for i in np.random.default_rng(100 * seed + n).permutation(len(u))[:size]])
    b = B.take(tr); b.sid = np.array([r['id'] for r in ROWS])[tr]; idx = IDX[tr]; th = fit(b, b.raw, np.ones_like(b.raw)); p, o = parts(b, th, b.raw * (1 + th[6] / 100), np.ones_like(b.raw))
    key = np.array([m['formula'] for m in MAT for _ in m['bands']]); put = lambda v, i: np.where(i >= 0, v[i], np.nan)
    for turn in range(2):
        use, y, w = targets(b, idx, p / (p.sum(1) + o)[:, None]); f, a_, s_ = learn(model, X[use], y, w, key[use], seed)
        sh, sg = f(X); sh[use], sg[use] = a_, s_                                        # training vibrations: predicted without their compound
        C, S = b.raw + put(sh, idx), put(sg, idx); th = fit(b, C, S, start=(1, 0, 2, 0, 1, .3), free=False); p, o = parts(b, th, C, S)
    sh, sg = f(X); nu = 2 + np.exp(th[4]); sg = sg * np.exp(th[3]); q = B.take(te); i = IDX[te]; C, S = q.raw + put(sh, i), put(sg, i); th[3] = 0; p, o = parts(q, th, C, S); t = p.sum(1) + o
    test = np.unique(i[i >= 0]) if n >= 0 else np.setdiff1d(np.arange(len(X)), IDX); return a, np.flatnonzero(te), np.log(t), p / t[:, None], test, X[test, 0] + sh[test], sg[test], nu
def main():
    t0 = time.time(); init(); N, M = B.raw.shape; rng = np.random.default_rng(0); SEEDS = 3; fam = sorted(set(B.key)); G = np.array([fam.index(k) for k in B.key])
    SIZES = (10, 20, 30, 40); todo = [(m, s, n, 0) for s in range(SEEDS) for m in MODELS for n in range(K)] + [(m, s, n, z) for m in MODELS for z in SIZES for s in range(SEEDS) for n in range(K)] + [(m, 0, -1, 0) for m in MODELS]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8, init) as pool: done = pool.map(job, sorted(todo, key=lambda a: MODELS.index(a[0]), reverse=True), chunksize=1)
    R = {}
    for a, k, ll, p, v, at, sg, nu in done:      # division -1: crystals without any measured band, predicted by the models trained on all the others
        r = R.setdefault((a[0], a[1], a[3]), dict(ll=np.zeros(N), p=np.zeros((N, M)), at=np.zeros(len(X)), sg=np.zeros(len(X)), nu=np.zeros(len(X)))); r['ll'][k] = ll; r['p'][k] = p; r['at'][v] = at; r['sg'][v] = sg; r['nu'][v] = nu
    W = np.mean([R[m, s, 0]['p'] for m in MODELS for s in range(SEEDS)], 0); safe = np.maximum(IDX, 0); obs = B.b[:, None]; cw = B.w[:, None]   # common weights, so that the models are compared on the same pairs
    def measure(r):
        e = obs - r['at'][safe]; w = W * cw; w = w / w.sum(); sd = (r['sg'] * np.sqrt(r['nu'] / (r['nu'] - 2)))[safe]; half = (stats.t.ppf(.975, r['nu']) * r['sg'])[safe]; own = r['p'] * cw; own = own / own.sum()
        m = (w * e).sum(); return dict(mean_absolute=(w * abs(e)).sum(), center=m, width=np.sqrt((w * (e - m) ** 2).sum()), chi2=(own * (e / sd) ** 2).sum(), inside=(own * (abs(e) <= half)).sum(), half=(w * half).sum(), loglik=(B.w * r['ll']).sum() / B.w.sum())
    res = {(m, z): [measure(R[m, s, z]) for s in range(SEEDS)] for m in MODELS for z in (0, *SIZES)}
    mean = lambda m, z, k: float(np.mean([q[k] for q in res[m, z]])); ends = lambda m, z, k: [float(min(q[k] for q in res[m, z])), float(max(q[k] for q in res[m, z]))]
    full = len(fam) * (K - 1) // K; out = dict(bands=N, compounds=len(fam), vibrations=int((IDX >= 0).any() and len(np.unique(IDX[IDX >= 0]))), error={m: {k: round(mean(m, 0, k), 2) for k in res[m, 0][0]} | dict(splits=[round(v, 1) for v in ends(m, 0, 'mean_absolute')], chi2_splits=[round(v, 2) for v in ends(m, 0, 'chi2')]) for m in MODELS})
    w = W * cw; raw = obs - np.nan_to_num(B.raw); out['error']['raw'] = dict(mean_absolute=round(float((w * abs(raw)).sum() / w.sum()), 2), center=round(float((w * raw).sum() / w.sum()), 2))
    out['gain'] = {}
    for m in MODELS[1:]:
        d = np.mean([(W * (abs(obs - R['scaling', s, 0]['at'][safe]) - abs(obs - R[m, s, 0]['at'][safe]))).sum(1) for s in range(SEEDS)], 0) * B.w; a = np.bincount(G, d); c = np.bincount(G, W.sum(1) * B.w); l = np.mean([R[m, s, 0]['ll'] - R['scaling', s, 0]['ll'] for s in range(SEEDS)], 0) * B.w; l, lw = np.bincount(G, l), np.bincount(G, B.w)
        D_ = rng.integers(0, len(fam), (4000, len(fam))); q = a[D_].sum(1) / c[D_].sum(1); v = l[D_].sum(1) / lw[D_].sum(1); r3 = lambda x: [round(float(y), 3) for y in x]; out['gain'][m] = dict(error=r3([a.sum() / c.sum(), *np.percentile(q, [2.5, 97.5])]), loglik=r3([l.sum() / lw.sum(), *np.percentile(v, [2.5, 97.5])]))
    out['learning'] = dict(compounds=[*SIZES, full], error={m: [[round(mean(m, z, 'mean_absolute'), 2), *[round(v, 2) for v in ends(m, z, 'mean_absolute')]] for z in (*SIZES, 0)] for m in MODELS}, loglik={m: [round(mean(m, z, 'loglik'), 3) for z in (*SIZES, 0)] for m in MODELS})
    edge = np.arange(-60, 61, 5); out['edges'] = edge.tolist(); out['histogram'], out['outside_plot'], out['laws'] = {}, {}, {}
    for m in MODELS:
        r = R[m, 0, 0]; e = obs - r['at'][safe]; p = r['p']; ok = IDX >= 0; h = np.histogram(e[ok], edge, weights=p[ok])[0]; out['histogram'][m] = [round(float(v), 1) for v in h]; out['outside_plot'][m] = round(float(p[ok][abs(e[ok]) > 60].sum()), 1)
        v, pw = e[ok], p[ok]; o = minimize(lambda q: -(pw * stats.t.logpdf(v, 2 + np.exp(q[2]), q[0], np.exp(q[1]))).sum(), [0, 2.3, 1], method='L-BFGS-B', bounds=[(-10, 10), (1, 4), (-3, 5)]).x; c = (pw * v).sum() / pw.sum()
        out['laws'][m] = dict(normal=[round(float(c), 1), round(float(np.sqrt((pw * (v - c) ** 2).sum() / pw.sum())), 1)], student=[round(float(o[0]), 1), round(float(np.exp(o[1])), 1), round(float(2 + np.exp(o[2])), 1)], weight=round(float(pw.sum()), 1))
    # Second check of the intervals, without the probabilities: vibrations with no neighbor within 80 cm-1, and bands of at least 5% found within 40 cm-1 of them
    out['isolated'] = {}; high = np.array([r['height'] >= .05 and r['cls'] != 1 for r in ROWS])[:, None]
    for m in MODELS:
        r = R[m, 0, 0]; at = np.where(IDX >= 0, r['at'][safe], np.nan); z = np.sort(np.nan_to_num(at, nan=1e9), 1); rank = np.argsort(np.argsort(np.nan_to_num(at, nan=1e9), 1), 1); gap = np.diff(np.pad(z, ((0, 0), (1, 1)), constant_values=((0, 0), (-1e9, 2e9))), axis=1)
        free = np.take_along_axis(np.minimum(gap[:, :-1], gap[:, 1:]), rank, 1) >= 80; e = abs(obs - at); i, j = np.nonzero(free & B.ok & (e <= 40) & high); good = e[i, j] <= (stats.t.ppf(.975, r['nu']) * r['sg'])[IDX[i, j]]
        x, y = np.bincount(G[i], good * B.w[i], len(fam)), np.bincount(G[i], B.w[i], len(fam)); u = np.flatnonzero(y); t = rng.integers(0, len(u), (4000, len(u))); q = x[u][t].sum(1) / y[u][t].sum(1)
        out['isolated'][m] = dict(bands=len(i), compounds=len(u), inside=[round(float(v), 2) for v in (x.sum() / y.sum(), *np.percentile(q, [2.5, 97.5]))])
    PRED = {m['id']: [[b[0]] + [round(float(q), 1) for k in MODELS for q in (R[k, 0, 0]['at'][OF[m['id']] + j], stats.t.ppf(.975, R[k, 0, 0]['nu'][OF[m['id']] + j]) * R[k, 0, 0]['sg'][OF[m['id']] + j])] for j, b in enumerate(m['bands'])] for m in MAT}
    json.dump(dict(fields=['calculated position'] + [f'{k}: {t}' for k in MODELS for t in ('predicted position', 'half width of the 95% interval')], models=MODELS, test=out, materials=PRED), open(D + 'prediction_position.json', 'w'), separators=(',', ':'), allow_nan=False); print(json.dumps({k: v for k, v in out.items() if k not in ('histogram', 'edges')}, indent=None)); print(round(time.time() - t0), 's')
    return R
if __name__ == '__main__': main()

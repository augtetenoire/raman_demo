"""Two random forests (scikit-learn), each tested on compounds that it never saw (about 1 min), and a map of the spectra.
Usage: python scripts/09_prediction.py family     -> docs/data/prediction_family.json
       python scripts/09_prediction.py position   -> docs/data/prediction_position.json
The two parts are independent, and can run at the same time. Then:
       python scripts/09_prediction.py map        -> docs/data/prediction_map.json (reads prediction_family.json, a few seconds)
family:   from the Raman bands of a spectrum, the chemical family of the compound (classification)
position: from a PBEsol position and the description of the crystal, the measured position of the band, with its interval
map:      groups of similar spectra (k-means), main differences between spectra (principal component analysis), regions of each family"""
import collections, json, re, sys
import numpy as np
from ase.data import atomic_masses, atomic_numbers
from scipy import stats
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold
from sklearn.neighbors import KNeighborsClassifier
D = 'docs/data/'; L = lambda f: json.load(open(D + f)); JOBS = 6
content = lambda f: {e: float(q or 1) for e, q in re.findall(r'([A-Z][a-z]?)([\d.]*)', f)}
def dump(o, f): json.dump(o, open(D + f, 'w'), separators=(',', ':'), ensure_ascii=False, allow_nan=False)
def groups(pairs):
    """Linked labels get the same number: same formula or same name."""
    up = {}
    def top(a):
        up.setdefault(a, a)
        while up[a] != a: a = up[a]
        return a
    for a, b in pairs: up[top(('f', a))] = top(('n', b))
    return np.unique([str(top(('f', a))) for a, _ in pairs], return_inverse=True)[1]

def family():
    CENTER = ('C', 'N', 'Si', 'P', 'S', 'As', 'V', 'B', 'W', 'Mo', 'Cr', 'Se', 'Te', 'I')
    NAME = {'C': 'carbonate', 'Si': 'silicate', 'P': 'phosphate', 'S': 'sulfate', 'As': 'arsenate'}
    def label(f):
        """From the formula. None: another family, two families at once, or an organic compound."""
        n = content(f); h = [e for e in CENTER if e in n]
        if 'O' not in n: return 'sulfide' if 'S' in h and not set(h) - {'S', 'As'} else None
        if not h: return 'oxide or hydroxide'
        if len(h) > 1 or h[0] == 'C' and n.get('H', 0) > 2 * n['O']: return None
        return NAME.get(h[0])
    LO, HI, W, NT = 100, 1200, 25, 200
    use = [(s, label(s['formula'])) for s in L('spectra.json')['spectra'] if s['kind'] == 'mineral' and s['formula'] and s['bands'] and not s['flag'] and s['range'][0] <= 250 and s['range'][1] >= 1100]
    use = [u for u in use if u[1]]; size = collections.Counter(c for _, c in use); use = [u for u in use if size[u[1]] >= 20]
    edge = np.arange(LO, HI + 1, W)
    def table(s):
        v = np.zeros(len(edge) - 1)
        for p, h in s['bands']:
            i = int((p - LO) // W)
            if 0 <= i < len(v): v[i] = max(v[i], h)
        return v
    X = np.array([table(s) for s, _ in use]); y = np.array([str(c) for _, c in use]); g = groups([(s['formula'], s['mineral']) for s, _ in use]); cls = sorted(set(y.tolist()))
    runs, recs, conf, cal = [], [], None, None
    for seed in range(3):
        V = np.zeros((len(y), len(cls))); near = np.empty(len(y), object)
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(X, y, g):
            assert not set(g[tr]) & set(g[te])
            m = RandomForestClassifier(NT, min_samples_leaf=2, class_weight='balanced', random_state=seed, n_jobs=JOBS).fit(X[tr], y[tr]); assert list(m.classes_) == cls
            V[te] = m.predict_proba(X[te]); near[te] = KNeighborsClassifier(1, metric='cosine').fit(np.sqrt(X[tr]) + 1e-6, y[tr]).predict(np.sqrt(X[te]) + 1e-6)
            if seed: continue
            # Evidence of each answer: change of the vote at each question, summed by window, and one short tree
            give, trees = np.zeros((len(te), X.shape[1])), [[] for _ in te]; w = V[te].argmax(1)
            for est in m.estimators_:
                t = est.tree_; val = t.value[:, 0] / t.value[:, 0].sum(1, keepdims=True); node = np.zeros(len(te), int); path = [[] for _ in te]
                live = np.flatnonzero(t.feature[node] >= 0)
                while len(live):
                    n = node[live]; f = t.feature[n]; yes = X[te][live, f] > t.threshold[n]; nx = np.where(yes, t.children_right[n], t.children_left[n])
                    give[live, f] += val[nx, w[live]] - val[n, w[live]]
                    for a, b, c, q in zip(live, f, t.threshold[n], yes): path[a].append([int(b), round(float(c), 3), bool(q)])
                    node[live] = nx; live = live[t.feature[nx] >= 0]
                for a in range(len(te)):
                    if val[node[a]].argmax() == w[a] and 3 <= len(path[a]) <= 7 and any(q[2] for q in path[a]): trees[a].append((len(path[a]), path[a], round(float(val[node[a], w[a]]), 2)))
            for a, i in enumerate(te):
                o = np.argsort(-abs(give[a]))[:4]; best = min(trees[a], key=lambda q: q[0]) if trees[a] else None
                recs.append([use[i][0]['id'], cls.index(y[i]), [round(float(v), 3) for v in V[i]], [[int(q), round(float(X[i, q]), 3), round(float(give[a, q] / NT), 3)] for q in o if abs(give[a, q]) > .005 * NT], best and [best[1], best[2]]])
        got = np.array(cls)[V.argmax(1)]; near = near.astype(str)
        runs.append([float(np.mean(got == y)), float(balanced_accuracy_score(y, got)), float(np.mean(near == y)), float(balanced_accuracy_score(y, near))])
        if not seed:
            conf = confusion_matrix(y, got, labels=cls).tolist(); top = V.max(1)
            cal = [[a, b, int(k.sum()), round(float(top[k].mean()), 2), round(float(np.mean(got[k] == y[k])), 2)] for a, b in ((0, .4), (.4, .6), (.6, .8), (.8, 1)) for k in [(top >= a) & (top < (b if b < 1 else 2))]]
    R = np.array(runs)
    test = dict(spectra=len(y), compounds=int(g.max() + 1), family=[[c, int((y == c).sum()), int(len(set(g[y == c])))] for c in cls], forest=[R[:, 0].min(), R[:, 0].max()], forest_balanced=[R[:, 1].min(), R[:, 1].max()],
                nearest=[R[:, 2].min(), R[:, 2].max()], nearest_balanced=[R[:, 3].min(), R[:, 3].max()], most_common=max(size[c] for c in cls) / len(y), confusion=conf, by_vote=cal, trees=NT, splits=3)
    dump(dict(classes=cls, windows=[LO, HI, W], test=test, fields=['spectrum', 'true family', 'share of the votes', 'windows that weigh the most: number, height, effect on the vote', 'one tree: [window, threshold, answer], vote of its last leaf'], records=sorted(recs)), 'prediction_family.json')
    print(json.dumps({k: v for k, v in test.items() if k != 'confusion'}, indent=0)); print(cls); print(np.array(conf)); print('without a short tree', sum(r[4] is None for r in recs))

def position():
    P = {m['id']: m for m in L('phases.json')['materials'] if m['method'] == 'PBEsol'}; flag = {s['id'] for s in L('spectra.json')['spectra'] if s['flag']}
    meas = collections.defaultdict(list)
    for a in L('assignments.json'):
        f, i = re.match(r'calculated mode ([\d.]+) cm-1 of (\S+)', a['proposal']).groups()
        if i in P and a['spectrum'] not in flag: meas[i, float(f)].append(a['band'])
    def describe(m, b):
        n = content(m['formula']); N = sum(n.values()); w = {e: atomic_masses[atomic_numbers[e]] for e in n}
        return [b[0], -1 if b[1] is None else b[1], b[3], sum(n[e] * w[e] for e in n) / N, max(w.values()), min(w.values()), m['vol_fu'] / N, n.get('O', 0) / N, b[0] / max(q[0] for q in m['bands']), len(m['bands'])]
    rows = [(i, b[0], describe(m, b), meas.get((i, b[0]))) for i, m in P.items() for b in m['bands']]
    X = np.array([r[2] for r in rows]); c = X[:, 0]; y = np.array([np.median(r[3]) if r[3] else np.nan for r in rows]); k = ~np.isnan(y)
    assert k.sum() == len(meas); g = groups([(P[r[0]]['formula'], P[r[0]]['name']) for r in rows])
    hit = np.unique(g[k]); pred, sig, one = np.full(len(y), np.nan), np.full(len(y), np.nan), np.zeros(len(y)); spread = []
    rf = lambda seed, leaf, **q: RandomForestRegressor(200, min_samples_leaf=leaf, random_state=seed, n_jobs=JOBS, **q)
    for seed in range(4):
        out = np.full(len(y), np.nan); order = np.random.default_rng(seed).permutation(len(hit)); fold = {int(h): int(order[n] % 10) for n, h in enumerate(hit)}; F = np.array([fold.get(int(q), 10) for q in g])
        for n in range(11 if not seed else 10):               # fold 10: crystals without any measured pair, predicted by the forest trained on all the others
            tr, te = k & (F != n), F == n
            if not te.any(): continue
            assert not set(g[tr]) & set(g[te]); m = rf(seed, 5, oob_score=True).fit(X[tr], (y - c)[tr]); out[te] = c[te] + m.predict(X[te])
            if not seed:
                e2 = ((y - c)[tr] - m.oob_prediction_) ** 2; sig[te] = np.sqrt(rf(seed, 15).fit(X[tr], e2).predict(X[te])); one[te] = (c[tr] @ y[tr]) / (c[tr] @ c[tr]) * c[te]
        spread.append(float(np.mean(abs(out - y)[k])))
        if not seed: pred = out
    err = {'raw': (y - c)[k], 'scaling': (y - one)[k], 'forest': (y - pred)[k]}; e, s, gk = err['forest'], sig[k], g[k]
    gain = abs(err['scaling']) - abs(e); parts = [gain[gk == q] for q in hit]; rng = np.random.default_rng(1)
    boot = np.percentile([np.concatenate([parts[q] for q in rng.integers(0, len(parts), len(parts))]).mean() for _ in range(2000)], [2.5, 97.5])
    dof, _, scale = stats.t.fit(e, floc=e.mean()); edges = np.arange(-40, 41, 5)
    test = dict(bands=int(k.sum()), compounds=int(len(hit)), error={q: dict(mean_absolute=round(float(abs(v).mean()), 1), center=round(float(v.mean()), 1), width=round(float(v.std(ddof=1)), 1)) for q, v in err.items()}, forest_splits=[round(min(spread), 1), round(max(spread), 1)],
                gain=[round(float(gain.mean()), 1), *[round(float(q), 1) for q in boot]], chi2=round(float(np.mean((e / s) ** 2)), 2), inside=round(float(np.mean(abs(e) <= 2 * s)), 3), sigma=[round(float(s.min()), 1), round(float(s.max()), 1)],
                rank_sigma_error=round(float(stats.spearmanr(s, abs(e))[0]), 2), student=[round(float(dof), 1), round(float(scale), 1)], edges=edges.tolist(), histogram=np.histogram(e, edges)[0].tolist(), outside_plot=int((abs(e) > 40).sum()))
    M = collections.defaultdict(list)
    for r, p, q in zip(rows, pred, sig): M[r[0]].append([r[1], round(float(p), 1), round(float(q), 1)])
    dump(dict(fields=['calculated position', 'predicted position', 'sigma'], test=test, materials=M), 'prediction_position.json'); print(json.dumps(test, indent=0)); print(len(M), 'crystals')
    for i in ('mp-3953',): print(i, M[i])
def smap():
    from sklearn.cluster import KMeans
    from sklearn.decomposition import PCA
    from sklearn.manifold import TSNE
    from sklearn.metrics import adjusted_rand_score as rand
    F = L('prediction_family.json'); S = {s['id']: s for s in L('spectra.json')['spectra']}; cls = F['classes']
    LO, HI, STEP, W = 250, 1100, 10, 15; x = np.arange(LO, HI + 1, STEP, float)          # every spectrum used here covers 250 to 1100 cm-1
    by = collections.defaultdict(list)
    for r in F['records']: assert S[r[0]]['range'][0] <= LO and S[r[0]]['range'][1] >= HI; by[S[r[0]]['mineral'], r[1]].append(r[0])
    def profile(i):
        """Each band becomes a bell of 15 cm-1, as high as the square root of its height."""
        B = [b for b in S[i]['bands'] if LO - W <= b[0] <= HI + W]; v = np.zeros(len(x)); m = max([b[1] for b in B] or [1])
        for p, h in B: v = np.maximum(v, np.sqrt(h / m) * np.exp(-(x - p) ** 2 / 2 / W ** 2))
        return v
    key = list(by); X = np.array([np.mean([profile(i) for i in by[k]], 0) for k in key]); y = np.array([k[1] for k in key]); assert X.any(1).all()
    Z = X / np.linalg.norm(X, axis=1, keepdims=True); stable = {}
    for k in range(2, 9):
        A = [KMeans(k, n_init=30, random_state=s).fit_predict(Z) for s in range(6)]; stable[k] = round(float(np.mean([rand(A[0], a) for a in A[1:]])), 2)
    K = 5; km = KMeans(K, n_init=30, random_state=0).fit(Z); top = [float(x[c.argmax()]) for c in km.cluster_centers_]; new = np.argsort(np.argsort(top)); g = new[km.labels_]
    groups = [dict(band=sorted(top)[n], size=int((g == n).sum()), family=[int(((g == n) & (y == f)).sum()) for f in range(len(cls))]) for n in range(K)]
    t = TSNE(2, metric='cosine', perplexity=25, random_state=0, init='pca').fit_transform(Z); t = (t - t.min(0)) / np.ptp(t, axis=0)
    p = PCA(3).fit(Z); axes = []
    for c, v, s in zip(p.components_, p.explained_variance_ratio_, p.transform(Z).T):
        q = np.sign(c[abs(c).argmax()]); c, s = c * q, s * q; m = [float(s[y == f].mean()) for f in range(len(cls))]; o = sorted(range(len(cls)), key=lambda f: -m[f])
        axes.append(dict(share=round(float(v), 3), peak=float(x[c.argmax()]), loading=[round(float(a), 3) for a in c], mean=[round(a, 2) for a in m], family=[f for f in o if m[f] >= .5 * m[o[0]]]))
    # Where the bands appear: share of the compounds of a family with a band of at least 5% in a region. Only the spectra that cover the region count.
    edge = np.arange(100, 1201, 50); share = []; number = []
    has = np.full((len(key), len(edge) - 1), np.nan)
    for a, k in enumerate(key):
        for n, lo in enumerate(edge[:-1]):
            c = [i for i in by[k] if S[i]['range'][0] <= lo + 5 and S[i]['range'][1] >= lo + 45]
            if c: has[a, n] = np.mean([any(lo <= b[0] < lo + 50 and b[1] >= .05 for b in S[i]['bands']) for i in c]) >= .5
    share = [[round(float(np.nanmean(has[y == f, n])), 3) if (~np.isnan(has[y == f, n])).sum() >= 10 else None for n in range(len(edge) - 1)] for f in range(len(cls))]
    mark = []
    for f in range(len(cls)):
        rest = [np.nanmean(has[y != f, n]) for n in range(len(edge) - 1)]; d = [-9 if share[f][n] is None else share[f][n] - rest[n] for n in range(len(rest))]; n = int(np.argmax(d)); mark.append([n, share[f][n], round(float(rest[n]), 3)])
    dump(dict(classes=cls, compounds=len(key), spectra=len(F['records']), range=[LO, HI, STEP], stable=stable, groups=groups, axes=axes, edges=edge.tolist(), share=share, marker=mark, size=[int((y == f).sum()) for f in range(len(cls))],
              fields=['name', 'family', 'group', 'x', 'y', 'first spectrum'], points=[[k[0], k[1], int(a), round(float(b[0]), 3), round(float(b[1]), 3), by[k][0]] for k, a, b in zip(key, g, t)]), 'prediction_map.json')
    print(len(key), stable); [print(q) for q in groups]; [print({k: v for k, v in a.items() if k != 'loading'}) for a in axes]; [print(c, edge[m[0]], m[1:]) for c, m in zip(cls, mark)]
if __name__ == '__main__': {'family': family, 'position': position, 'map': smap}[sys.argv[1]]()

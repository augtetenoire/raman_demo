"""Reliability of each assignment, from independent evidence, and scatter of the measurements (a few seconds).
Output: fields "reliability" and "evidence" in docs/data/assignments.json, and docs/data/reliability.json (numbers of the Method page).
The same rules are written in docs/reliability.js, for the live version of the site. The test t_r.py compares the two.

Order of the evidence, from cheap to expensive (decision of the author):
  1. handbook     2. measurement with calculation     3. direct test (none in the database)
Independent witness = another sample. Spectra of one sample count once. The cited article does not show who made the
measurement: many entries of the Raman Open Database cite an article on the structure of the mineral."""
import collections, json, re
import numpy as np
D = 'docs/data/'; SAME = 8.; TOL = 30.
L = lambda f: json.load(open(D + f))
S = {s['id']: s for s in L('spectra.json')['spectra']}; P = {m['id']: m for m in L('phases.json')['materials']}
books = [l for l in L('literature.json') if l['raman']]
NOT = {'H', 'B', 'F', 'Si', 'P', 'S', 'Cl', 'As', 'Se', 'Br', 'I'}

def ion(f):
    """Carbonate or nitrate: three oxygen atoms for each carbon or nitrogen, and only metals besides."""
    if f == 'Ca H8 N2 O10': return 'nitrate'
    n = {e: float(q or 1) for e, q in re.findall(r'([A-Z][a-z]?)([\d.]*)', f or '')}
    if NOT & set(n) or ('C' in n and 'N' in n): return None
    return 'carbonate' if 'C' in n and abs(n.get('O', 0) - 3 * n['C']) < 1e-6 else 'nitrate' if 'N' in n and n.get('O') == 3 * n['N'] else None
phase = lambda s: (s['formula'], s['sg']) if s['kind'] == 'mineral' and s['formula'] and s['sg'] else s['id']
sample = lambda s: (s['place'], (s['sample'] or '').strip().lower())
by = collections.defaultdict(list)
for s in S.values(): by[phase(s)].append(s)

def weigh(s, mat, band, tol=TOL):
    """Evidence for one pair, and the verdict of the decision tree."""
    seen = collections.defaultdict(bool)
    for o in by[phase(s)]:
        if sample(o) == sample(s) or o['flag'] or not o['range'][0] <= band <= o['range'][1]: continue
        seen[sample(o)] |= any(abs(b[0] - band) <= SAME for b in o['bands'])
    cover, found = len(seen), sum(seen.values())
    labs = len({k[0] for k, v in seen.items() if v} | {s['place']}) if found else 1
    rivals = sum(abs(b[0] - band) <= tol for b in mat['bands'])
    g = ion(s['formula']); book = [l for l in books if l['group'] == g and l['range'][0] <= band <= l['range'][1]]
    other = [P[i] for i in s['calculated'] if P[i]['method'] != mat['method']]
    second = None if not other else any(abs(b[0] - band) <= tol for b in other[0]['bands'])
    if not found: v, why = 'insufficient', 'no other sample shows this band'
    elif 2 * found < cover: v, why = 'partial', 'most of the other samples do not show this band'
    elif rivals > 1: v, why = 'partial', 'several calculated vibrations are close to this band'
    elif book or second: v, why = 'strong', 'found in other samples, one calculated vibration only, and ' + ('inside the region of the handbook' if book else 'confirmed by a second functional')
    else: v, why = 'partial', 'no handbook region and no second calculation supports it'
    return dict(reliability=v, why=why, evidence=dict(samples=[found, cover], laboratories=labs, candidates=rivals, handbook=[l['id'] for l in book], second_calculation=second, direct_test=None))

if __name__ == '__main__':
    A = L('assignments.json'); n = collections.Counter(); w = collections.Counter()
    for a in A:
        mat = P[a['proposal'].split(' of ')[1]]; a.update(weigh(S[a['spectrum']], mat, a['band'])); n[a['reliability']] += 1; w[a['why']] += 1
    json.dump(A, open(D + 'assignments.json', 'w'), separators=(',', ':'), ensure_ascii=False, allow_nan=False)

    # Scatter of one band between two samples. Pairs of nearest bands, within 15 cm-1. Each compound gets one value, so that a compound with many spectra does not dominate.
    def scatter(key):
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
    out = dict(counts=dict(n), reasons=dict(w), rules=dict(same_band=SAME, tolerance=TOL),
               between_samples=scatter(lambda a, b: sample(a) != sample(b)), between_laboratories=scatter(lambda a, b: bool(a['place'] and b['place']) and a['place'] != b['place']),
               places=collections.Counter(s['place'] for s in S.values() if s['kind'] == 'mineral').most_common(1)[0])
    json.dump(out, open(D + 'reliability.json', 'w'), indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1))
    for k, b in (('3500023', 713), ('3500023', 1086), ('1000438', 280)):
        print(k, b, [(a['band'], a['reliability'], a['why'], a['evidence']) for a in A if a['spectrum'] == k and abs(a['band'] - b) < 6])

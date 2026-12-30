"""Go or no-go: calculated against measured positions, several tolerances, chance control."""
import importlib, json, sys
import numpy as np
sys.path.insert(0, 'scripts')
import raman as R
T = importlib.import_module('01_extract_targets').TARGETS
calc = json.load(open('raw/computed/targets.json')); rod = R.read_rod()
FORM = {'quartz': 'O2 Si', 'calcite': 'C Ca O3', 'dolomite': 'C2 Ca Mg O6', 'cassiterite': 'O2 Sn'}
TOL = (5, 10, 15, 20, 25, 30); IMIN = 0.01
tot = {(m, t): np.zeros(4) for m in T for t in TOL}; rng = np.random.default_rng(0); store = {}
for m, (mpid, sg) in T.items():
    B = [b for b in R.bands(calc[m]) if b['act'] != 0]
    print(f"\n### {m} {mpid} SG {sg}\ncalculated (cm-1:rel.int):", ' '.join(f"{b['f']:.0f}:{b['I']:.3f}{'' if b['act']==1 else '?'}" for b in B))
    f = np.array([b['f'] for b in B if not b['I'] < IMIN and b['act'] == 1])
    for k, s in sorted(rod.items()):
        if s['sg'] != sg or s['formula'] != FORM.get(m, 'O2 Ti'): continue
        px, pi, g, y = R.peaks(s['x'], s['y']); inr = f[(f >= g[0]) & (f <= g[-1])]
        store[k] = (m, g, y, px, f)
        M = R.match(inr, px, 35); d = [px[j]-inr[i] for i, j in M]
        print(f" {k} {s['nm']}nm {g[0]:.0f}-{g[-1]:.0f} | expected {len(f)} unmeasured {len(f)-len(inr)} observed {len(M)} not_obs {len(inr)-len(M)} unexplained {len(px)-len(M)} | mean {np.mean(d) if d else 0:+.1f} max {max(map(abs,d),default=0):.1f} | pairs {' '.join(f'{inr[i]:.0f}>{px[j]:.0f}' for i,j in M)} | peaks", ' '.join(f'{a:.0f}:{b:.2f}' for a, b in zip(px, pi)))
        for t in TOL:
            sh = [len(R.match(inr+o, px, t)) for o in rng.choice([-1,1],60)*rng.uniform(35,90,60)]
            tot[m, t] += [len(inr), len(R.match(inr, px, t)), np.mean(sh), len(px)]
print('\nobserved / by chance (shifted positions), % of the expected bands inside the measured range')
print('mineral      bands ' + ' '.join(f'{t:>9d}' for t in TOL))
def row(name, ms):
    S = {t: sum(tot[m, t] for m in ms) for t in TOL}
    print(f'{name:12s} {S[TOL[0]][0]:5.0f} ' + ' '.join(f'{100*S[t][1]/S[t][0]:4.0f}/{100*S[t][2]/S[t][0]:4.0f}' for t in TOL))
for m in T: row(m, [m])
row('all', list(T)); row('no brookite', [m for m in T if m != 'brookite'])
if len(sys.argv) > 1:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(len(T), 1, figsize=(13, 22))
    for a, m in zip(ax, T):
        ks = [k for k in store if store[k][0] == m]
        for n, k in enumerate(ks):
            _, g, y, px, f = store[k]; a.plot(g, y+n, lw=.7); a.plot(px, np.interp(px, g, y)+n, 'k.', ms=4); a.text(1500, n+.3, k, fontsize=7)
        for v in f: a.axvline(v, color='r', lw=.6, ls='--')
        a.set_xlim(30, 1700); a.set_title(m)
    plt.tight_layout(); plt.savefig(sys.argv[1], dpi=65)

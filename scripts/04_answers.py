"""Records for the site: literature.json, analyses.json (quick analyses returned to the database),
and answers.json (recorded LLM answers).
The texts were written by the LLM. Every number is computed here from the database."""
import json, sys
import numpy as np
sys.path.insert(0, 'scripts')
import raman as R
D = 'docs/data/'; L = lambda f: json.load(open(D + f))
S = {s['id']: s for s in L('spectra.json')['spectra']}; calc = L('calculated.json'); C = {m['id']: m for m in calc['materials']}
def dump(o, f): json.dump(o, open(D + f, 'w'), indent=1, ensure_ascii=False, allow_nan=False)
B = lambda k: np.array([b[0] for b in S[k]['bands']])
ids = lambda m: [k for k, s in S.items() if s['mineral'].startswith(m)]
near = lambda k, lo, hi: [float(x) for x in B(k) if lo <= x <= hi]
rng = lambda v, f='.0f': f'{min(v):{f}} to {max(v):{f}}'
def modes(name):
    r = json.load(open('raw/computed/matched.json'))['records'][name]; k = r['key_value_pairs']; f = R.num(k['frequencies_cm'])
    ev = lambda x: eval(x, {'None': None}) if isinstance(x, str) else x
    return {(l, round(float(f[b[0]]), 1)) for l, b in zip(ev(k['IRlabels']), ev(k['IRbands']))}
P = 'Socrates, G. (2001). Infrared and Raman Characteristic Group Frequencies. Wiley.'
lit = [dict(id=i, group=g, range=r, raman=ra, ir=ir, source=P, page=p) for i, g, r, ra, ir, p in [
    ('L1', 'carbonate', [1320, 1530], 'medium', 'very strong', 287), ('L2', 'carbonate', [1020, 1100], 'strong to medium', 'weak', 287),
    ('L3', 'carbonate', [670, 745], 'weak', 'variable', 287), ('L4', 'calcium carbonate', [870, 885], None, 'medium to strong', 277),
    ('L5', 'nitrate', [1015, 1070], 'strong', 'weak', 289), ('L6', 'nitrate', [700, 770], 'medium to weak', 'medium to weak', 289),
    ('L7', 'nitrate', [1280, 1520], 'medium to weak', 'very strong', 289)]]
dump(lit, 'literature.json')

# --- question 1: entry 3500275
X = '3500275'; cal = ids('Calcite'); fe = [k for k in ids('Dolomite') if 'Fe' in S[k]['formula']]; dol = '1000016'
def dist(k):
    p = R.match(B(X), B(k), 15); return len(p), float(np.mean([abs(B(k)[j] - B(X)[i]) for i, j in p]))
dc = [dist(k)[1] for k in cal]; dfe = [dist(k)[1] for k in fe]; dd = dist(dol)[1]
cb = [b[0] for b in C['mp-3953']['bands']]; db = [b[0] for b in C['mp-6459']['bands']]
# --- question 2: 1435
T2 = next(b for b in cb if b > 1400); inn = [k for k in cal if S[k]['range'][1] >= T2]; out = [k for k in cal if k not in inn]
obs = [near(k, 1420, 1450)[0] for k in inn]; assert len(obs) == len(inn)
# --- question 3: TiO2
Ti = {m: ids(m) for m in ('Anatase', 'Rutile', 'Brookite')}; al = sum(Ti.values(), []); test = good = 0
def score(a, b):
    lo, hi = max(S[a]['range'][0], S[b]['range'][0]) + 8, min(S[a]['range'][1], S[b]['range'][1]) - 8
    x, y = [np.array([p for p, h in S[q]['bands'] if lo < p < hi and h >= .03]) for q in (a, b)]
    return 2 * len(R.match(x, y, 8)) / max(len(x) + len(y), 1)
for k in al:
    o = [j for j in al if S[j]['sample'] != S[k]['sample']]
    if not any(S[j]['mineral'] == S[k]['mineral'] for j in o): continue
    test += 1; good += S[max(o, key=lambda j: score(k, j))]['mineral'] == S[k]['mineral']
col = lambda m, lo, hi: [x for k in Ti[m] for x in near(k, lo, hi)]
an, ru, br = col('Anatase', 385, 402), col('Rutile', 440, 455), col('Brookite', 240, 250)
for m, lo, hi in (('Anatase', 385, 402), ('Rutile', 440, 455), ('Brookite', 240, 250)): assert all(near(k, lo, hi) for k in Ti[m]), m
assert not col('Rutile', 385, 402) and not col('Anatase', 440, 455) and not col('Anatase', 240, 250) and not col('Rutile', 240, 250)
s1, s2 = [x for m, w in (('Anatase', (140, 150)), ('Brookite', (147, 155))) for x in [col(m, *w)]]
# --- question 4: 713
c7 = [b for b in cb if 650 < b < 750][0]; m7 = [near(k, 700, 730)[0] for k in cal]; assert len(m7) == len(cal)
d7 = [b for b in db if 650 < b < 750][0]; md7 = near(dol, 700, 740)[0]
oth = [(c, [near(k, c - 15, c + 15)[0] for k in cal if near(k, c - 15, c + 15)]) for c in cb if c != c7]
shift = {c: np.mean(v) - c for c, v in oth}
CAL0, DOL0 = 'icsd18166', 'icsd52149'
act = lambda i, lo, hi: [b[0] for b in C[i]['bands'] if lo < b[0] < hi][0]
n1m = np.mean([near(k, 1080, 1095)[0] for k in cal]); n3m = np.mean(obs)          # measured: symmetric and asymmetric stretching
hy = dict(c7=act(CAL0, 650, 750), d7=act(DOL0, 650, 750), n1=act(CAL0, 1050, 1150), n3=act(CAL0, 1400, 1600)); eit = [k for k in S if S[k]['mineral'] == 'Eitelite'][0]
eP, e0 = [act(i, 650, 750) for i in S[eit]['calculated']]; em = near(eit, 690, 730)[0]; assert S[eit]['calculated'][0].startswith('mp') and S[eit]['calculated'][1].startswith('icsd')
# --- question 5: 1749
wide = [k for k in cal if S[k]['range'][1] > 1760]; w = [near(k, 1740, 1760)[0] for k in wide]; assert len(w) == len(wide)
a2u = max(f for l, f in modes('mp-3953') if l == 'A2u'); n1 = np.mean([near(k, 1080, 1095)[0] for k in cal]); n4 = np.mean(m7)
a2u0 = [m['f'] for m in json.load(open(D + f'structures/{CAL0}.json'))['modes'] if m['label'] == 'A2u'][-1]
# --- question 6: nitrate
ni = ids('Nitrocalcite'); anh = [k for k in ni if S[k]['formula'] == 'Ca N2 O6']; hyd = [k for k in ni if k not in anh]
assert not [m for m in C.values() if m['formula'] in ('Ca N2 O6', 'Ca H8 N2 O10')]
n5 = [near(k, 1040, 1070)[0] for k in ni]; ba = max((b for b in C['mp-4396']['bands'] if 1000 < b[0] < 1100), key=lambda b: b[1])[0]
wat = [k for k in ni if near(k, 1630, 1660)]; assert set(wat) == set(hyd) | {'3500042'}
bn = [b[0] for b in C['mp-4396']['bands'] if 700 < b[0] < 730]; mn = [x for k in anh for x in near(k, 700, 770)]

ana = [
 dict(id='A1', question='q1', title='Distance between entry 3500275 and the other carbonates', origin='quick analysis, scripts/04_answers.py',
      method='Mean absolute difference between paired bands. Pairs: one to one, within 15 cm-1.', uses=[X] + cal + fe + [dol],
      result=f'Calcite: {rng(dc, ".1f")} cm-1 ({len(cal)} spectra). Iron-bearing dolomite: {rng(dfe, ".1f")} cm-1 ({len(fe)} spectra). Dolomite {dol}: {dd:.1f} cm-1.', label='not as expected'),
 dict(id='A2', question='q3', title='Recognition of the TiO2 phases by band positions', origin='quick analysis, scripts/04_answers.py',
      method='Each spectrum is compared with those of the other samples only. Bands above 3% of the strongest one, within 8 cm-1, in the common range.', uses=al,
      result=f'{good} of {test} spectra get the phase of their label. The {len(Ti["Rutile"])} rutile spectra are not tested, because they come from the same sample.', label='as expected'),
 dict(id='A3', question='q5', title='Origin of the calcite band near 1749 cm-1', origin='quick analysis, scripts/04_answers.py',
      method='Twice the position of the out-of-plane carbonate mode (A2u), and the sum of the two measured Raman bands.', uses=wide + ['mp-3953', CAL0, 'L4'],
      result=f'Twice the calculated mode: {2*a2u:.0f} cm-1 with PBEsol, {2*a2u0:.0f} with PBE0. Twice the infrared region of the handbook: 1740 to 1770 cm-1. Sum of the measured bands: {n1+n4:.0f} cm-1. Measured: {rng(w)} cm-1.', label='inconclusive'),
 dict(id='A4', question='q4', title='Second calculation of the carbonate bands, with the PBE0 functional', origin='calculation of Li et al. (2024), added to the database on 2026-12-31',
      method='The published PBE0 calculations of the same crystals are read. Their positions are compared with the PBEsol positions and with the measured bands.', uses=['mp-3953', CAL0, 'mp-6459', DOL0] + S[eit]['calculated'] + cal + [dol, eit],
      result=f'Band near 713 cm-1 of calcite: PBEsol {c7:.0f}, PBE0 {hy["c7"]:.0f}, measured {n4:.0f}. Dolomite: {d7:.0f}, {hy["d7"]:.0f}, {md7:.0f}. Eitelite: {eP:.0f}, {e0:.0f}, {em:.0f}. Two other calcite bands: {cb[3]:.0f}, {hy["n1"]:.0f}, {n1m:.0f}, and {T2:.0f}, {hy["n3"]:.0f}, {n3m:.0f}.', label='as expected')]
dump(ana, 'analyses.json')

exec(open('scripts/answers_text.py').read())       # Q: the questions, with their detailed answers
counts = dict(spectra=len(S), calculated=len(C), assignments=len(L('assignments.json')), analyses=len(ana), literature=len(lit), molecules=len(L('molecules.json')['materials']), gold=len(L('gold.json')['records']), ir=len(L('infrared.json')['bands']))
dump(dict(model='Claude Opus 5.6 (Anthropic)', date='2026-12-31', how='The same model acted as librarian and as analyzer, during the construction of the site. Its answers were recorded and edited into this form. The numbers were computed by a script from the database.', checked='Not yet checked by a chemist', counts=counts, items=Q), 'answers.json')
for q in Q:
    print('\n##', q['question'], '->', q['short']); [print(' -', p) for p in q['answer']]; [print('   *', s['effect'], '|', s['title'], '|', s['found'], '|', s['means']) for s in q['steps']]
for a in ana: print(a['id'], a['result'])

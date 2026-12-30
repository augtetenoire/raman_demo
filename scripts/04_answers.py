"""Records for the site: literature.json, analyses.json (quick analyses returned to the database),
phases.json (calculated phases used by the spectra) and answers.json (recorded LLM answers).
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
    r = json.load(open('raw/computed/targets.json'))[name]; k = r['key_value_pairs']; f = R.num(k['frequencies_cm'])
    ev = lambda x: eval(x, {'None': None}) if isinstance(x, str) else x
    return {(l, round(float(f[b[0]]), 1)) for l, b in zip(ev(k['IRlabels']), ev(k['IRbands']))}
P = 'Socrates, G. (2001). Infrared and Raman Characteristic Group Frequencies. Wiley.'
lit = [dict(id=i, group=g, range=r, raman=ra, ir=ir, source=P, page=p) for i, g, r, ra, ir, p in [
    ('L1', 'carbonate', [1320, 1530], 'medium', 'very strong', 287), ('L2', 'carbonate', [1020, 1100], 'strong to medium', 'weak', 287),
    ('L3', 'carbonate', [670, 745], 'weak', 'variable', 287), ('L4', 'calcium carbonate', [870, 885], None, 'medium to strong', 277),
    ('L5', 'nitrate', [1015, 1070], 'strong', 'weak', 289), ('L6', 'nitrate', [700, 770], 'medium to weak', 'medium to weak', 289),
    ('L7', 'nitrate', [1280, 1520], 'medium to weak', 'very strong', 289)]]
dump(lit, 'literature.json')
used = {i for s in S.values() for i in s['calculated']} | {'mp-4396'}
dump({'source': calc['source'], 'method': calc['method'], 'materials': [C[i] for i in sorted(used)]}, 'phases.json')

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
# --- question 5: 1749
wide = [k for k in cal if S[k]['range'][1] > 1760]; w = [near(k, 1740, 1760)[0] for k in wide]; assert len(w) == len(wide)
a2u = max(f for l, f in modes('calcite') if l == 'A2u'); n1 = np.mean([near(k, 1080, 1095)[0] for k in cal]); n4 = np.mean(m7)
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
      method='Twice the position of the out-of-plane carbonate mode (A2u), and the sum of the two measured Raman bands.', uses=wide + ['mp-3953', 'L4'],
      result=f'Twice the calculated mode: {2*a2u:.0f} cm-1. Twice the infrared region of the handbook: 1740 to 1770 cm-1. Sum of the measured bands: {n1+n4:.0f} cm-1. Measured: {rng(w)} cm-1.', label='inconclusive')]
dump(ana, 'analyses.json')

sp = lambda text, **w: dict(text=text, table='spectra', where=w); ca = lambda text, **w: dict(text=text, table='calculated', where=w); li = lambda text, **w: dict(text=text, table='literature', where=w)
Q = [
 dict(id='q1', question='Is entry 3500275 really dolomite?', short=f'Probably not. Its bands fit calcite.',
  plan=[sp('The entry itself', id=X), sp('All spectra labeled calcite', mineral='calcite'), sp('All spectra labeled dolomite', mineral='dolomite'), ca('Calculated calcite and dolomite', id=['mp-3953', 'mp-6459'])],
  points=[f'The bands of the entry differ from those of the {len(cal)} calcite spectra by only {rng(dc, ".1f")} cm-1 on average. The difference is {dd:.1f} cm-1 with dolomite entry {dol}, and {rng(dfe, ".1f")} cm-1 with the iron-bearing dolomites.',
   f'The calculations agree. The two lowest strong bands are measured at {B(X)[0]:.0f} and {B(X)[1]:.0f} cm-1. They are calculated at {cb[0]:.0f} and {cb[1]:.0f} for calcite, and at {db[0]:.0f} and {db[2]:.0f} for dolomite.',
   'The file gives the cell of dolomite. The spectrum and the label therefore disagree.'],
  strength='Strong for the spectrum, limited for the cause', limits='A wrong label, a calcite grain in a dolomite sample, or an exchange of files would give the same result. The database cannot separate these cases.',
  requests=[dict(type='Quick analysis', status='done', text='Compare the entry with all the carbonates.', result='A1'), dict(type='Measurement', status='open', text='X-ray diffraction on the sample, and Raman spectra on several grains.')]),
 dict(id='q2', question='Is the 1435 cm-1 band of calcite absent, or not measured?', short='Not measured in most spectra. It is present each time the range includes it.',
  plan=[sp('Calcite spectra whose range includes 1435 cm-1', mineral='calcite', covers=1435), sp('All calcite spectra', mineral='calcite'), ca('Calculated calcite', id=['mp-3953']), li('Carbonate regions in the handbook', group='carbonate')],
  points=[f'The calculation predicts a Raman-active band at {T2:.0f} cm-1. The handbook also gives a carbonate region from 1320 to 1530 cm-1.',
   f'{len(out)} of the {len(cal)} spectra stop at {rng([S[k]["range"][1] for k in out])} cm-1. They say nothing about this band.',
   f'The {len(inn)} other spectra include this region, and all {len(inn)} show a band at {rng(obs)} cm-1.'],
  strength='Strong', limits=f'The band is weak, at most {100*max(b[1] for k in inn for b in S[k]["bands"] if 1420 <= b[0] <= 1450):.0f}% of the strongest band. A noisy spectrum could hide it.',
  requests=[dict(type='Measurement', status='open', text=f'Extend the {len(out)} short spectra to at least 1500 cm-1, if the samples still exist.')]),
 dict(id='q3', question='Can Raman distinguish rutile, anatase and brookite?', short='Yes for anatase and brookite in these data. Rutile looks distinct, although it is tested on one sample only.',
  plan=[sp('All TiO2 spectra', formula='O2 Ti'), ca('Calculated TiO2 phases', formula='O2 Ti')],
  points=[f'Each phase has a band that the two others do not show here: {rng(an)} cm-1 for anatase, {rng(ru)} for rutile, and {rng(br)} for brookite.' if not col('Brookite', 385, 402) else '',
   f'In a blind comparison between samples, {good} of {test} spectra get the phase of their label.',
   f'One band alone can mislead. The strong low band is at {rng(s1)} cm-1 in anatase and at {rng(s2)} in brookite.'],
  strength='Strong for anatase and brookite, limited for rutile', limits='The three rutile spectra come from the same commercial powder. Mixtures of phases are not tested.',
  requests=[dict(type='Quick analysis', status='done', text='Blind comparison of the TiO2 spectra.', result='A2'), dict(type='Measurement', status='open', text='Rutile spectra from other samples, and mixtures of known composition.')]),
 dict(id='q4', question='Why is the 713 cm-1 band of calcite far from its calculated position?', short='The gap probably comes from the calculation, not from the measurement.',
  plan=[sp('Calcite spectra with a band near 713 cm-1', mineral='calcite', band=[713, 5]), sp('Dolomite spectra', mineral='dolomite'), ca('Calculated calcite and dolomite', id=['mp-3953', 'mp-6459']), li('Carbonate regions in the handbook', group='carbonate')],
  points=[f'The band is calculated at {c7:.0f} cm-1. The {len(cal)} spectra place it at {rng(m7)} cm-1, with several lasers and instruments. The measurement is reproducible.',
   f'The same gap appears in dolomite: {d7:.0f} cm-1 calculated, {md7:.0f} measured in entry {dol}.',
   'The other bands of calcite are closer. Their mean shifts are ' + ', '.join(f'{v:+.0f}' for v in shift.values()) + ' cm-1.',
   'The handbook region for carbonates, 670 to 745 cm-1, includes both values. It cannot decide between them.'],
  strength='Moderate', limits='The calculation is harmonic and uses one functional (PBEsol). The database cannot tell which approximation causes the gap.',
  requests=[dict(type='Calculation', status='open', text='Calcite with a second functional, and an estimate of the anharmonic shift of this mode.')]),
 dict(id='q5', question='What could the calcite band near 1749 cm-1 be?', short='Possibly the overtone of a carbonate mode that is not active in Raman. This is not proven.',
  plan=[sp('Calcite spectra with a band near 1749 cm-1', mineral='calcite', band=[1749, 10]), ca('Calculated calcite', id=['mp-3953']), li('Calcium carbonate in the handbook', group='calcium carbonate')],
  points=[f'All {len(wide)} spectra that include this region show the band, at {rng(w)} cm-1. It is reproducible.',
   f'No calculated Raman-active mode lies above {max(cb):.0f} cm-1. The band is therefore unlikely to be a fundamental of calcite.',
   f'Calcium carbonate has an infrared band at 870 to 885 cm-1. Twice this value gives 1740 to 1770 cm-1, which includes the measured band. The overtone of this non-degenerate mode is allowed in Raman.',
   f'The calculated mode is at {a2u:.0f} cm-1. Twice this value is only {2*a2u:.0f} cm-1, so the calculation does not confirm the assignment.'],
  strength='Moderate', limits=f'The sum of the bands near {n4:.0f} and {n1:.0f} cm-1 gives {n1+n4:.0f} cm-1, which fits less well. Other combinations were not tested.',
  requests=[dict(type='Quick analysis', status='done', text='Compare the band with overtones and sums.', result='A3'), dict(type='Calculation', status='open', text='Second-order Raman spectrum of calcite.'), dict(type='Measurement', status='open', text='Calcite enriched in carbon-13 or oxygen-18, to follow the shift of the band.')]),
 dict(id='q6', question='Which calculation is missing for nitrocalcite?', short='Both forms of calcium nitrate, starting with the anhydrous one.',
  plan=[sp('All nitrocalcite spectra', mineral='nitrocalcite'), ca('Calcium nitrate, anhydrous or hydrated', formula=['Ca N2 O6', 'Ca H8 N2 O10']), ca('Closest calculated nitrate, same space group', id=['mp-4396']), li('Nitrate regions in the handbook', group='nitrate')],
  points=[f'The database has {len(anh)} spectra labeled anhydrous and {len(hyd)} labeled tetrahydrate. None of the {len(C)} calculated materials has either formula.',
   f'The handbook supports the strongest band as a nitrate vibration: {rng(n5)} cm-1 measured, for a region from 1015 to 1070 cm-1.',
   f'Barium nitrate has the same space group as the anhydrous form. Its strongest band in this region is calculated at {ba:.0f} cm-1. It is only an analogy, because the cation is different.',
   f'Entry 3500042 is labeled anhydrous. It shows a weak band at {near("3500042", 1630, 1660)[0]:.0f} cm-1, as both tetrahydrates do. The other anhydrous entry does not. Water in the sample is one possible origin.'],
  strength='Strong for the missing data, limited for the water', limits='The role of water is general chemical knowledge. No record of the database proves it.',
  requests=[dict(type='Calculation', status='open', text='Raman spectrum of anhydrous Ca(NO3)2, space group 205, then of the tetrahydrate, space group 14.'), dict(type='Measurement', status='open', text='Entry 3500042 again, on a dried sample, up to 3800 cm-1.')])]
assert all(p for q in Q for p in q['points'])
dump(dict(model='Claude Opus 5.6 (Anthropic)', date='2026-12-30', how='The same model acted as librarian and as analyzer, during the construction of the site. Its answers were recorded and edited into this form. The numbers were computed by a script from the database.', checked='Not yet checked by a chemist', items=Q), 'answers.json')
for q in Q:
    print('\n##', q['question'], '->', q['short']); [print(' -', p) for p in q['points']]; print('  limits:', q['limits'])
for a in ana: print(a['id'], a['result'])

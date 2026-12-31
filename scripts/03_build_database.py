"""Build the public database in docs/data/ from the downloaded files (about 1 min).
spectra.json     one record per measured spectrum: source, conditions, range, observed bands
curves/<id>.json the measured curve
calculated.json  all calculated crystals (PBEsol and PBE0): Raman-active or unknown modes
molecules.json   calculated aromatic molecules: strongest Raman and infrared bands
phases.json      the calculations that have a measured spectrum, preloaded by the site
assignments.json interpretation, kept apart from the observations, with author and method
raw/computed/matched.json (not public): complete records of these calculations, for 05_structures.py"""
import collections, json, os, re, sys, zipfile
from functools import reduce
from math import gcd
import numpy as np
from ase.data import chemical_symbols as S
sys.path.insert(0, 'scripts')
import raman as R, sources as Q
from sources import hill
OUT = 'docs/data/'; TOL = 30.; VOL = .10; LOW = 30.  # LOW: below it, the line of the laser dominates
# VOL: largest relative difference of volume between the file and the calculation
os.makedirs(OUT + 'curves', exist_ok=True)
def dump(o, f): json.dump(o, open(OUT + f, 'w'), separators=(',', ':'), ensure_ascii=False, allow_nan=False)
def curve(k, x, y):
    st = max(1, int(np.ceil(len(x) / 2500)))
    dump({'id': k, 'points_kept': f'1 of {st}', 'x': [round(float(v), 1) for v in x[::st]], 'y': [float(f'{v:.4g}') for v in y[::st]]}, f'curves/{k}.json')
def bandlist(px, pi): return [[float(a), round(float(b), 3)] for a, b in zip(px, pi)]

# --- calculated crystals, PBEsol
db = json.load(zipfile.ZipFile('raw/computed/Computational_Raman_Database_v1.0.1.zip').open('crd.json'))
calc, skipped, raw = [], [], {}
for i, r in db.items():
    if not isinstance(r, dict) or 'numbers' not in r: continue
    k = r['key_value_pairs']
    try:
        c = collections.Counter(S[z] for z in r['numbers']['__ndarray__'][2]); g = reduce(gcd, c.values())
        B = [b for b in R.bands(r) if b['act'] != 0]; m = re.search(r'^(.*) \((\d+)\)$', k['spacegroup'])
        calc.append({'id': k['mpid'], 'method': 'PBEsol', 'formula': hill({e: n // g for e, n in c.items()}), 'sg': int(m[2]), 'sg_name': m[1],
                     'vol_fu': round(float(r['data']['volume']) / g, 2),
                     'bands': [[round(b['f'], 1), None if np.isnan(b['I']) else round(b['I'], 4), b['act'], b['deg']] for b in B]})
        raw[k['mpid']] = r
    except Exception as e: skipped.append((k.get('mpid', i), type(e).__name__, str(e)[:60]))
del db
names = {c['sg']: c['sg_name'] for c in calc}; print('PBEsol', len(calc), 'skipped', len(skipped), skipped[:5])

# --- calculated crystals, PBE0
low = []
for r in Q.pbe0():
    if 'error' in r: skipped.append((r['id'], r['error'])); continue
    M = [m for m in r['modes'] if m['raman'] and m['f'] > 5]; top = max([m['ram'] for m in M] or [1]) or 1
    if any(m['f'] < -5 for m in r['modes']): low.append(r['id'])
    calc.append({'id': r['id'], 'method': 'PBE0', 'formula': r['formula'], 'sg': r['sg'], 'sg_name': names.get(r['sg'], '?'), 'vol_fu': round(r['vol_fu'], 2),
                 'bands': [[round(m['f'], 1), round(m['ram'] / top, 4), 1, m['last'] - m['first'] + 1] for m in M]})
print('PBE0', sum(c['method'] == 'PBE0' for c in calc), 'not read', [s for s in skipped if str(s[0]).startswith('icsd')], 'with an imaginary mode', low)
SRC = {'PBEsol': {'citation': 'Bagheri, M., & Komsa, H.-P. (2023). Scientific Data, 10, 80.', 'doi': '10.1038/s41597-023-01988-5', 'data': 'https://doi.org/10.24435/materialscloud:pg-h3', 'license': 'CC BY 4.0'},
       'PBE0': {'citation': 'Li et al. (2024). Scientific Data, 11, 105.', 'doi': '10.1038/s41597-024-02924-x', 'data': 'https://github.com/caneparesearch/project_Raman', 'license': 'CC BY 4.0'}}
dump({'source': SRC, 'method': 'Harmonic, perfect crystal, non-resonant. Intensity: powder average near 300 K, relative to the strongest band.',
      'band_fields': ['position_cm-1', 'relative_intensity', 'raman_active (1 yes, -1 unknown)', 'degeneracy'], 'materials': calc}, 'calculated.json')

spectra, assign, used = [], [], {}
def pairs(k, px, c, g):
    """Only the modes inside the measured range. Among equal solutions, the pairs that keep the order of the bands."""
    f = np.array([b[0] for b in c['bands'] if float(g[0]) <= b[0] <= float(g[-1])]); M = R.match(f, px, TOL)
    for i, j in zip(sorted(i for i, _ in M), sorted(j for _, j in M)):
        assign.append({'spectrum': k, 'band': float(px[j]), 'proposal': f"calculated mode {f[i]:.1f} cm-1 of {c['id']}", 'difference': round(float(px[j] - f[i]), 1),
                       'author': 'automatic', 'method': f'nearest calculated mode, one to one, within {TOL:.0f} cm-1, position only'})

# --- measured: Raman Open Database
byphase = collections.defaultdict(list)
for c in calc: byphase[c['formula'], c['sg']].append(c)
texts = {}
for z in sorted(os.listdir('raw/rod')):
    if z.endswith('.zip'):
        Z = zipfile.ZipFile('raw/rod/' + z)
        for n in Z.namelist():
            if n.endswith('.rod'): texts.setdefault(n[:-4], Z.read(n).decode('utf8', 'replace'))
FLAGS = {'3500275': 'Label to check: the bands fit the calcite spectra better than dolomite entry 1000016. Possible wrong label or wrong sample, not proven.'}
def LIC(t):
    t = re.sub(r'[#\s]+', ' ', t)
    return ('Public domain (statement in the file)' if 'placed in the public domain' in t else
            'Reuse with attribution to the article (statement in the file)' if 'proper attribution is given' in t else 'not stated in the file')
def number(v):
    m = re.match(r'[\d.]+', v or ''); return float(m[0]) if m else None
def value(t, q):
    v = R.tag(t, q); return None if v in (None, '?', '.', ';') else v
left, novol, removed = [], 0, 0
for k, s in sorted(R.read_rod().items()):
    t = texts[k]; T = lambda q: value(t, q); D = '_raman_measurement_device.'
    if T('_raman_determination_method') == 'theoretical': left.append((k, 'theoretical')); continue
    if len(s['x']) < 50: left.append((k, 'fewer than 50 points')); continue
    start = float(s['x'][0]); keep = s['x'] >= LOW; s['x'], s['y'] = s['x'][keep], s['y'][keep]
    try: px, pi, g, y = R.peaks(s['x'], s['y'])
    except Exception as e: left.append((k, type(e).__name__)); continue
    au = re.search(r'_publ_author_name\n((?:\s*[\'"].*[\'"]\s*\n)+)', t); ti = re.search(r'_publ_section_title\s*\n;\s*\n(.*?)\n;', t, re.S)
    z, vol = number(T('_cell_formula_units_Z')), number(T('_cell_volume')); form = s['formula'] if s['formula'] not in ('?', None) else None
    cand = byphase.get((form, s['sg']), []); v = vol / z if z and vol else None
    if cand and v:                                   # same formula and space group, and a close volume
        ok = [c for c in cand if abs(c['vol_fu'] / v - 1) <= VOL]; removed += len(ok) < len(cand)
        cand = sorted(ok, key=lambda c: (c['method'] == 'PBE0', abs(c['vol_fu'] - v)))
    elif cand: novol += 1; cand = sorted(cand, key=lambda c: c['method'] == 'PBE0')
    mineral = T('_chemical_name_mineral')
    note = [f'The file starts at {start:.0f} cm-1. The part below {LOW:.0f} cm-1 is not used, because the line of the laser is there.'] if start < 0 else []
    if sum(c['method'] == 'PBEsol' for c in cand) > 1: note.append('Several calculated crystals have this formula and this space group. The one of this sample is not known. The first is shown, and the others can be chosen.')
    name = mineral.capitalize() if mineral else T('_chemical_name_common') or T('_chemical_name_systematic') or (form or 'Unnamed').replace(' ', '')
    if re.match(r'[a-z]{3}', name): name = name[0].upper() + name[1:]
    spectra.append({'id': k, 'kind': 'mineral', 'mineral': name, 'note': ' '.join(note) or None, 'formula': form or '', 'sg': s['sg'],
        'sg_name': T('_symmetry_space_group_name_H-M'), 'sample': (T('_chemical_compound_source') or '').split("'")[0], 'laser_nm': number(s['nm']),
        'device': T(D + 'model'), 'place': T(D + 'location'), 'resolution': T(D + 'resolution'),
        'temperature_K': T('_raman_measurement.temperature'), 'baseline_corrected': T('_raman_measurement.baseline_correction'),
        'range': [float(g[0]), float(g[-1])], 'bands': bandlist(px, pi), 'calculated': [c['id'] for c in cand], 'flag': FLAGS.get(k),
        'authors': re.findall(r'[\'"](.+)[\'"]', au[1]) if au else [], 'title': re.sub(r'\s+', ' ', ti[1]).strip() if ti else None,
        'journal': T('_journal_name_full'), 'year': T('_journal_year'), 'license': LIC(t), 'url': f'https://solsa.crystallography.net/rod/{k}.html'})
    curve(k, s['x'], s['y'])
    if cand: pairs(k, px, cand[0], g)
    for c in cand: used.setdefault(c['id'], (c, name))
print('ROD', len(spectra), 'left out', left, 'matched', sum(bool(s['calculated']) for s in spectra), 'matched without a volume', novol, 'spectra with a candidate removed by the volume rule', removed)

# --- measured: solvents and reagents
SAME = 'Two names, one compound: 4-methyl-2-pentanone and methyl isobutyl ketone are the same molecule. The source lists them as two compounds, and their spectra are almost identical.'
blank = dict(sg=None, sg_name=None, place=None, resolution=None, temperature_K=None, baseline_corrected=None)
for n, s in enumerate(Q.solvents(), 1):
    k = f'SOL{n:02d}'; px, pi, g, y = R.peaks(s['x'], s['y'], nsig=8, local=True); found = len(R.match(np.array(s['table']), px, 5)); flag = None
    if s['name'] == 'Tetrahydrofuran': flag = f'Published list to check: the list of bands given by the source for tetrahydrofuran is the same as for formic acid. Only {found} of its {len(s["table"])} bands is found in this spectrum. The spectrum is kept, and that list is not used.'
    if s['name'] in ('4-Methyl-2-pentanone', 'Methyl isobutyl ketone'): flag = SAME
    print('  ', k, s['name'], s['n'], 'of', s['total'], 'bands', len(px), 'above 3150:', int((px > 3150).sum()), 'published', len(s['table']), 'found', found)
    spectra.append({'id': k, 'kind': 'solvent', 'mineral': s['name'], 'formula': s['formula'], **blank, 'sample': f"{s['product']}, assay {s['assay']}%", 'laser_nm': None, 'device': 'Raman Rxn2',
        'range': [float(g[0]), float(g[-1])], 'bands': bandlist(px, pi), 'calculated': [], 'flag': flag,
        'note': f"Median of {s['n']} spectra out of {s['total']}. The others have less than half of the highest signal.",
        'authors': ['Flanagan, A. R.', 'Glavin, F. G.'], 'title': 'Open-source Raman spectra of chemical compounds for active pharmaceutical ingredient development',
        'journal': 'Scientific Data', 'year': '2025', 'license': 'CC BY 4.0', 'url': 'https://doi.org/10.1038/s41597-025-04848-6'})
    curve(k, s['x'], s['y'])

# --- aromatic molecules
z = zipfile.ZipFile(Q.PAH); mol = []; info = {}
TITLE = 'Harmonic infrared and Raman spectra of fused polycyclic aromatic hydrocarbon isomers with one to ten rings'
def best(g, v, w=6):
    """Strongest bands. Vibrations closer than 1 cm-1 are added, as for equal frequencies by symmetry."""
    G = []
    for j in np.argsort(g):
        if G and g[j] - G[-1][0] < 1: G[-1][1] += v[j]
        else: G.append([float(g[j]), float(v[j])])
    top = max(q[1] for q in G); return sorted([round(a, 1), round(b / top, 3)] for a, b in sorted(G, key=lambda q: -q[1])[:w] if b > .002 * top)
for r in Q.pah_list(z):
    i = r['molecule_id'].replace('_T_', '_'); n = collections.Counter()
    for e, q in re.findall(r'([A-Z][a-z]?)(\d*)', r['stoichiometry']): n[e] += int(q or 1)
    g, a, b = Q.pah_bands(z, i)
    info[i] = {'id': i, 'method': 'B3LYP', 'formula': hill(n), 'rings': int(r['n_rings']), 'shape': r['topology'].replace('_', ' ')}
    mol.append({**info[i], 'raman': best(g, a), 'ir': best(g, b)})
dump({'source': {'citation': TITLE + ' (2026). Zenodo.', 'data': 'https://zenodo.org/records/20448730', 'license': 'CC BY 4.0'},
      'method': 'B3LYP-D3(BJ)/def2-TZVP, isolated molecule, harmonic. Positions multiplied by 0.979 below 2000 cm-1 and 0.9671 above, as recommended by the source. Six strongest bands.', 'materials': mol}, 'molecules.json')
for i, file, day, x, y in Q.pah_measured(z):
    k = i.replace('PAH_', 'EXP_'); px, pi, g, _ = R.peaks(x, y); f, a, b = Q.pah_bands(z, i)
    c = {**info[i], 'sg': None, 'sg_name': None, 'bands': [[round(float(f[j]), 1), round(float(a[j]), 4), 1, 1] for j in np.argsort(f) if a[j] > .002]}
    name = f"{info[i]['formula'].replace(' ', '')}, {info[i]['rings']} rings"; used[i] = (c, name)
    spectra.append({'id': k, 'kind': 'aromatic', 'mineral': name, 'formula': info[i]['formula'], **blank, 'sample': 'not described in the file', 'laser_nm': 785.0, 'device': 'JASCO NRS-4500',
        'range': [float(g[0]), float(g[-1])], 'bands': bandlist(px, pi), 'calculated': [i], 'flag': None, 'note': f'File {file}, dated {day}.',
        'authors': ['Authors of the Zenodo record 20448730'], 'title': TITLE, 'journal': 'Zenodo', 'year': '2026', 'license': 'CC BY 4.0', 'url': 'https://zenodo.org/records/20448730'})
    curve(k, x, y); pairs(k, px, c, g)

dump({'source': 'Given for each spectrum: article or record, license, address.', 'band_method': 'Bands found automatically on the curve after baseline removal. Position in cm-1, height relative to the strongest band.', 'spectra': spectra}, 'spectra.json')
dump(assign, 'assignments.json')
if 'mp-4396' not in used: used['mp-4396'] = (next(c for c in calc if c['id'] == 'mp-4396'), 'Barium nitrate')
dump({'source': SRC, 'materials': [{**c, 'name': n} for c, n in used.values()]}, 'phases.json')
json.dump({'names': {i: n for i, (c, n) in used.items()}, 'records': {i: raw[i] for i in used if i in raw}}, open('raw/computed/matched.json', 'w'))
ids = {s['id'] for s in spectra}; assert len(ids) == len(spectra)
print('curves without a record', [f for f in os.listdir(OUT + 'curves') if f[:-5] not in ids])
print('spectra', len(spectra), collections.Counter(s['kind'] for s in spectra), 'phases', collections.Counter(c['method'] for c, _ in used.values()), 'molecules', len(mol), 'assignments', len(assign))

"""Build the public database in docs/data/ from the downloaded files (about 1 min).
spectra.json     one record per measured spectrum: source, conditions, range, observed bands
curves/<id>.json the measured curve
calculated.json  all calculated materials: Raman-active or unknown modes
assignments.json interpretation, kept apart from the observations, with author and method"""
import collections, json, os, re, sys, zipfile
from functools import reduce
from math import gcd
import numpy as np
from ase.data import chemical_symbols as S
sys.path.insert(0, 'scripts')
import raman as R
OUT = 'docs/data/'; TOL = 30.
os.makedirs(OUT + 'curves', exist_ok=True)
def dump(o, f): json.dump(o, open(OUT + f, 'w'), separators=(',', ':'), ensure_ascii=False, allow_nan=False)
def hill(c):
    k = sorted(c); k = (['C'] if 'C' in c else []) + (['H'] if 'C' in c and 'H' in c else []) + [x for x in k if not ('C' in c and x in 'CH')]
    return ' '.join(x + (str(c[x]) if c[x] > 1 else '') for x in k)

# --- calculated materials
db = json.load(zipfile.ZipFile('raw/computed/Computational_Raman_Database_v1.0.1.zip').open('crd.json'))
calc, skipped = [], []
for i, r in db.items():
    if not isinstance(r, dict) or 'numbers' not in r: continue
    k = r['key_value_pairs']
    try:
        c = collections.Counter(S[z] for z in r['numbers']['__ndarray__'][2]); g = reduce(gcd, c.values())
        B = [b for b in R.bands(r) if b['act'] != 0]
        m = re.search(r'^(.*) \((\d+)\)$', k['spacegroup'])
        calc.append({'id': k['mpid'], 'formula': hill({e: n // g for e, n in c.items()}), 'sg': int(m[2]), 'sg_name': m[1],
                     'vol_fu': round(float(r['data']['volume']) / g, 2),
                     'bands': [[round(b['f'], 1), None if np.isnan(b['I']) else round(b['I'], 4), b['act'], b['deg']] for b in B]})
    except Exception as e: skipped.append((k.get('mpid', i), type(e).__name__, str(e)[:60]))
del db
print('calculated', len(calc), 'skipped', len(skipped), collections.Counter(x[1:] for x in skipped).most_common(6))
dump({'source': {'citation': 'Bagheri, M., & Komsa, H.-P. (2023). High-throughput computation of Raman spectra from first principles. Scientific Data, 10, 80.',
      'doi': '10.1038/s41597-023-01988-5', 'data': 'https://doi.org/10.24435/materialscloud:pg-h3', 'license': 'CC BY 4.0'},
      'method': 'DFT (PBEsol), harmonic, perfect crystal, non-resonant. Intensity: powder average at 300 K, relative to the strongest band.',
      'band_fields': ['position_cm-1', 'relative_intensity', 'raman_active (1 yes, -1 unknown)', 'degeneracy'], 'materials': calc}, 'calculated.json')

# --- measured spectra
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
spectra, assign = [], []
for k, s in sorted(R.read_rod().items()):
    t = texts[k]; T = lambda q: R.tag(t, q); D = '_raman_measurement_device.'
    px, pi, g, y = R.peaks(s['x'], s['y'])
    au = re.search(r'_publ_author_name\n((?:\s*[\'"].*[\'"]\s*\n)+)', t); ti = re.search(r'_publ_section_title\s*\n;\s*\n(.*?)\n;', t, re.S)
    z, vol = T('_cell_formula_units_Z'), T('_cell_volume')
    cand = byphase.get((s['formula'], s['sg']), [])
    spectra.append({'id': k, 'mineral': s['mineral'].capitalize(), 'formula': s['formula'], 'sg': s['sg'],
        'sg_name': T('_symmetry_space_group_name_H-M'), 'sample': (s['source'] or '').split("'")[0], 'laser_nm': float(s['nm']),
        'device': T(D + 'model'), 'place': T(D + 'location'), 'resolution': T(D + 'resolution'),
        'temperature_K': T('_raman_measurement.temperature'), 'baseline_corrected': T('_raman_measurement.baseline_correction'),
        'range': [float(g[0]), float(g[-1])], 'bands': [[float(a), round(float(b), 3)] for a, b in zip(px, pi)],
        'calculated': [c['id'] for c in cand], 'flag': FLAGS.get(k),
        'authors': re.findall(r'[\'"](.+)[\'"]', au[1]) if au else [], 'title': re.sub(r'\s+', ' ', ti[1]).strip() if ti else None,
        'journal': T('_journal_name_full'), 'year': T('_journal_year'), 'license': LIC(t), 'url': f'https://solsa.crystallography.net/rod/{k}.html'})
    st = max(1, int(np.ceil(1 / max(np.median(np.diff(s['x'])), 1e-6)))) if len(s['x']) > 3000 else 1
    dump({'id': k, 'points_kept': f'1 of {st}', 'x': [round(float(v), 1) for v in s['x'][::st]], 'y': [float(f'{v:.4g}') for v in s['y'][::st]]}, f'curves/{k}.json')
    for c in cand:
        f = np.array([b[0] for b in c['bands']])
        for i, j in R.match(f, px, TOL):
            assign.append({'spectrum': k, 'band': float(px[j]), 'proposal': f"calculated mode {f[i]:.1f} cm-1 of {c['id']}", 'difference': round(float(px[j] - f[i]), 1),
                           'author': 'automatic', 'method': f'nearest calculated mode, one to one, within {TOL:.0f} cm-1, position only'})
dump({'source': {'citation': 'Raman Open Database (ROD)', 'url': 'https://solsa.crystallography.net/rod/', 'license': 'given for each spectrum'},
      'band_method': 'Bands found automatically on the curve after baseline removal. Position in cm-1, height relative to the strongest band.', 'spectra': spectra}, 'spectra.json')
dump(assign, 'assignments.json')
print('spectra', len(spectra), 'with a calculated phase', sum(bool(s['calculated']) for s in spectra), 'assignments', len(assign))
for key, v in collections.Counter((s['mineral'], s['formula'], s['sg'], tuple(s['calculated'])) for s in spectra).items(): print(v, key)
print('header statement present in', sum('public domain' in t for t in texts.values()), 'of', len(texts))

"""Items of the page "Check values", and error of the extraction for each type of source (about 20 s).
Output: docs/data/check.json. Input: docs/data/spectra.json, the curves, and the archives of raw/rod/ and raw/solvent/.
Each item shows a part of a real source and one extracted value.
truth: yes, no, or null when the answer is not known. origin: script (value of the database), published (list of the source),
altered (changed on purpose for the test)."""
import io, json, re, zipfile, glob, sys
import numpy as np
sys.path.insert(0, 'scripts')
import raman as R
D = 'docs/data/'; S = {s['id']: s for s in json.load(open(D + 'spectra.json'))['spectra']}; rng = np.random.default_rng(7); items = []
def add(**k): items.append(dict(id=f'C{len(items) + 1:02d}', **k))
curve = lambda i: json.load(open(f'{D}curves/{i}.json'))
def reader(truth): return ('yes' if rng.random() < .7 else 'no') if truth is None else None   # second reader, simulated, for the unknown cases only

# --- charts: a band found by the script on a measured curve
def chart(s, v, truth, origin, note): add(type='chart', spectrum=s['id'], name=s['mineral'], value=round(float(v)), window=[max(s['range'][0], v - 70), min(s['range'][1], v + 70)], truth=truth, origin=origin, second=reader(truth), note=note)
def shape(s, v):
    """Height of the curve at v, and largest height within 6 cm-1, both relative to the window."""
    c = curve(s['id']); x, y = np.array(c['x']), np.array(c['y']); k = abs(x - v) <= 70; x, y = x[k], y[k]; y = (y - y.min()) / np.ptp(y); return float(np.interp(v, x, y)), float(y[abs(x - v) <= 6].max())
pool = [s for s in S.values() if s['kind'] == 'mineral' and not s['flag'] and len(s['bands']) > 3]; seen = set()
for s in rng.permutation(np.array(pool, object)):
    if s['mineral'] in seen: continue
    P = [b[0] for b in s['bands']]; n = {t: sum(i['type'] == 'chart' and i['origin'] == o and (i['truth'] is None) == (t == 'weak') for i in items) for t, o in (('clear', 'script'), ('altered', 'altered'), ('weak', 'script'))}
    inside = lambda v: s['range'][0] + 70 < v < s['range'][1] - 70
    clear = [p for p, h in s['bands'] if h > .4 and inside(p) and min(abs(p - q) for q in P if q != p) > 40 and shape(s, p)[0] > .9]
    weak = [p for p, h in s['bands'] if .01 <= h <= .025 and inside(p) and min(abs(p - q) for q in P if q != p) > 30]
    if clear and n['clear'] < 8: chart(s, clear[0], 'yes', 'script', 'The mark is at the top of a clear band.'); seen.add(s['mineral'])
    elif clear and n['altered'] < 8:
        for d in rng.permutation([-35, -30, 30, 35]):
            v = clear[0] + d
            if min(abs(v - q) for q in P) >= 20 and shape(s, v)[1] < .1: chart(s, v, 'no', 'altered', f'The script found this band at {clear[0]:.0f} cm-1. The value was changed on purpose, to test the reader.'); seen.add(s['mineral']); break
    elif weak and n['weak'] < 10: chart(s, weak[0], None, 'script', 'The band is weak. Nobody knows the right answer with certainty, so a second reader is needed.'); seen.add(s['mineral'])
thf = next(s for s in S.values() if s['mineral'] == 'Tetrahydrofuran')
z = zipfile.ZipFile('raw/solvent/27931131.zip'); import openpyxl
rows = [r for r in openpyxl.load_workbook(io.BytesIO(z.read('API_Product_Information.xlsx')), read_only=True).worksheets[0].iter_rows(values_only=True) if r[0]]; head, rows = rows[0], rows[1:]
pub = [float(q) for q in re.findall(r'\d+', next(r for r in rows if r[0].strip() == 'Tetrahydrofuran')[5])]
for v in [v for v in pub if min(abs(v - b[0]) for b in thf['bands']) > 25 and thf['range'][0] + 70 < v < 3000 and shape(thf, v)[1] < .35][:3]:
    chart(thf, v, 'no', 'published', 'Real case. The source publishes this band for tetrahydrofuran. Its list is the same as the list of formic acid, and the measured curve shows no band there.')

# --- text: a field read in a file of the Raman Open Database
tx = {}
for f in sorted(glob.glob('raw/rod/*.zip')):
    Z = zipfile.ZipFile(f)
    for n in Z.namelist():
        if n.endswith('.rod'): tx.setdefault(n[:-4], Z.read(n).decode('utf8', 'replace'))
V = '_raman_measurement_device.'; FIELD = [('laser_nm', 'Wavelength of the laser', V + 'excitation_laser_wavelength', 'nm'), ('resolution', 'Resolution', V + 'resolution', 'cm-1'), ('device', 'Instrument', V + 'model', ''), ('sample', 'Sample', '_chemical_compound_source', '')]
def lines(i, q):
    l = tx[i].splitlines(); n = next(k for k, a in enumerate(l) if a.startswith(q)); a = max(0, n - 2); return [q[:110] for q in l[a:n + 3]], n - a
def text(i, name, q, v, truth, origin, note): show, at = lines(i, q); add(type='text', spectrum=i, name=S[i]['mineral'], field=name, value=str(v), lines=show, line=at, truth=truth, origin=origin, second=None, note=note)
ok = [s for s in S.values() if s['kind'] == 'mineral' and s['device'] and s['laser_nm'] and not any('__' in a or "'_" in a for a in lines(s['id'], V + 'model')[0])]; pick = rng.permutation(np.array(ok, object))
for n, s in enumerate(pick[:6]): k, name, q, u = FIELD[n % 3]; v = s[k]; text(s['id'], name, q, f'{v:g} {u}'.strip() if isinstance(v, float) else f'{v} {u}'.strip().replace('cm-1', 'cm-1'), 'yes', 'script', 'The value is the same as in the file.')
for n, s in enumerate(pick[6:13]):
    if n % 2: text(s['id'], 'Resolution', V + 'resolution', f"{int(float(s['resolution'])) + 3} cm-1", 'no', 'altered', f"The file says {s['resolution']}. The value was changed on purpose, to test the reader.")
    else: w = 780 if s['laser_nm'] < 600 else 532; text(s['id'], 'Wavelength of the laser', V + 'excitation_laser_wavelength', f'{w} nm', 'no', 'altered', f"The file says {s['laser_nm']:g}. The value was changed on purpose, to test the reader.")

# Error of the first version of the script, for these four fields. The reference is the first value of the line, read by a second, independent rule.
def first(t, q):
    m = re.search(r'^' + re.escape(q) + r'\s+(.+)$', t, re.M); v = m[1].strip().strip("'") if m else None; return None if v in (None, '?', '.', ';') else v
def second(t, q):
    n = t.find('\n' + q); r = t[n + 1 + len(q):].lstrip() if n >= 0 else ''
    if r.startswith(';'): v = ' '.join(r[1:].split('\n;')[0].split())
    elif r.startswith("'"): a = r[1:].split('\n')[0]; e = re.search(r"'(?=\s*$|_)", a); v = a[:e.start()] if e else re.split(r'_+(?=chemical|raman)', a)[0]
    else: v = re.split(r'_+(?=chemical|raman)', r.split('\n')[0])[0]
    v = re.split(r"'?_+(?=chemical|raman)", v)[0].strip().strip("'").strip(); return None if v in ('', '?', '.') else v
total, wrong, now = 0, [], []
for s in S.values():
    if s['kind'] != 'mineral': continue
    for k, name, q, _ in FIELD:
        t = tx[s['id']]; b = second(t, q)
        if b is None: continue
        total += 1; a = first(t, q); a = (a or '').split("'")[0] if k == 'sample' else a
        new = f"{s[k]:g}" if isinstance(s[k], float) else s[k]
        if (a or '').strip() != b: wrong.append((s['id'], k, name, q, a, b))
        if (new or '').strip() != b: now.append((s['id'], k, new, b))
print('text fields', total, 'errors of the first version', len(wrong), 'left', len(now), now[:6]); print([w[:1] + w[4:] for w in wrong[:4] + wrong[-4:]])
# --- table: a cell of the product list of the solvents
COL = [(4, 'Formula'), (7, 'Assay (%)'), (6, 'Supplier and product')]; order = rng.permutation(len(rows))
def cell(n, c, v, truth, origin, note): r = rows[n]; add(type='table', name=r[0].strip(), field=COL[c][1], value=str(v), head=['Compound'] + [q[1] for q in COL], row=[r[0].strip()] + [str(r[q[0]]).strip() for q in COL], truth=truth, origin=origin, second=None, note=note)
for a, n in enumerate(order[:6]): c = a % 3; cell(n, c, str(rows[n][COL[c][0]]).strip(), 'yes', 'script', 'The value is the same as in the table.')
for a, n in enumerate(order[6:10]):
    c = a % 2; o = next(rows[m] for m in np.roll(order[10:], -5 * a) if str(rows[m][COL[c][0]]) != str(rows[n][COL[c][0]])); cell(n, c, str(o[COL[c][0]]).strip(), 'no', 'altered', f'The value comes from another line of the table ({o[0].strip()}). It was changed on purpose, to test the reader.')

# --- error of the extraction, chart: bands published by the source of the solvents, found again by the script
n = f = 0
for r in rows:
    s = next((q for q in S.values() if q['kind'] == 'solvent' and q['mineral'] == r[0].strip()), None); assert s, r[0]
    if s['mineral'] == 'Tetrahydrofuran': continue
    p = np.array([float(q) for q in re.findall(r'\d+', r[5])]); n += len(p); f += len(R.match(p, np.array([b[0] for b in s['bands']]), 5))
rate = [dict(type='Chart', tested=n, errors=n - f, how='Bands published for 31 solvents and reagents, and not found by the script within 5 cm-1. Some published bands may also be wrong.'),
        dict(type='Text', tested=total, errors=len(wrong), how='Four fields of the files of the Raman Open Database, read by the first version of the script, and compared with a second reading rule. These errors are corrected.'),
        dict(type='Table', tested=0, errors=None, how='Not tested.'), dict(type='Handwriting', tested=0, errors=None, how='Not tested. The database has no handwritten source.')]
I = lambda **w: next(i['id'] for i in items if all(i.get(k) == v for k, v in w.items()))
start = [I(type='chart', truth='yes'), I(type='text', origin='altered', field='Wavelength of the laser'), I(type='chart', truth=None), I(type='chart', origin='published'), I(type='table', truth='yes')]
json.dump(dict(note='Real sources. Values with the origin "altered" were changed on purpose. The second reader is simulated.', checked='The known answers were chosen by a script, and not yet checked by a chemist.', first_round=start, extraction=rate, items=items), open(D + 'check.json', 'w'), indent=0, ensure_ascii=False, allow_nan=False)
import collections; print(len(items), collections.Counter((i['type'], i['origin'], str(i['truth'])) for i in items)); print([(r['type'], r['tested'], r['errors']) for r in rate], start)
for i in items:
    if i['type'] != 'chart': print(i['id'], i['name'], i.get('field'), '|', i['value'], '|', i['truth'], '|', i['note'][:150])

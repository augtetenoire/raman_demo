"""Readers of the added sources: solvents, aromatic molecules, PBE0 calculations, structures."""
import collections, csv, io, re, zipfile
from functools import reduce
from math import gcd
import numpy as np
from ase.data import atomic_numbers
import raman as R

def hill(c):
    k = sorted(c); k = (['C'] if 'C' in c else []) + (['H'] if 'C' in c and 'H' in c else []) + [x for x in k if not ('C' in c and x in 'CH')]
    return ' '.join(x + (str(c[x]) if c[x] > 1 else '') for x in k)

# --- Flanagan and Glavin (2025): 32 solvents and reagents
SOLVENT = 'raw/solvent/27931131.zip'
def solvents():
    """Median of the spectra of each label. Each spectrum is first divided by its maximum."""
    z = zipfile.ZipFile(SOLVENT); rd = csv.reader(io.TextIOWrapper(z.open('raman_spectra_api_compounds.csv'))); h = next(rd)
    x, D = np.array([float(a) for a in h[:-1]]), collections.defaultdict(list)
    for r in rd: D[r[-1].strip()].append(np.array(r[:-1], np.float32))
    import openpyxl
    rows = [r for r in openpyxl.load_workbook(io.BytesIO(z.read('API_Product_Information.xlsx')), read_only=True).worksheets[0].iter_rows(values_only=True) if r[0]][1:]
    key = lambda s: re.sub(r'[^a-z0-9]', '', s.lower()).replace('formahide', 'formamide')
    info = {key(r[0]): r for r in rows}
    for lab, v in sorted(D.items()):
        v = np.array(v); total = len(v); v = v[v.max(1) >= .5 * v.max()]    # weak spectra are mostly noise
        m = np.median(v / v.max(1)[:, None], 0); r = info[key(lab)]
        f = r[4].translate(str.maketrans('₀₁₂₃₄₅₆₇₈₉', '0123456789')); n = collections.Counter()
        for e, q in re.findall(r'([A-Z][a-z]?)(\d*)', f): n[e] += int(q or 1)
        yield dict(name=r[0].strip(), formula=hill(n), x=x, y=m, n=len(v), total=total,product=r[6].strip(), assay=r[7], exposure=r[8],
                   table=[float(a) for a in re.findall(r'\d+', r[5])])

# --- aromatic molecules, one to nine rings, B3LYP-D3(BJ)/def2-TZVP
PAH = 'raw/harmonic_raman/pah_ir_raman_database_v1.0.0.zip'; PR = 'pah_ir_raman_database_v1.0.0/'
SCALE = (.979, .9671)                          # below and above 2000 cm-1, recommended by the source
def pah_bands(z, i, T=300.):
    a = np.array([[float(q) for q in (r[1], r[5], r[6])] for r in list(csv.reader(io.TextIOWrapper(z.open(f'{PR}dataset/TZVP/vibrations/{i}_freq.csv'))))[1:]])
    f, ir, act = a.T; ok = f > 5; f, ir, act = f[ok], ir[ok], act[ok]
    ram = act / f / (1 - np.exp(-1.4388 * f / T)); g = f * np.where(f < 2000, *SCALE)
    return g, ram / max(ram.max(), 1e-12), ir / max(ir.max(), 1e-12)
def pah_list(z): return [r for r in csv.DictReader(io.TextIOWrapper(z.open(PR + 'dataset/summary_table_TZVP.csv')))]
def pah_measured(z):
    for n in sorted(z.namelist()):
        m = re.search(r'measured_raman/PAH_S_(R\d+_\d+)_', n)
        if not m: continue                     # the file marked OLD is an earlier version of R05_000015
        t = z.read(n).decode('latin1'); d = re.search(r'DATE\s+(\S+)', t)[1]
        p = np.array([[float(q) for q in l.split()] for l in t[t.index('XYDATA') + 6:].split('##')[0].splitlines() if re.match(r'^\s*[\d.]+\s+-?[\d.eE+-]+\s*$', l)])
        yield 'PAH_' + m[1], n.split('/')[-1], '20' + d.replace('/', '-'), p[:, 0], p[:, 1]
def pah_xyz(z, i):
    l = z.read(f'{PR}dataset/TZVP/structures/{i}.xyz').decode().splitlines(); n = int(l[0]); a = [q.split() for q in l[2:2 + n]]
    return [q[0] for q in a], np.array([[float(v) for v in q[1:4]] for q in a])

# --- Li et al. (2024): CRYSTAL, PBE0
PBE0 = 'raw/second_functional/project_Raman-1.1.zip'
def pbe0(vectors=False):
    z = zipfile.ZipFile(PBE0)
    for n in sorted(z.namelist()):
        m = re.search(r'/calc-([^/]+?)_(\d+)_icsd(\d+)_[^/]*/([^/]+)\.out$', n)
        if not m: continue
        o = z.read(n).decode('utf8', 'replace'); r = dict(id=f'icsd{m[3]}', sg=int(m[2]), file=n.split('/')[-2])
        try:
            t = o[o.rindex('MODES         EIGV'):]; t = t[:t.index('\n\n', 200) if '\n\n' in t[200:] else None]
            M = re.findall(r'^\s*(\d+)-\s*(\d+)\s+\S+\s+(-?[\d.]+)\s+-?[\d.]+\s+\((.{1,4}?)\s*\)\s+([AI]) \(\s*([\d.]+)\)\s+([AI])', t, re.M)
            p = o[o.rindex('POLYCRYSTALLINE ISOTROPIC INTENSITIES'):]; p = p[:p.index('SINGLE CRYSTAL')]
            I = {int(a): float(c) for a, c in re.findall(r'^\s*(\d+)-\s*\d+\s+-?[\d.]+\s+\(.{1,4}?\)\s+([\d.]+)', p, re.M)}
            g = o[o.rindex('CARTESIAN COORDINATES - PRIMITIVE CELL'):]
            A = re.findall(r'^\s*\d+\s+(\d+)\s+([A-Z]{1,2})\s+(-?\d\.\d+E[+-]\d+)\s+(-?\d\.\d+E[+-]\d+)\s+(-?\d\.\d+E[+-]\d+)', g[:g.index('\n\n', 300)], re.M)
            r['el'] = [a[1].capitalize() for a in A]; r['pos'] = np.array([[float(q) for q in a[2:]] for a in A])
            k = o.rindex('DIRECT LATTICE VECTORS CARTESIAN COMPONENTS'); c = re.findall(r'(-?\d+\.\d+E[+-]\d+)', o[k:k + 700])[:9]
            r['cell'] = np.array(c, float).reshape(3, 3)
            cnt = collections.Counter(r['el']); q = reduce(gcd, cnt.values()); r['formula'] = hill({e: v // q for e, v in cnt.items()}); r['vol_fu'] = abs(np.linalg.det(r['cell'])) / q
            r['modes'] = [dict(first=int(a), last=int(b), f=float(f), label=l.strip(), ir=float(i) if x == 'A' else 0., iract=x == 'A', raman=y == 'A', ram=I.get(int(a), 0.)) for a, b, f, l, x, i, y in M]
            assert r['modes'] and r['modes'][-1]['last'] == 3 * len(A), (len(A), r['modes'][-1]['last'] if r['modes'] else 0)
            if vectors:
                v = o[o.index('NORMAL MODES NORMALIZED TO CLASSICAL'):]; U = np.zeros((3 * len(A), len(A), 3)); col = 0
                for b in re.split(r'FREQ\(CM\*\*-1\)', v)[1:]:
                    w = [[float(q) for q in re.findall(r'-?\d+\.\d{4}', l)] for l in b.splitlines()[1:] if re.match(r'^\s*(AT\.\s*\d+\s*[A-Z]{1,2}\s+X|Y|Z)\s', l)][:3 * len(A)]
                    if len(w) < 3 * len(A): break
                    w = np.array(w); U[col:col + w.shape[1]] = w.T.reshape(w.shape[1], len(A), 3); col += w.shape[1]
                    if col >= 3 * len(A): break
                assert col == 3 * len(A), 'vectors'; r['U'] = U
            yield r
        except Exception as e: yield dict(r, error=f'{type(e).__name__} {e}'[:90])

"""Shared functions: read calculated modes, read ROD files, find peaks, match."""
import glob, io, json, re, zipfile
import numpy as np
from scipy.ndimage import median_filter, minimum_filter1d, uniform_filter1d
from scipy.optimize import linear_sum_assignment
from scipy.signal import find_peaks, savgol_filter

def num(x):
    if isinstance(x, dict) and '__ndarray__' in x:
        s, _, v = x['__ndarray__']; return np.array(v, float).reshape(s)
    if isinstance(x, str):
        return np.array(re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', x), float)
    return np.array(x, float)

def bands(rec, T=300., degen=0.5):
    """Group degenerate modes. Powder intensity 45a^2+7g^2, times (n+1)/nu, relative to the maximum."""
    f = num(rec['key_value_pairs']['frequencies_cm']); act = num(rec['data']['Ramanactive']).astype(int)
    R = rec['data']['raman_tensors']
    n = len(f); on = [i for i in range(n) if act[i] == 1]
    if isinstance(R, dict): R = [R.get(str(i)) for i in range(n)]            # keyed by mode index
    elif len(R) == len(on) < n and all(r is not None for r in R):            # only the active modes, in order
        d = dict(zip(on, R)); R = [d.get(i) for i in range(n)]
    else: R = list(R) + [None] * (n - len(R))                                # trailing entries missing
    assert len(R) == len(act) == n
    if any(r is not None and a == 0 for r, a in zip(R, act)): R = [None] * n  # layout not understood: no intensity
    skip = set(np.argsort(abs(f))[:3])                      # acoustic
    out = []
    for i in np.argsort(f):
        if i in skip: continue
        I = 0. if act[i] == 0 else np.nan                   # nan: active or unknown, no tensor stored
        if R[i] is not None:
            a = np.array(R[i], float); a = (a + a.T) / 2; iso = np.trace(a) / 3
            g2 = .5*((a[0,0]-a[1,1])**2+(a[1,1]-a[2,2])**2+(a[2,2]-a[0,0])**2)+3*(a[0,1]**2+a[1,2]**2+a[0,2]**2)
            I = (45*iso**2 + 7*g2) / f[i] / (1 - np.exp(-1.4388*f[i]/T))
        if out and f[i] - out[-1]['f'] < degen and act[i] == out[-1]['act']:
            out[-1]['I'] += I; out[-1]['deg'] += 1
        else: out.append({'f': float(f[i]), 'I': I, 'act': int(act[i]), 'deg': 1})
    known = [b['I'] for b in out if b['I'] > 0]; m = max(known) if known else np.nan
    for b in out: b['I'] /= m
    return out

def tag(t, k):
    m = re.search(r'^' + re.escape(k) + r'\s+(.+)$', t, re.M)
    return m.group(1).strip().strip("'") if m else None

def read_rod(pattern='raw/rod/*.zip'):
    out = {}
    for z in sorted(glob.glob(pattern)):
        Z = zipfile.ZipFile(z)
        for n in Z.namelist():
            if not n.endswith('.rod') or n[:-4] in out: continue
            t = Z.read(n).decode('utf8', 'replace'); p = []
            for l in t[t.find('_raman_spectrum.raman_shift'):].splitlines()[1:]:
                try: v = [float(x) for x in l.split()]
                except ValueError:
                    if p: break
                    continue
                if len(v) >= 2: p.append(v[:2])
            a = np.array(p or [[0., 0.]]); a = a[np.argsort(a[:, 0], kind="stable")]
            sg = tag(t, '_space_group_IT_number')
            out[n[:-4]] = {'mineral': tag(t, '_chemical_name_mineral'), 'formula': tag(t, '_chemical_formula_sum'),
                'sg': int(sg) if sg else None, 'nm': tag(t, '_raman_measurement_device.excitation_laser_wavelength'),
                'source': tag(t, '_chemical_compound_source'), 'x': a[:, 0], 'y': a[:, 1]}
    return out

def process(x, y, step=1., win=120):
    """1 cm-1 grid, light smoothing, rolling-minimum baseline. End zeros are removed."""
    ok = np.flatnonzero(y != 0); x, y = x[ok[0]:ok[-1]+1], y[ok[0]:ok[-1]+1]
    g = np.arange(np.ceil(x[0]), np.floor(x[-1]), step); s = np.interp(g, x, y)
    sm = savgol_filter(s, 7, 2)
    b = uniform_filter1d(minimum_filter1d(sm, win, mode='nearest'), win, mode='nearest')
    noise = 1.4826 * np.median(abs(np.diff(s) - np.median(np.diff(s)))) / np.sqrt(2)
    return g, sm - b, max(noise, 1e-12)

def peaks(x, y, nsig=6, rel=0.01, width=4, local=False):
    """local: the noise is measured around each point (window of 200 cm-1), for a detector that is noisier at one end."""
    g, s, noise = process(x, y); top = s.max()
    if local:
        r = np.interp(g, x, y); noise = np.maximum(1.4826 * median_filter(abs(np.diff(r, prepend=r[0])), 200, mode="nearest") / np.sqrt(2), 1e-12)
    i, p = find_peaks(s, prominence=np.maximum(nsig*noise, rel*top), width=width)
    return g[i], p['prominences'] / top, g, s / top

def match(calc, meas, tol):
    """One-to-one: most pairs within tol, then smallest total distance."""
    if not len(calc) or not len(meas): return []
    d = abs(np.subtract.outer(calc, meas)); c = np.where(d <= tol, d, 1e4)
    return [(i, j) for i, j in zip(*linear_sum_assignment(c)) if d[i, j] <= tol]

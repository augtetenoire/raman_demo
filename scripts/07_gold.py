"""Gold systems: docs/data/gold.json. Frequencies and intensities are copied unchanged from the output files of the source.
Source: Tetenoire et al. (2026), https://doi.org/10.5281/zenodo.20639302, license CC BY-ND 4.0 (no modified version may be shared)."""
import json, re, tarfile
T = tarfile.open('raw/raman_auguste/data_raman_spectra_and_geom_opt.tar'); F = [m for m in T.getmembers() if m.isfile()]
SYS = [  # name, words for the search, formula, kind, folder in the DFTB+ files, folder in the DFT files
 ('[Au(CN)₂]⁻', 'Au(CN)2- dicyanoaurate', 'C2 Au N2', 'complex', 'simple_complexes/d3/Au_CN2_anion_d3', 'Au_CN_2'),
 ('[Au(CH₃)₂]⁻', 'Au(CH3)2- AuMe2-', 'C2 H6 Au', 'complex', 'simple_complexes/d3/Au_CH3_2_anion_d3', 'CH_3_2_Au'),
 ('CH₃AuP(CH₃)₃', 'CH3AuP(CH3)3 MeAuPMe3', 'C4 H12 Au P', 'complex', 'simple_complexes/d3/Au_CH3_PCH3_3_d3', 'CH3_Au_P_CH3_3'),
 ('[(CH₃)₂Au(S(CH₃)₂)₂]⁺', 'Me2Au(SMe2)2+', 'C6 H18 Au S2', 'complex', 'simple_complexes/d3/Au_CH3_2_SCH3_2_2_cation_d3', 'CH3_2_Au_SCH3_2_2'),
 ('[Au(CN)₄]⁻', 'Au(CN)4-', 'C4 Au N4', 'complex', 'simple_complexes/d3/Au_CN4_anion_d3', None),
 ('C₆H₅AuP(C₆H₅)₃', 'PhAuPPh3', 'C24 H20 Au P', 'complex', 'simple_complexes/d3/Au_PPh3_Ph_d3', None),
 ('Au(acac)P(C₆H₅)₃', 'Au(acac)PPh3', 'C23 H22 Au O2 P', 'complex', 'simple_complexes/d3/Au_acac_PPh_3_d3', None),
 ('CH₃ on one gold atom', 'AuCH3', 'C H3 Au', 'model of a grafted molecule', 'Au/Au1/Au1_Me', None),
 ('CH₃ on Au₂₀, face', 'Au20 CH3', 'C H3 Au20', 'cluster', 'clusters/d3/Au20_Ph_CH3_face_d3', None),
 ('CH₃ on Au₂₀, edge', 'Au20 CH3', 'C H3 Au20', 'cluster', 'Au/Au20/', None),
 ('CH₃ on Au₂₀, tip', 'Au20 CH3 vertex', 'C H3 Au20', 'cluster', 'clusters/d3/Au20_Ph_CH3_vertex_d3', None),
 ('C₆H₄CN on Au₂₀, face', 'Au20 PhCN', 'C7 H4 Au20 N', 'cluster', 'clusters/d3/Au20_Ph_CN_face_d3', None),
 ('C₆H₄NO₂ on Au₂₀, face', 'Au20 PhNO2', 'C6 H4 Au20 N O2', 'cluster', 'clusters/d3/Au20_Ph_NO2_face_d3', None),
 ('CH₃ on Au(111)', 'CH3 surface slab', None, 'surface', 'slab/d3/Au_111_CH3_20x20', None),
 ('C₆H₄CN on Au(111)', 'PhCN surface slab', None, 'surface', 'slab/d3/Au_111_Ph_CN_20x20', None),
 ('C₆H₄NO₂ on Au(111)', 'PhNO2 surface slab', None, 'surface', 'slab/d3/Au_111_Ph_NO2_20x20', None)]
read = lambda m: T.extractfile(m).read().decode('utf8', 'replace'); num = r'(-?\d+\.\d+(?:E[+-]\d+)?)'
def dftb(s): return [[float(v) for v in q] for q in re.findall(rf'^\s*\d+\s+{num}\s+{num}\s+{num}\s*$', s[s.index('Vibrational modes'):], re.M)] if 'Vibrational modes' in s else []
def adf(s):
    a, b = s.rindex('Normal Mode Frequencies'), s.rindex('Raman Intensities'); c = s.index('Normal Modes', b)
    ir = re.findall(rf'^\s*\d+\s+{num}\s+{num}\s*$', s[a:b], re.M); ra = re.findall(rf'^\s*\d+\s+{num}\s+{num}\s+{num}\s+{num}\s*$', s[b:c], re.M)
    assert len(ir) == len(ra) and all(x[0] == y[0] for x, y in zip(ir, ra)); return [[float(x[0]), float(x[1]), float(y[1])] for x, y in zip(ir, ra)]
out = []
for i, (name, words, formula, kind, d, a) in enumerate(SYS, 1):
    for method, root, parse, want in (('DFTB', '/dftbplus/', dftb, d), ('GFN1-xTB', 'GFN1-xtb/raman/', dftb, d), ('GFN2-xTB', 'GFN2-xtb/raman/', dftb, d), ('revPBE', '/adf/', adf, a)):
        if not want: continue
        M = [x for x in (parse(read(m)) for m in F if root in m.name and f'/{want.strip("/")}/' in m.name and re.search(r'(output|output_modes|modes_dftb_\w+|output_adf_\w+)\.out$', m.name)) if x]
        assert len(M) <= 1, (name, method, len(M))
        if M: out.append(dict(id=f'AU{i:02d}-{method}', system=name, words=words, formula=formula, kind=kind, method=method, modes=M[0]))
json.dump(dict(source=dict(citation='Tetenoire, A., Raghavan Kannan, V., Kepenekian, M., & Fihey, A. (2026). Fast and accurate simulation of Raman spectra of gold-organic systems. Physical Chemistry Chemical Physics, 28(41), 25845-25853.', doi='10.1039/d6cp02208a', data='https://doi.org/10.5281/zenodo.20639302', license='CC BY-ND 4.0'),
    fields=['position_cm-1', 'infrared (a.u. for DFTB and xTB, km/mol for revPBE)', 'raman (a.u. for DFTB and xTB, A^4/amu for revPBE)'], note='Values copied unchanged from the output files.', records=out), open('docs/data/gold.json', 'w'), separators=(',', ':'), ensure_ascii=False)
for r in out: print(r['id'], r['system'], len(r['modes']), 'below 50:', [m[0] for m in r['modes'] if m[0] < 50][:9], 'top', [m[0] for m in sorted(r['modes'], key=lambda m: -m[2])[:5]])

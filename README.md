# Can this Raman band be trusted?
A small demonstrator on public data. For each Raman band expected in a compound, it shows whether the band was **observed**, **not observed**, or whether its **region was not measured**.

The observation (a measured spectrum and its range) is kept separate from the interpretation (calculated modes and symmetry).

It is a proof of concept of a database that can be questioned: a librarian finds the records, an analyzer draws a conclusion, and an advisor proposes what to do when evidence is missing. The answers of the language model are recorded. The searches and the comparisons run live in the browser.

Measured spectra can be superimposed, and the calculated vibrations are shown moving in the crystal.

Three kinds of error are kept apart: the error of the extraction (page "Check values", similar to a captcha), the scatter of the measurements, and the reliability score of each assignment, from 0 to 5: the probability that it is right (Bayesian inference), translated into a score, with 4 at most without a direct test. The test with wrong crystals checks the probability that a band comes from a crystal. It does not validate the score.

The page "Prediction" gives the expected position of a band with its 95% interval, and the precision score of three models (scaling factor, random forest, Gaussian process), tested on compounds that they never saw. The random forest has the smallest error, 10.2 cm-1 on average, against 11.1 for the scaling factor. In a folded part, the page also names the chemical family from the Raman bands, groups the spectra that look alike (k-means), and shows which bands separate the chemical families (principal component analysis).

Content: 1,169 measured Raman spectra (1,131 of minerals and inorganic compounds, 32 of solvents and reagents, 6 of aromatic molecules), 5,259 calculated crystals, 6 calculated aromatic molecules, and 28 calculations of gold systems with four methods (in `docs/data/gold.json`).

**Status:** sixth version. The recorded answers and the known answers of "Check values" are not yet checked by a chemist.

## Content
- `docs/`: the website (static). `docs/data/`: the database, in JSON
- `scripts/`: preparation of the data
- `raw/`: place for the downloaded files, not included here

## Rebuild the database
Put the downloaded archives, without extracting them, in `raw/computed/`, `raw/rod/`, `raw/solvent/`, `raw/harmonic_raman/`, `raw/raman_auguste/` and `raw/second_functional/`. The file names are in `scripts/03_build_database.py` and `scripts/sources.py`. Then run, with Python, numpy, scipy, ase, scikit-learn and openpyxl:
```
python scripts/03_build_database.py
python scripts/05_structures.py
python scripts/07_gold.py
python scripts/04_answers.py
python scripts/08_reliability.py
python scripts/09_prediction.py family
python scripts/09_prediction.py map
python scripts/11_position.py
python scripts/10_check_items.py
```
`scripts/mixture.py` holds the probability model shared by `08_reliability.py` and `11_position.py`. `scripts/01_extract_targets.py` and `scripts/02_go_no_go.py` were used for the first test, on seven phases: effect of the tolerance, and number of matches that occur by chance.

## Data sources
Details and changes: page "About" of the site.

| Data | Source | License |
|---|---|---|
| Calculated crystals, PBEsol | Bagheri, M., & Komsa, H.-P. (2023). High-throughput computation of Raman spectra from first principles. *Scientific Data, 10*, 80. https://doi.org/10.1038/s41597-023-01988-5. Data: https://doi.org/10.24435/materialscloud:pg-h3 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| Calculated crystals, PBE0 | Li et al. (2024). A database of computed Raman spectra of inorganic compounds with accurate hybrid functionals. *Scientific Data, 11*, 105. https://doi.org/10.1038/s41597-024-02924-x. Data: https://github.com/caneparesearch/project_Raman | CC BY 4.0 |
| Aromatic molecules, calculated and measured | Harmonic infrared and Raman spectra of fused polycyclic aromatic hydrocarbon isomers with one to ten rings (2026). https://zenodo.org/records/20448730 | CC BY 4.0 |
| Gold systems, calculated | Tetenoire, A., Raghavan Kannan, V., Kepenekian, M., & Fihey, A. (2026). Fast and accurate simulation of Raman spectra of gold-organic systems. *Physical Chemistry Chemical Physics, 28*(41), 25845-25853. https://doi.org/10.1039/d6cp02208a. Data: https://doi.org/10.5281/zenodo.20639302 | [CC BY-ND 4.0](https://creativecommons.org/licenses/by-nd/4.0/). Unchanged extract, in `docs/data/gold.json` |
| Solvents and reagents, measured | Flanagan, A. R., & Glavin, F. G. (2025). Open-source Raman spectra of chemical compounds for active pharmaceutical ingredient development. *Scientific Data*. https://doi.org/10.1038/s41597-025-04848-6 | CC BY 4.0 |
| Minerals and inorganic compounds, measured | Raman Open Database, https://solsa.crystallography.net/rod/ | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). Some files also ask to cite the article |

All of them were extracted and transformed, except the gold systems, which are copied unchanged: see the page "Method" of the site.

## Run locally
`python3 -m http.server 8000 --directory docs`, then open http://localhost:8000

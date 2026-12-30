# Can this Raman band be trusted?
A small demonstrator on public data. For each Raman band expected in a mineral, it shows whether the band was **observed**, **not observed**, or whether its **region was not measured**.

The observation (a measured spectrum and its range) is kept separate from the interpretation (calculated modes and symmetry).

It is a proof of concept of a database that can be questioned: a librarian finds the records, an analyzer draws a conclusion, and missing evidence becomes a request. The answers of the language model are recorded. The searches and the comparisons run live in the browser.

**Status:** first version. The recorded answers are not yet checked by a chemist.

## Content
- `docs/`: the website (static). `docs/data/`: the database, in JSON
- `scripts/`: preparation of the data
- `raw/`: place for the downloaded files, not included here

## Rebuild the database
Put the downloaded archives in `raw/computed/` and `raw/rod/`, then run, with Python, numpy, scipy and ase:
```
python scripts/01_extract_targets.py
python scripts/03_build_database.py
python scripts/04_answers.py
```
`scripts/02_go_no_go.py` tests the effect of the tolerance, and the number of matches that occur by chance.

## Data sources
| Data | Source | License |
|---|---|---|
| Calculated modes | Bagheri, M., & Komsa, H.-P. (2023). High-throughput computation of Raman spectra from first principles. *Scientific Data, 10*, 80. https://doi.org/10.1038/s41597-023-01988-5. Data: https://doi.org/10.24435/materialscloud:pg-h3 | To confirm |
| Measured spectra | Raman Open Database, https://solsa.crystallography.net/rod/ | Given for each entry: public domain (45), or reuse with attribution to the article (11) |

## Run locally
`python3 -m http.server 8000 --directory docs`, then open http://localhost:8000

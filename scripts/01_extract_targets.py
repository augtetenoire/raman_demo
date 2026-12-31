"""Extract the target phases from the calculated database (15 s, run once).
Input : raw/computed/Computational_Raman_Database_v1.0.1.zip
Output: raw/computed/targets.json (not in git)"""
import json, zipfile
SRC = 'raw/computed/Computational_Raman_Database_v1.0.1.zip'
# mineral: (Materials Project id, space group number). Chosen by formula, space group and cell.
TARGETS = {'quartz': ('mp-7000', 152), 'calcite': ('mp-3953', 167), 'dolomite': ('mp-6459', 148),
           'anatase': ('mp-390', 141), 'rutile': ('mp-2657', 136), 'brookite': ('mp-1840', 61),
           'cassiterite': ('mp-856', 136)}
if __name__ == '__main__':
    db = json.load(zipfile.ZipFile(SRC).open('crd.json'))
    byid = {r['key_value_pairs']['mpid']: (i, r) for i, r in db.items()
            if isinstance(r, dict) and 'key_value_pairs' in r}
    out = {}
    for name, (mpid, sg) in TARGETS.items():
        i, r = byid[mpid]
        assert r['key_value_pairs']['spacegroup'].endswith(f'({sg})'), name
        out[name] = {'mpid': mpid, 'db_index': i, 'key_value_pairs': r['key_value_pairs'], 'data': r['data'],
                     'numbers': r['numbers'], 'positions': r['positions'], 'cell': r['cell']}
    json.dump(out, open('raw/computed/targets.json', 'w'))
    print('written', list(out))

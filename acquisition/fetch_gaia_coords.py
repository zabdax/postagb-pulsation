import json, os, time
import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
h = json.load(open(os.path.join(HERE, 'hillwig_table2_raw.json'), encoding='utf-8'))['rows'][1:]
ids = sorted(set(str(r[0]).strip() for r in h if len(r) >= 6 and str(r[0]).strip().isdigit()))
url = 'https://gea.esac.esa.int/tap-server/tap/sync'
frames = []
for start in range(0, len(ids), 200):
    chunk = ids[start:start + 200]
    q = ('SELECT source_id, ra, dec, parallax, parallax_error, ruwe '
         'FROM gaiadr3.gaia_source WHERE source_id IN (' +
         ','.join(chunk) + ')')
    for k in range(4):
        try:
            r = requests.post(url, data={'REQUEST': 'doQuery', 'LANG': 'ADQL',
                                         'FORMAT': 'csv', 'QUERY': q}, timeout=240)
            r.raise_for_status()
            frames.append(pd.read_csv(pd.io.common.StringIO(r.text)))
            print('chunk', start, 'rows', len(frames[-1]), flush=True)
            break
        except Exception as ex:
            print('retry', start, str(ex)[:100], flush=True)
            time.sleep(5)
out = pd.concat(frames, ignore_index=True)
out.to_csv(os.path.join(HERE, 'hillwig_gaia_coords.csv'), index=False)
print('WROTE', len(out))

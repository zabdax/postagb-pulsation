import io, json, os, re, sys
import requests
import pandas as pd
from bs4 import BeautifulSoup

OUT = os.path.dirname(os.path.abspath(__file__))
r = requests.get('https://arxiv.org/html/2609.17830v1', timeout=180)
soup = BeautifulSoup(r.text, 'html.parser')
tables = soup.find_all('table')
print('n tables', len(tables))
for i, tab in enumerate(tables):
    cap = tab.find('caption')
    cap_text = cap.get_text(' ', strip=True) if cap else ''
    rows = tab.find_all('tr')
    first = ' | '.join(c.get_text(' ', strip=True) for c in rows[0].find_all(['th', 'td'])) if rows else ''
    print(i, 'caption=', repr(cap_text[:120]), 'nrows=', len(rows), 'first=', repr(first[:220]))
    if i == 1 or 'Radii of post-AGB' in cap_text:
        recs = []
        for tr in rows[1:]:
            cells = [c.get_text(' ', strip=True) for c in tr.find_all(['th', 'td'])]
            if len(cells) >= 6:
                recs.append(cells)
        with open(os.path.join(OUT, 'hillwig_table2_raw.json'), 'w', encoding='utf-8') as f:
            json.dump({'caption': cap_text, 'rows': recs}, f, indent=2)
        print('WROTE hillwig_table2_raw.json rows', len(recs))

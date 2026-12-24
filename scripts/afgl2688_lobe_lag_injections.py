"""Injection test for scripts/afgl2688_lobe_lag.py on the exact 1994-2007 lobe timestamps (V band).
  common:i  one SHO signal (P = 62 d, Q = 2, sigma = 0.035 mag) seen in N and, scaled by a = 2 and delayed by +6 d, in S
  indep:i   two independent SHO realisations with the same (P, Q, sigma) and amplitudes 1 and 2
plus white noise and jitter. Each is fit with the lagged-common and independent models exactly as the real data
(the injection is generated inside the analysis script from env AFGL_INJECT, deterministically by seed).
Usage: python scripts/afgl2688_lobe_lag_injections.py [n_each]
"""
import os, sys, subprocess, json, glob, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
for reg in ('common', 'indep'):
    for i in range(n):
        out = os.path.join(ROOT, 'results', 'afgl2688_lobes', f'lobe_lag_V_inj_{reg}_{i}.json')
        if os.path.exists(out): continue
        subprocess.run([sys.executable, '-u', os.path.join(HERE, 'afgl2688_lobe_lag.py'), 'V'],
                       env=dict(os.environ, AFGL_INJECT=f'{reg}:{i}'), check=True)
rows = []
for f in sorted(glob.glob(os.path.join(ROOT, 'results', 'afgl2688_lobes', 'lobe_lag_V_inj_*.json'))):
    d = json.load(open(f)); reg, i = d['inject'].split(':')
    rows.append(dict(regime=reg, i=int(i), dlnz_lag_minus_indep=d['dlnz_lag_minus_indep'], lag50=d['lag_q'][2],
                     lag16=d['lag_q'][1], lag84=d['lag_q'][3], a50=d['a_q'][2], Q50=d['Q_q'][2], P50=d['P_q'][2],
                     iccf_r0=d['iccf_r0'], iccf_rmax=d['iccf_rmax']))
pd.DataFrame(rows).to_csv(os.path.join(ROOT, 'results', 'afgl2688_lobes', 'injections_V.csv'), index=False)
print(pd.DataFrame(rows).round(3).to_string())

# Gate 1b smoke test diagnostics

Status: EXECUTED. Legacy period criterion NOT MET for 4 of 5 anchors. Stopping before the full grid and Stage 1.

Run: 2026-11-24 01:36:21 to 01:48:16. Four targets, 20 M1 + 20 M2 exact-dynesty injections each, 160 fits total, 40 valid fits per target. No BIC proxy. No fixed jitter floor.

## 1. Legacy GLS recovery on all 5 Hrivnak anchors

V-band Hrivnak VizieR photometry (J/ApJ/939/32/table3), linear detrend, period grid around Paper IX Table 5 P1.

| Target | N(V) | Measured P (d) | Paper IX P1 (d) | Error | Paper IX Pall (d) | Error vs Pall |
|---|---|---|---|---|---|---|
| IRAS 22272+5435 | 393 | 132.02 | 135 | 2.21% | 132 | 0.013% |
| IRAS 07134+1005 | 164 | 38.42 | 29 | 32.48% | 39 (Pold) | 1.49% |
| IRAS 19500-1709 | 293 | 42.66 | 38 | 12.27% | 38 | 12.27% |
| IRAS 22223+4327 | 389 | 86.76 | 87 | 0.28% | 87 | 0.28% |
| IRAS 05341+0852 | 41 | 73.10 | 94 | 22.23% | 94 | 22.23% |

Only one of five meets the 2% criterion against P1. Two more meet it against Pall or Pold. The two cleanest anchors used in the smoke dynesty were IRAS 22223+4327 (0.28%) and IRAS 22272+5435 (2.21% against P1, 0.013% against Pall).

## 2. Root causes

400-epoch cap: it was NOT an API pagination limit. The first ASAS-SN SP2 cone search returned 1,797 epochs. The 400 count came from my own `MAXEPOCH=400` downsampling line in `00_run0_injection_pilot.py`, inserted for compute tractability. Gate 1b removed that cap and used full cached curves (686 to 788 epochs for the four smoke targets).

ZTF fetch: the IRSA ZTF light-curve CGI timed out at radii 0.005, 0.0008 and with minimal parameters, repeatedly, from 180 to 300 s. The IRSA homepage is reachable, so this is specific to the light-curve service. Faint targets therefore used full ASAS-SN SP2 V,g curves, explicitly labelled as a fallback. No ZTF data were used.

-1e12 likelihood failure: two causes. (a) V and Rc streams were each sorted before concatenation, making the combined time array unsorted; celerite2 then rejected the Cholesky input. (b) Tiny SP2 magnitude errors drove chi-squared to tens of thousands. Fixed by globally sorting and merging duplicate timestamps across bands, stripping `mag_err <= 0` or `>= 1.0`, using inverse-variance weights without a fixed floor, and treating per-band jitter as a free log-uniform parameter in [1e-3, 0.2] mag. Dynesty samples only frequencies, SHO shape and jitter; linear amplitudes and band offsets are analytically marginalized.

NumPy scalar errors: fixed with `np.asarray(...).flatten()[-1]` for lnZ and `flatten()[0]` for ncall.

## 3. Dynesty runtime and M1/M2 separation

| Target | Mean seconds per fit | Median dlnZ (M2 first 20) | Median dlnZ (M1 last 20) | Threshold at FPR=0 | TPR |
|---|---|---|---|---|---|
| IRAS 22223+4327 | 2.15 | -225.0 | -39.5 | -25.1 | 0.45 |
| IRAS 22272+5435 | 2.27 | -74.7 | -2.7 | -9.2 | 0.80 |
| IRAS 04296+3429 (SP2 fallback) | 2.33 | -379.8 | -94.3 | -79.3 | 0.45 |
| IRAS 20000+3239 (SP2 fallback) | 2.15 | -25.3 | -15.0 | -5.3 | 0.00 |

Exact dynesty is feasible at about 2.2 s per fit. Separation is clear for two targets, weak for one, and absent for IRAS 20000+3239. Thirty-five of 160 fits were valid; all are recorded in gate1b_summary.json.

## 4. Bright anchor coordinates and filenames for manual ASAS-SN v1.0 ML CSV download

Use the OSU Sky Patrol form, photometry method "Saturated Stars (Machine Learning)", duration about 4000 days, RA/Dec J2000 below. Suggested filenames:

| Filename | Target | RA (deg) | Dec (deg) | RA (hms) | Dec (dms) |
|---|---|---|---|---|---|
| IRAS22272+5435_ML.csv | IRAS 22272+5435 | 337.54330 | +54.85170 | 22:29:10.4 | +54:51:06 |
| IRAS07134+1005_ML.csv | IRAS 07134+1005 | 109.04290 | +09.99670 | 07:16:10.3 | +09:59:48 |
| IRAS19500-1709_ML.csv | IRAS 19500-1709 | 298.21960 | -17.03060 | 19:52:52.7 | -17:01:50 |
| IRAS22223+4327_ML.csv | IRAS 22223+4327 | 336.13090 | +43.71970 | 22:24:31.4 | +43:43:11 |
| IRAS05341+0852_ML.csv | IRAS 05341+0852 | 84.22960 | +08.90250 | 05:36:55.1 | +08:54:09 |

Place them in `data/raw/asassn_ml/` with exactly these filenames.

## 5. Gate 1b verdict

The two engineering blockers from Gate 1 are genuinely fixed: exact dynesty now runs at about 2.2 s per fit with free per-band jitter, and the conditioning and timestamp bugs are identified and repaired. The scientific acceptance criterion is still not met: 4 of 5 anchors miss 2% legacy recovery against Paper IX P1, and M1/M2 separation is inconsistent across targets. I am stopping here. No full grid, no Stage 1.

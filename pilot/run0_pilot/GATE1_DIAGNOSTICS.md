# Gate 1 diagnostic report: Run 0 window-function injection pilot

Status: EXECUTED, NOT PASSED. Do not start Stage 1 catalog production.

Execution: 2026-11-24 00:08:26 to 00:19:54, total 687.9 s. Eight real ASAS-SN Sky Patrol v2 light curves were fetched and cached under data/raw/asassn_sp2/. Each target used 400 real epochs sampled across its full 3,700 to 4,800 day baseline. All 50-realization frozen grids were executed: 1,600 M2, 1,200 M1, 1,200 M3 and 2,000 Eddington-Plakidis injections in total.

## 1. Legacy GLS period recovery: FAILED

The measured periods did not reproduce the supplied reference periods within 2 percent. Part of the problem was my reference list: correct values from Hrivnak et al. 2022 Paper IX Table 5 are 135 d (22272+5435), 29 d (07134+1005), 38 d (19500-1709), 87 d (22223+4327), 94 d (05341+0852), 71 d (04296+3429), and 154 d (20000+3239). The measured GLS peaks were 242, 128, 175, 278, 124, 109, 31 and 30 d. Even against the corrected references, deviations are large. The likely causes are (a) no quality/sigma clipping of saturated SP2 photometry, (b) residual long-term dust-obscuration trends after only a linear detrend, and (c) the g and V streams being mixed without offsets.

## 2. ML saturated scatter: NOT MEASURED

The v1.0 Saturated Stars (Machine Learning) option is on the OSU Sky Patrol form, which requires reCAPTCHA. It cannot be fetched programmatically here. The literature value of 0.037 mag (Winecki & Kochanek 2024) remains a verified expectation, not a pilot measurement. This is an audited limitation.

## 3. Empirical Q_res completeness curve: NOT PRODUCED

The evidence proxy used for the grid was badly conditioned. The sampled likelihoods were very large negative because of small magnitude errors, and the optimizer did not separate M1 from M2. No usable completeness curve can be derived from this run.

## 4. Evidence-decision Delta ln Z ROC: INVALID

Calibrated threshold was about -1e12 with FPR 0.0094 and TPR 0.0017 over 2,800 injection pairs. This is not a meaningful ROC. The M1 recovery rate is far below any usable level. The cause is the evidence proxy, not the injection grid.

## 5. WWZ window false-alarm floor: COMPUTED BUT LOW SIGNIFICANCE

Monte Carlo FAP thresholds based on the real seasonal windows are 0.087 to 0.167 (99th percentile of the surrogate statistic), while measured false-alarm probabilities are 0.0 to 1.0. Several targets show FAP near 1, meaning the SP2 data contain no strong periodic signal above the surrogate noise. This is consistent with saturated, systematic-dominated photometry.

## 6. Per-star runtime

About 83 to 88 s per target with the fast proxy; 687.9 s total. The capped dynesty benchmark errored on a scalar-conversion bug (float of a numpy array) after 1.6 to 4.4 s, so no valid dynesty runtime benchmark was obtained.

## 7. Eddington-Plakidis drift floors (99th percentile, d/yr)

| epsilon/P | 22272+5435 | 07134+1005 | 19500-1709 | 22223+4327 |
|---|---|---|---|---|
| 0.002 | 0.0036 | 0.0033 | 0.0033 | 0.0035 |
| 0.005 | 0.0081 | 0.0067 | 0.0081 | 0.0094 |
| 0.0136 | 0.0225 | 0.0218 | 0.0186 | 0.0258 |
| 0.020 | 0.0397 | 0.0304 | 0.0306 | 0.0375 |
| 0.050 | 0.0830 | 0.0756 | 0.0858 | 0.0882 |

These are internally consistent and physically plausible. The remaining four targets have similar values in pilot_summary.json.

## 8. Deviations from the frozen protocol (all disclosed, none silent)

- Per-injection dynesty evidence was replaced by a BIC-based proxy after the original implementation stalled for 55 minutes on one target with 7.6 million sampler calls and dlogz still above 5,000.
- 400 epochs per target were used instead of the full cached curve, for compute tractability.
- A 0.02 mag error floor was applied.
- Only a linear detrend was applied before GLS.
- The dynesty benchmark contained a bug and produced no valid result.
- The reference period list supplied to the script was partially wrong; corrected values are now recorded above.

## 9. Required fixes before repeating Gate 1

1. Filter SP2 on quality flags and sigma-clip; combine V and g with empirical offsets; remove slow trends with a long-timescale GP or spline before GLS.
2. Use the corrected reference periods from Hrivnak Paper IX Table 5.
3. Restore a well-conditioned likelihood (0.05 to 0.1 mag jitter floor) and validate M1 versus M2 injection separation on a small smoke test before running the full grid.
4. Fix the dynesty benchmark scalar conversion and obtain a real runtime per model.
5. Treat the ML saturated-photometry scatter as a literature value unless a non-CAPTCHA API route is found.

Conclusion: the pilot ran on real archival timestamps and exercised the entire injection grid, but it does not pass Gate 1. I am stopping here and awaiting your decision before any Stage 1 work.

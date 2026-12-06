# v3.8 Final Stress Report: M1H, M4_2OU, unguided all-12 audit, uncapped calibration

Compute: GitHub Actions, `zabdax/postagb-pulsation-audit-compute`, branch `final-audit-v38`,
run 47412202172 (all jobs succeeded). 4 vCPU runners, BLAS/OpenMP threads pinned to 1.
Calibration CPU time 47,249 worker-seconds across 360 injection rows.
The frozen v3.7 archive (`results/v37/`, `results/validation_v37_stress/`,
`pipeline/kaggle_q1_postagb_pipeline_v37.py`) was read, never written.

## A1. New models and dense-Cholesky parity

| Model | Implementation | max \|lnL_fast − lnL_dense\| | Tolerance | Status |
|---|---|---|---|---|
| M1H (doublet + 2nd harmonics + cubic baseline), unscaled trend | Woodbury Eq. 1 | 1.40e-11 | 1e-10 | PASS |
| M1H, scaled trend variant | Woodbury Eq. 1 | 2.27e-11 | 1e-10 | PASS |
| M4_2OU (two RealTerms, ordered ρ1 < ρ2) | celerite2 + Eq. 2 | 2.67e-12 | 1e-10 | PASS |
| M4_OU (regression check) | celerite2 + Eq. 2 | 3.06e-12 | 1e-10 | PASS |
| M4_Mat52 (3-pole celerite approximation) | celerite2 + Eq. 2 | 2.01e-5 | 1e-4 (documented) | PASS, **exception** |

Exception, stated plainly: the Matérn-5/2 celerite representation does not meet the 1e-10
target. Its relative covariance error against the exact Matérn-5/2 kernel is 1.03e-5 (the v3.7
docstring's 9e-8 is not reproduced), and the residual likelihood difference of 2e-5 nats is
cancellation in the pole coefficients (c0 ≈ 2.7e4). That is 5 orders of magnitude below any
evidence difference used for classification, so no conclusion depends on it, but the 1e-10
claim covers M1H, M4_2OU, M4_OU and Eqs. 1-2 only.

Ordered-pair transform: uniform on the ordered simplex (KS test) and evidence-parity checks pass.
M1H's analytic Occam term equals M1's for identical frequency windows. Test suites:
`tests/test_v38_models.py` + `tests/test_likelihood_math_v37.py`: 14 passed locally, 11 passed
in the cloud gate subset.

## A2. M1H on all 12 stars, M4_2OU on the oscillatory six

All 12 M1H fits: no `hit_maxcall`, ESS ≥ 1402 (minimum 05341+0852).

| Star | ΔlnZ(M1H − M2) | ΔlnZ(M1H − M1) |
|---|---|---|
| AFGL 2688 | −287.6 | −14.9 |
| IRAS 04296+3429 | −155.1 | −21.7 |
| IRAS 05113+1347 | −88.5 | −1.1 |
| IRAS 05341+0852 | −38.7 | −19.6 |
| IRAS 07134+1005 | −388.0 | −11.7 |
| IRAS 19500−1709 | −570.9 | −28.1 |
| IRAS 20000+3239 | −45.7 | +10.7 |
| IRAS 21289+5815 | −1728.3 | +48.2 |
| IRAS 22223+4327 | −833.4 | +62.3 |
| IRAS 22272+5435 | −1443.7 | +45.3 |
| IRAS 23304+6147 | −205.4 | −8.2 |
| IRAS Z02229+6208 | −450.7 | −7.6 |

Result: **no star flips to a coherent classification.** The quasi-periodic GP beats the
harmonic-plus-cubic coherent model by at least 38.7 nats everywhere. The harmonic and cubic
terms help over M1 in four stars (up to +62 nats), but they never get close to M2.

M4_2OU (no hits, ESS ≥ 1384):

| Star | ΔlnZ(M2 − M4_2OU) | ΔlnZ(M2 − M4_OU) | ΔlnZ(M2 − M4_Mat52) | min over all red-noise nulls |
|---|---|---|---|---|
| AFGL 2688 | +33.5 | +33.5 | +3.6 | **+3.6 (Mat52)** |
| IRAS 04296+3429 | +47.6 | +47.2 | +33.3 | +33.3 |
| IRAS 19500−1709 | +49.7 | +49.5 | +16.9 | +16.9 (Mat52) |
| IRAS 22223+4327 | +118.8 | +118.8 | +25.8 | +25.8 (Mat52) |
| IRAS 22272+5435 | +130.5 | +129.4 | +4.6 | **+4.6 (Mat52)** |
| IRAS 23304+6147 | +48.4 | +47.9 | +24.7 | +24.7 (Mat52) |

Adding a second OU component buys almost nothing over a single OU (ΔlnZ(M2 − M4_2OU) tracks
ΔlnZ(M2 − M4_OU) within 1.2 nats). The two-tier split therefore comes from the existing Matérn
nulls, not from M4_2OU:

- **Kernel-robust oscillatory (4):** IRAS 04296+3429, 19500−1709, 22223+4327, 23304+6147.
  M2 is preferred by ≥ 16.9 nats over every red-noise null tested.
- **Low-Q, kernel-sensitive oscillatory (2):** AFGL 2688 (+3.6 vs Matérn-5/2) and IRAS
  22272+5435 (+4.6). M2 is decisively preferred over the M4 baseline and both OU variants, but
  a smoother red-noise kernel brings the margin below 5.

## A3. Unguided [15, 250] d search, all 12 stars

M2 and M4 refit with P1 ∈ [15, 250] d, nlive 350, no Occam correction. No hits, ESS ≥ 1811.

| Star | P1 locked → unguided (d) | shift | ΔlnZ(M2−M4) locked → unguided | Q50 (Q95 / Q_res) | Change |
|---|---|---|---|---|---|
| AFGL 2688 | 62.2 → 68.9 | +10.8% | +8.35 → +10.81 | 1.92 (2.98 / 7.50) | still osc., resolved |
| IRAS 04296+3429 | 79.2 → 71.9 | −9.3% | +35.3 → +44.4 | 9.05 (17.4 / 13.5) | still osc.; **Q becomes a lower limit** |
| IRAS 05113+1347 | 96.6 → 76.3 | −21.0% | +0.38 → +3.64 | 1.78 | border → border |
| IRAS 05341+0852 | 52.4 → 60.3 | +15.1% | −0.69 → +1.75 | 2.07 | border → border |
| **IRAS 07134+1005** | 52.8 → 40.8 | −22.7% | **+0.43 → +7.24** | 1.46 (2.17 / 13.0) | **border → oscillatory under the unguided prior** |
| IRAS 19500−1709 | 34.8 → 37.7 | +8.4% | +20.6 → +23.0 | 2.34 | still osc. |
| IRAS 20000+3239 | 249.0 → 24.7 | −90.1% | −63.1 → −5.21 | 0.70 | still aperiodic |
| IRAS 21289+5815 | 176.2 → 16.9 | −90.4% | −417.4 → −10.5 | 0.50 | still aperiodic |
| IRAS 22223+4327 | 86.7 → 88.7 | +2.3% | +39.0 → +39.3 | 3.51 | unchanged |
| IRAS 22272+5435 | 132.1 → 126.9 | −3.9% | +19.5 → +20.8 | 1.83 | unchanged |
| IRAS 23304+6147 | 83.8 → 82.7 | −1.4% | +29.3 → +29.2 | 4.66 (8.10 / 6.21) | unchanged, Q still a lower limit |
| IRAS Z02229+6208 | 157.8 → 164.1 | +4.0% | +2.93 → +3.91 | 1.37 | border → border |

Follow-up rule (shift > 5% or status change) triggered for 8 stars. In each, M1H over a wide
[25, 200]² d window (Occam normalised to [15, 250]) loses to the unguided M2 by 21.2 nats
(05341) to 2135 nats (21289). No coherent flip.

Classification effects, stated plainly:
1. **IRAS 07134+1005 is prior-dependent.** Under the locked seed window it is borderline
   (+0.43). Under the global prior the posterior moves to P1 ≈ 40.8 d and M2 beats M4 by
   +7.24. It was not tested against M4_OU, M4_Mat52 or M4_2OU at the unguided period. The locked
   classification keeps it in the borderline tier with this prior dependence flagged.
2. **IRAS 04296+3429 coherence lifetime:** Q is resolved in the locked window (Q95 = 10.3 <
   Q_res = 12.2) but becomes a lower limit under the unguided prior (Q95 = 17.4 > Q_res = 13.5).
   Its oscillatory status is unchanged.
3. No oscillatory star is downgraded by the unguided prior.

## A4. Uncapped calibration (maxcall_inj = 1e6)

360 injection rows, 3 batches × 5 replicates per cell. **0 maxcall hits**, minimum ESS 551,
maximum ncall 150,708 (well below 1e6). Rates below are pooled over windows, with two-sided
95% Clopper-Pearson intervals in `expanded_calib_v38_summary.csv`.

| Regime | Truth | n | Result |
|---|---|---|---|
| OU null (04296, AFGL, 22223) | aperiodic | 45 | false oscillation 0/45; M4 preferred 45/45 |
| SHO Q=0.35 null (same windows) | aperiodic | 45 | false oscillation 0/45; M4 preferred 45/45 |
| Harm + cubic, linear detrend, 4 cadences | coherent | 60 | M1H recovery 60/60, M1H false M2 0/60; M1 recovery 0/60, M1 false M2 60/60 |
| Harm + cubic, spline-500 detrend, 4 cadences | coherent | 60 | M1H recovery 42/60, **M1H false M2 14/60** (12 on the 07134 cadence, 2 on 04296); M1 recovery 4/60, M1 false M2 41/60 |
| Low-amp M2 Q=2, A=0.03 (AFGL, 22223) | oscillatory | 30 | osc. vs M4 24/30; Q resolved 28/30; false M1/M1H 0/30 |
| Standard M2 Q=2, A=0.08 | oscillatory | 30 | osc. 30/30; Q resolved 30/30; false M1/M1H 0/30 |
| Standard M2 Q=5, A=0.08 | oscillatory | 30 | osc. 30/30; Q resolved 7/30; false M1/M1H 0/30 |
| Pure doublet, A=0.08, P2/P1 = 1.05 | coherent | 30 | M1 recovery 30/30, M1 false M2 0/30; **M1H recovery 6/30, M1H false M2 11/30** |
| Low-amp pure doublet, A=0.03 | coherent | 30 | M1 recovery 7/30, M1 false M2 0/30; **M1H recovery 0/30, M1H false M2 30/30** |

Pooled null false-oscillation: 0/90 (one-sided 95% upper limit 3.3%). On the 04296 window
the largest ΔlnZ(M2 − M4) is −7.76, and M4 wins 30/30.

### What M1H can and cannot do

M1H fixes the failure it was built for: under linear detrending, harmonic-plus-cubic coherent
signals that M1 misreads as quasi-periodic (60/60) are recovered by M1H (60/60).
**M1H is not a drop-in replacement for M1.** On pure doublets, which carry no harmonic or cubic
content, the eight extra harmonic and trend columns cost enough Occam penalty that M1H
prefers M2 in 11/30 standard-amplitude and 30/30 low-amplitude injections. In the low-amplitude
cells the false preference reaches −32 nats. A star where M1H loses to M2 is therefore not
evidence against coherence by itself. The real-star test only has force because both M1 and
M1H lose to M2 by large margins (≥ 19 nats for M1 and ≥ 38.7 nats for M1H). Neither
calibration set produces a margin that large under a coherent truth with linear detrending.
The one exception is spline-500 detrending on the 07134 cadence, where M1H's false M2 margin
reaches −78.8 nats, so the spline-detrended borderline stars are weaker cases.

Taking the better of M1 and M1H per injection removes the false M2 preferences for pure
doublets (0/30 standard, 0/30 low-amplitude) and for linear-detrended harm+cubic (0/60). It
does **not** remove them for spline-500 harm+cubic: 14/60 still prefer M2 under both coherent
models. Best-of recovery: 60/60 (linear harm+cubic), 42/60 (spline harm+cubic), 30/30
(standard doublet), 7/30 (low-amp doublet).

Legacy note: one v3.7 ratio-1.02 M1 replicate hit the old 120,000-call ceiling. v3.8 does not
rerun that cell. The new cells, all run at 1e6, have zero hits.

## A5. Reproducibility

Clean-room refit of AFGL 2688 from the archived v3.7 pipeline and prepared light curves, run
in a fresh checkout on a GitHub runner (165 s, no maxcall hits). **PASS**, all checks within
tolerance (lnZ ±1.5, ΔlnZ ±2.0, σ ±10%, Q ±20%):

| Quantity | Archived | Clean-room |
|---|---|---|
| lnZ(M2) | 1201.90 | 1201.86 |
| lnZ(M3), largest shift | 921.37 | 920.57 (−0.79) |
| ΔlnZ(M2 − M4) | 8.35 | 8.61 |
| ΔlnZ(M1 − M2) | −272.71 | −273.06 |
| Q50 | 1.9015 | 1.9026 |
| σ50 | 0.03385 | 0.03386 |
| Oscillatory / Q resolved | yes / yes | yes / yes |

The author ran this refit as an internal check, not an independent one. Deterministic summary
table and value regeneration (`scripts/verify_reproducibility.py --values`) rebuilds
`results/summary_tables/*` in an isolated temporary directory: byte-identical, PASS.

## Summary table notes

Table 2 in `results/summary_tables/table2_ladder.csv` preserves the secondary-band scale `s_b`
alongside the derived `v3.8` tier codes (`osc_robust`, `osc_kernel_sensitive`, `border`,
`aperiodic`).

## Files

`m1h_all12.csv`, `m4_2ou_osc6.csv`, `unguided_all12.csv`, `expanded_calib_v38.csv`,
`expanded_calib_v38_summary.csv`, `cleanroom_refit_AFGL2688.json`, `pytest_v38_dense_errors.json`,
`pytest_v38_cloud.log`, `v38_runtime.json`, `ACTIONS_RUN_ID`, checkpoints in `ckpt_real/` and
`ckpt_calib/`.

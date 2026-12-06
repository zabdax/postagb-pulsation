# Post-AGB Pulsation Audit (`v3.7`) — Independent Likelihood & Stress Audit Summary (Part 1)

**Scope & Freeze Compliance:** Audited the exact locked pipeline ([kaggle_q1_postagb_pipeline_v37.py](../../pipeline/kaggle_q1_postagb_pipeline_v37.py)) directly via import without modifying any file inside `results/v37/` (the authoritative locked `v3.7` deliverable directory in this repository) or `pipeline/`. All scripts reside under `tests/` and `scripts/`, and all audit outputs reside under `results/validation_v37_stress/`.

**Execution Provenance:**
- **Audit 1 & Audit 5:** Executed locally (Windows, Python 3.12.10) and verified independently in CI (GitHub Actions Ubuntu, Python 3.11).
- **Audits 2, 3 & 4:** Sharded across GitHub Actions (`zabdax/postagb-pulsation-audit-compute`, branch `stress-audit-v37`, commit `0aacb8d`, run `47367107582`, artifact bundle unpacked locally in `results/validation_v37_stress/_cloud_bundle/`, not published; its top-level files are the ones in this folder). Audit 4 was also executed independently end-to-end on local Windows and agreed with the cloud run within standard `dynesty` Monte Carlo scatter ($|\Delta\ln Z| < 1.0\text{ nat}$ across all 18 fits).

---

## Executive Summary of Findings & Failure Modes

| Severity | Audit | Finding | Locked `v3.7` Impact |
|---|---|---|---|
| **Pass** | Audit 1 | Dense-matrix Woodbury Eq. (1), `celerite2` GP + $-\sum \ln s_{b(i)}$ Jacobian Eq. (2), analytical Occam volume sign/multiplicity, $\sigma_\mu$ prior parity, and 100% of Table 1–4 / macro values agree within `< 3.1e-11` nats (math) and `0` discrepancies (tables/macros). | Core likelihood algebra and paper numbers are numerically verified. |
| **Pass (Nuance)** | Audit 1 | Updating `1.9205` to exact $\frac{1}{2}\chi^2_{1,0.95} = 1.9207294$ causes **0 changes at 3 d.p.** across all 12 cool stars. | Constant rounding has zero effect. |
| **Moderate** | Audit 1 | **Coarse 121-pt $\dot{P}$ profile log-grid quantization:** `~23%` grid spacing near $0.6\text{–}2.0\text{ d yr}^{-1}$ discretizes $|\dot{P}|_{95}$. E.g. `IRAS 23304+6147` jumps from `0.578` (121-pt grid) to `0.660 d/yr` (dense 2001-pt grid, crossing `0.6 d/yr`); `AFGL 2688` shifts `0.253 -> 0.308`; `IRAS 04296` `0.039 -> 0.044`; `IRAS 22272` `0.874 -> 0.854`; `IRAS Z02229` `0.874 -> 0.990`. | Table 3 upper limits are quantized by $\sim 10\text{–}20\%$, and 3 stars (`05113`, `07134`, `22272`) hit only a single grid point inside the 95% interval. |
| **Minor (Note)** | Audit 1 | `celerite2.terms.Matern32Term` hardcodes $d = \epsilon = 0.01\text{ rad d}^{-1}$ rather than $\epsilon \omega_0$, so at $\tau \gtrsim 100\text{ d}$ it departs slightly from the canonical Matérn-3/2 PSD while remaining an exact valid aperiodic $\omega^{-4}$ GP. | `M4` vs dense `C_obs` built with the same term agrees to `1.62e-12`, but `M4` is `celerite2`'s `Matern32Term` variant. |
| **Major** | Audit 2 | **`IRAS 04296+3429` period-window truncation (`±3%` around GLS $P_1=79.22\text{ d}$):** Widening to `±15%`, shifting by `-5%`, or running completely unguided (`[25, 200] d`) switches 99.985–99.99% of `M2` posterior mass onto the near-equal secondary GLS peak at $P_2 = 71.90\text{ d}$ ($P_{1,50} = 71.84\text{–}71.93\text{ d}$), boosting normalized $\ln Z_{M_2}$ by **`+8.18 to +8.49` nats** ($\Delta\ln Z_{M_2-M_4}$ rises from `+35.90` to `+43.83–+44.43`) and raising **$Q_{50}$ from `6.16` to `8.81–9.07` ($Q_{95} = 15.84\text{–}16.57 > Q_{\rm res} = 12.22$)**. | `IRAS 04296+3429` remains decisively oscillatory (`M2 >> M4` and `M2 >> M1`), but its `±3%` window selects a weaker secondary sub-peak and falsely makes $Q$ look strictly resolved below $Q_{\rm res}$ instead of upper-bound-limited (`Q95 > Qres`). |
| **Severe (Critical Boundary)** | Audit 3 | **Unmodeled 20% 2nd harmonic + cubic trend defeats `M1` completely (`100%` linear, `96.7%` spline500 false `M2` wins):** `M1` achieves `0/30` recovery and loses strongly to `M2` (`30/30` linear, median $\Delta\ln Z_{M_1-M_2} = -89.2$; `29/30` spline500, median `-39.0`), with `has_slow_power` failing to trigger in `30/30` linear runs. Even after `spline500` strips the cubic drift cleanly, the unmodeled $2/P_1$ harmonic (`0.016 mag`) forces `M2 >> M1`. | `M1` alone cannot protect against nonlinear multi-harmonic coherent pulsation; comparing against `M0` (harmonic model) in `v3.7` is strictly necessary whenever harmonic structure exists. |
| **Major** | Audit 3 | **Detection & resolution cliffs + heavy tails:** At $A=0.03\text{ mag}$, `M1` recovery drops to `2/30 = 6.7%` (`0/30` false `M2`); at tight $P_2/P_1 = 1.02$ ($\Delta f \approx$ Rayleigh limit on 9.31 yr), `M1` recovers `4/20 = 20.0%` (`0/10` on `07134`), vs `20/20 = 100%` at $P_2/P_1 = 1.12$. Unclipped 5% $4\sigma$ outliers cut `M1` recovery to `10/30 = 33.3%` (`1/15` on `07134`), recovered back to `22/30 = 73.3%` by `v3.7`'s `clip3sig` (`0/30` false `M2` either way). | Low-S/N (`0.03 mag`), sub-Rayleigh close doublets, and unclipped outliers degrade coherent-doublet `M1` sensitivity into the inconclusive band (`|ΔlnZ| < 5`), though none spuriously create false `M2` detections. |
| **Moderate (Compute Budget)** | Audit 3 | **`maxcall_inj = 120,000` saturation on `IRAS 04296` aperiodic null:** `15/15` `RealTerm_OU` (`min_ess = 51.5`) and `14/15` `SHO_Q035` (`min_ess = 97.3`) runs on `IRAS 04296` hit `maxcall_inj` (`0` hits on `IRAS 07134`, `min_ess >= 570`). Still `0/60` false oscillations (`[0%, 11.6%]`, $\max \Delta\ln Z_{M_2-M_4} = -4.45$). | Only affects synthetic injection budget (`120k`); `v3.7` real star runs use `maxcall_real = 2.5M` and converge cleanly (`hit_maxcall = False`). |
| **Major** | Audit 4 | **Kernel-family sensitivity under exact Matérn-5/2 (`M4_Mat52`):** While `M2` strongly beats `M4_OU` (`+33.5 to +129.4` nats) and a 3-mode coherent model `M1_3mode` fails completely (`-139.8 to -1429.9` nats) across all 6 oscillatory stars, switching the red-noise null from `M4` (`~ω⁻⁴`) to a smoother exact Matérn-5/2 (`~ω⁻⁶`) drops **2 of the 6 oscillatory stars below `ΔlnZ >= +5`**: **`AFGL 2688` (`+8.35 -> +3.65`)** and **`IRAS 22272+5435` (`+19.45 -> +4.57`)**. Four stars (`04296`, `22223`, `23304`, `19500`) remain `>= +16.86`. | The `+5` oscillation classification for low-$Q$ stars (`AFGL 2688`, `IRAS 22272+5435`, $Q_{50} < 2$) is sensitive to steep $\omega^{-6}$ aperiodic PSD tails (still preferred by $+3.65$ and $+4.57$ nats, i.e. Jeffreys moderate/strong rather than decisive $\ge 5$). |
| **Minor (Stats Reporting)** | Audit 5 | `sigma_50` correlates strongly with `P_1` across all subsets ($\rho = +0.888\text{–}+1.000$, exact Kendall $p \le 0.017$), whereas weak `Q_50`–`P_1` correlation vanishes within the 6 oscillators ($\rho = -0.143, p = 0.79$). `scipy.stats.spearmanr` produces asymptotic artifacts (`p = 0.0` at $n=3$, `1.4e-24` at $n=5$); exact `kendalltau` should always be cited for small $n$. | Small-sample correlation claims must quote exact Kendall $\tau, p$ rather than asymptotic Spearman $p$. |

---

## Audit 1: Independent Dense-Matrix Likelihood & Math Verification

Implemented in [test_likelihood_math_v37.py](../../tests/test_likelihood_math_v37.py) (`pytest -v tests/test_likelihood_math_v37.py` -> **5 passed in 79.57 s** on latest local verification, earlier logged in `pytest_audit1.log` (local console log, not published) in 53.73 s; **5 passed in 15.20 s** on GitHub Actions Linux).

### 1.1 Woodbury Eq. (1) vs Dense Cholesky (`N = 120`, 3 bands, unequal uncertainties, $s_b \neq 1$, nonzero jitter)
Evaluated exact $\ln \mathcal{N}(\mathbf{y} \mid \mathbf{0}, \mathbf{D} + \mathbf{X}\boldsymbol{\Lambda}\mathbf{X}^\top)$ via `scipy.linalg.cho_factor`/`cho_solve` against `pipeline`'s Woodbury Eq. (1) ([audit1_eq1_errors.json](./audit1_eq1_errors.json)):

| Model | Max Abs Error vs Dense Cholesky ($\text{nats}$) | Threshold (`< 1e-10`) |
|---|---:|---|
| $M_0$ | `3.09e-11` (`3.0866e-11`) | PASS |
| $M_1$ | `1.13e-11` (`1.1255e-11`) | PASS |
| $M_{1,\mathrm{AM}}$ | `1.58e-11` (`1.5774e-11`) | PASS |
| $M_3$ | `2.28e-11` (`2.2823e-11`) | PASS |

*Diagnostic note:* Under artificial high-$\chi^2$ stress tests where covariance condition numbers reached $\sim 10^5$, `M_1` reached `1.19e-10` and `eigh`-based `scipy.stats.multivariate_normal.logpdf` differed up to `6.68e-10`; under well-posed realistic multi-band parameters, all four models match exact Cholesky to $< 3.1 \times 10^{-11}$.

### 1.2 GP Offset Marginalization & Jacobian Eq. (2) vs Dense $\mathbf{C}_{\rm obs} = \mathbf{S}\mathbf{K}\mathbf{S} + \mathbf{D} + \sigma_\mu^2 \mathbf{X}_{\rm band}\mathbf{X}_{\rm band}^\top$
Verified exact equivalence between dense Cholesky in original magnitude space and `celerite2` rescaled-space Eq. (2) including $-\sum_i \ln s_{b(i)}$ ([audit1_eq2_errors.json](./audit1_eq2_errors.json)):

| Kernel | Parameter Regime | Max Abs Error ($\text{nats}$) | Threshold (`< 1e-10`) |
|---|---|---:|---|
| `SHOTerm` ($M_2$) | $Q = 3.8$ | `2.84e-13` | PASS |
| `SHOTerm` ($M_2$) | $Q = 0.52$ | `1.71e-13` | PASS |
| `SHOTerm` ($M_2$) | $Q = 12.5$ | `5.26e-13` | PASS |
| `SHOTerm` ($M_2$) | $Q = 0.35$ | `5.12e-13` | PASS |
| `Matern32Term` ($M_4$) | $\rho = 25.0\text{ d}$ | `1.71e-13` | PASS |
| `Matern32Term` ($M_4$) | $\rho = 180.0\text{ d}$ | `1.14e-12` | PASS |
| `Matern32Term` ($M_4$) | $\rho = 650.0\text{ d}$ | `1.62e-12` | PASS |

*Code anomaly noted:* `celerite2.terms.Matern32Term` defines the imaginary pole offset as a fixed constant `d = eps = 0.01` rad d$^{-1}$ rather than `eps * w0`, which causes `Matern32Term` to diverge slightly from the textbook Matérn-3/2 covariance at long correlation timescales ($\tau = \rho \gtrsim 100\text{ d}$). Within `celerite2`'s definition, the GP factorization, offset Woodbury term, and $-\sum \ln s_{b(i)}$ Jacobian match dense Cholesky to $\le 1.62 \times 10^{-12}$.

### 1.3 Prior Parity ($\sigma_\mu$) & Occam Sign Audit
Verified via brute-force 2D numerical quadrature over per-band magnitude offsets $(\mu_0, \mu_1)$ on a 2-band toy dataset ([audit1_prior_occam_errors.json](./audit1_prior_occam_errors.json)):

| $\sigma_\mu$ ($\text{mag}$) | Linear vs GP Zero-Kernel Diff | 2D Quad vs Eq. (1) Woodbury Err | 2D Quad vs Eq. (2) GP Err |
|---:|---:|---:|---:|
| `0.15` | `3.55e-15` | `3.55e-14` | `1.42e-14` |
| `0.50` | `3.55e-15` | `4.62e-14` | `0.0` |
| `1.25` | `7.11e-15` | `5.33e-14` | `3.55e-15` |

Analytical Occam prior-volume penalty relative to `[15, 250] d` (`±3%` window):
- Single-period factor: `occam_1x = -3.847508125214282` (`occam_1d_err = 0.0` vs direct 1D log-uniform normalization).
- Two-period factor: `occam_2x = -7.6950162504285675` (`occam_2d_err = 0.0` vs direct 2D log-uniform normalization).

### 1.4 Profile-Likelihood $|\dot{P}|_{95}$ Threshold (`1.9205` vs `1.92073`) & Grid Quantization Discovery
Checked all 12 cool stars on both `v3.7`'s 121-point grid (`2.0 * (1e-5 / 2.0)^(k / 59)`) and a dense 2001-point grid ([profile_pdot_constant_check.csv](./profile_pdot_constant_check.csv)):

| Star | $P_1$ ($\text{d}$) | $\dot{P}_{\rm MLE}$ ($\text{d yr}^{-1}$) | `v3.7` Grid 95% Interval | Dense Grid 95% Interval | `v3.7` $|\dot{P}|_{95}$ (`1.9205` = `exact`) | Dense $|\dot{P}|_{95}$ (`1.9205` = `exact`) | Shift (`dense - grid`) |
|---|---:|---:|---|---|---:|---:|---:|
| `AFGL 2688` | `62.18` | `-0.197` | `[-0.253, -0.110]` | `[-0.308, -0.092]` | `0.253` | `0.308` | `+0.055` (`+22%`) |
| `IRAS 04296+3429` | `79.22` | `+0.021` | `[-0.001, +0.039]` | `[+0.000, +0.044]` | `0.039` | `0.044` | `+0.005` (`+12%`) |
| `IRAS 05113+1347` | `96.60` | `-0.664` | `[-0.711, -0.711]` * | `[-0.718, -0.610]` | `0.711` | `0.718` | `+0.007` (`+1%`) |
| `IRAS 05341+0852` | `52.41` | `-0.030` | `[-0.110, +0.073]` | `[-0.134, +0.078]` | `0.110` | `0.134` | `+0.024` (`+21%`) |
| `IRAS 07134+1005` | `52.78` | `-1.724` | `[-1.626, -1.626]` * | `[-1.748, -1.700]` | `1.626` | `1.748` | `+0.122` (`+7%`) |
| `IRAS 19500-1709` | `34.78` | `-0.045` | `[-0.059, -0.026]` | `[-0.068, -0.024]` | `0.059` | `0.068` | `+0.009` (`+15%`) |
| `IRAS 20000+3239` | `249.02` | `+1.293` | `[+1.075, +1.626]` | `[+0.878, +1.716]` | `1.626` | `1.716` | `+0.090` (`+6%`) |
| `IRAS 21289+5815` | `176.17` | `+1.438` | `[+1.322, +1.626]` | `[+1.210, +1.664]` | `1.626` | `1.664` | `+0.038` (`+2%`) |
| `IRAS 22223+4327` | `86.73` | `+0.119` | `[+0.090, +0.136]` | `[+0.088, +0.150]` | `0.136` | `0.150` | `+0.014` (`+10%`) |
| `IRAS 22272+5435` | `132.06` | `-0.808` | `[-0.874, -0.874]` * | `[-0.854, -0.762]` | `0.874` | `0.854` | `-0.020` (`-2%`) |
| **`IRAS 23304+6147`** | `83.82` | `-0.522` | `[-0.578, -0.382]` | `[-0.660, -0.382]` | **`0.578`** | **`0.660`** | **`+0.082` (`+14%`)** |
| `IRAS Z02229+6208` | `157.79` | `+0.842` | `[+0.711, +0.874]` | `[+0.696, +0.990]` | `0.874` | `0.990` | `+0.116` (`+13%`) |

*\*Single active point inside $\Delta\mathrm{NLL} \le 1.9205$ on the coarse 121-pt grid (`~23%` log spacing).*
- Switching `1.9205` $\to$ `1.9207294` changes **0 Table 3 values** at 3 d.p. (`grid_3dp_match = True` and `dense_3dp_match = True` for 12/12 stars).
- However, discrete 121-pt grid spacing introduces substantial quantization error (up to `+22%`), pushing `IRAS 23304+6147` from `< 0.6` (`0.578`) to `> 0.6` (`0.660 d yr^-1`) and causing `IRAS 07134+1005` (`MLE = -1.724`) to report an upper bound `1.626` strictly below its own MLE because the next grid step (`2.0`) exceeded $\Delta\mathrm{NLL} = 1.9205$.

### 1.5 End-to-End Summary Table & Core Value Parity
All 87 core `v3.7` values and every numeric/categorical cell of `table1_sample.csv`..`table4_tess.csv` match `results/v37/results/*.csv` with **0 discrepancies**.

---

## Audit 2: Period-Window, Seed-Offset & Occam Correction Validation

Executed via [audit_period_windows_v37.py](../../scripts/audit_period_windows_v37.py) across 5 sharded cloud workers ([period_window_audit.csv](./period_window_audit.csv)). Every fit converged cleanly with **`hit_maxcall = False` (0/45 fits)** and **`min_ess >= 1235.3`** (`1235.3–2528.6`). Note `unguided_wide` uses `[25, 200] d` (`nlive = 350`) with zero analytical Occam penalty; normalizing its period prior from `[25, 200] d` to `v3.7`'s `[15, 250] d` shifts $\ln Z$ by $\ln[\ln(200/25)/\ln(250/15)] = -0.3023\text{ nats}$ (`dlnZ_M2_M4_norm15_250`).

| Star | Config | $P_{1,\text{seed}}$ ($\text{d}$) | $\Delta\ln Z_{M_1-M_2}$ | $\Delta\ln Z_{M_2-M_4}$ | $\Delta\ln Z_{M_2-M_4}^{\rm norm}$ | $\ln Z_{M_2}^{\rm norm}$ Shift | $P_{1,50}$ $[2.5\%, 97.5\%]$ ($\text{d}$) | Frac in `base_pm3` | $Q_{50}$ $[2.5\%, 95\%]$ | $\sigma_{50}$ | `min_ess` |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---:|---:|
| **`IRAS 04296+3429`** | `base_pm3` | `79.22` | `-133.75` | `+35.90` | `+35.90` | `0.00` | `77.17 [76.86, 78.43]` | `1.0000` | `6.16 [3.80, 9.92]` | `0.0399` | `1766` |
| *($P_2 = 71.90\text{ d}$,* | `wide_pm15` | `79.22` | `-140.69` | `+43.83` | `+43.83` | **`+8.18`** | **`71.84 [69.43, 74.18]`** | **`0.00015`** | **`9.07 [4.79, 16.43]`** | `0.0400` | `1809` |
| *$Q_{\rm res}=12.22$)* | `offset_p5` | `79.22` | `-138.38` | `+40.24` | `+40.24` | `+3.72` | `75.24 [74.88, 76.79]` | `0.0220` | `7.23 [4.29, 12.05]` | `0.0395` | `1825` |
| | `offset_m5` | `79.22` | `-142.99` | `+43.67` | `+43.67` | **`+8.49`** | **`71.92 [69.57, 74.61]`** | **`0.00032`** | **`8.97 [4.90, 15.84]`** | `0.0401` | `1795` |
| | `unguided_wide` | `—` | `-142.19` | `+44.73` | `+44.43` | **`+8.31`** | **`71.93 [69.62, 74.36]`** | **`0.00010`** | **`8.81 [4.84, 16.57]`** | `0.0403` | `2529` |
| **`IRAS 22272+5435`** | `base_pm3` | `132.06` | `-1489.48` | `+19.86` | `+19.86` | `0.00` | `131.15 [128.25, 135.60]` | `1.0000` | `1.80 [1.24, 2.65]` | `0.0997` | `1546` |
| *($P_2 = 120.95\text{ d}$,* | `wide_pm15` | `132.06` | `-1489.60` | `+20.05` | `+20.05` | `+0.61` | `127.04 [116.37, 140.47]` | `0.3475` | `1.85 [1.26, 2.61]` | `0.0975` | `1635` |
| *$Q_{\rm res}=4.35$)* | `offset_p5` | `132.06` | `-1489.41` | `+19.92` | `+19.92` | `+0.04` | `129.85 [125.09, 141.25]` | `0.5540` | `1.84 [1.26, 2.61]` | `0.0999` | `1542` |
| | `offset_m5` | `132.06` | `-1490.42` | `+20.78` | `+20.78` | `+0.97` | `126.56 [115.87, 136.52]` | `0.3623` | `1.87 [1.30, 2.66]` | `0.0970` | `1575` |
| | `unguided_wide` | `—` | `—` | `+20.15` | `+19.84` | `+0.59` | `126.80 [116.05, 140.26]` | `0.3467` | `1.83 [1.26, 2.58]` | `0.0975` | `2203` |
| **`IRAS 05341+0852`** | `base_pm3` | `52.41` | `-19.32` | `-1.04` | `-1.04` | `0.00` | `52.38 [50.92, 53.90]` | `1.0000` | `2.15 [0.91, 5.48]` | `0.0217` | `1235` |
| *($N=88$, $P_2=28.91\text{ d}$,* | `wide_pm15` | `52.41` | `-20.16` | `+0.59` | `+0.59` | `+1.57` | `53.14 [45.09, 59.86]` | `0.2320` | `2.05 [0.97, 5.34]` | `0.0219` | `1273` |
| *$Q_{\rm res}=8.88$)* | `offset_p5` | `52.41` | `-20.61` | `+0.42` | `+0.42` | `+1.33` | `55.49 [49.89, 60.25]` | `0.2560` | `2.07 [0.93, 5.12]` | `0.0219` | `1285` |
| | `offset_m5` | `52.41` | `-20.82` | `+0.48` | `+0.48` | `+1.15` | `49.96 [45.05, 54.42]` | `0.3407` | `1.99 [0.87, 4.81]` | `0.0215` | `1271` |
| | `unguided_wide` | `—` | `-16.13` | `+1.97` | `+1.67` | `+2.44` | `60.21 [35.26, 96.93]` | `0.0928` | `2.00 [0.93, 5.09]` | `0.0223` | `1918` |

**Key Conclusions from Audit 2:**
1. **Occam Correction Accuracy:** On unimodal `IRAS 22272+5435`, the analytical `base_pm3` Occam correction (`-3.8475` nats on `M2`, `-7.6950` on `M1`) reproduces the unguided `[25, 200] d` normalized evidence to `0.59` nats ($\Delta\ln Z_{M_2-M_4}$: `+19.86` vs `+19.84`), proving the formula carries zero hidden offset when the GLS seed captures the dominant mode.
2. **`IRAS 04296+3429` Boundary Clipping Defect:** On `IRAS 04296+3429`, the linear GLS pre-whitening amplitudes at $P_1 = 79.22\text{ d}$ (`0.0197 mag`) and $P_2 = 71.90\text{ d}$ (`0.0176 mag`) are nearly equal. Under the single-mode GP `M2`, the `71.9 d` mode actually carries **+8.31 nats higher evidence** (`unguided_wide`, zero alias ambiguity) and higher $Q_{50} \approx 8.81\text{–}9.07$ ($Q_{95} \approx 15.84\text{–}16.57 > Q_{\rm res} = 12.22$). Thus `±3%` truncation around GLS $P_1$ excluded `99.99%` of the global `M2` posterior mass, depressing $\Delta\ln Z_{M_2-M_4}$ by `~8 nats` and falsely bounding $Q_{95}$ (`10.31` in `v3.7`, `9.92` in `base_pm3`) below $Q_{\rm res}$. Even in `unguided_wide`, `IRAS 04296+3429` stays overwhelmingly oscillatory ($\Delta\ln Z_{M_2-M_4}^{\rm norm} = +44.43$) and stochastically broadened ($\Delta\ln Z_{M_1-M_2} = -142.19$).
3. **`IRAS 05341+0852` Robustness:** Across all 5 window specs—including full unguided `[25, 200] d` where posterior period mass spreads across `[35.3, 96.9] d`—`IRAS 05341+0852` remains strictly $\Delta\ln Z_{M_2-M_4} \le +1.67$ (normalized) and $\Delta\ln Z_{M_1-M_2} \le -16.13$, confirming its red-noise classification is not an artifact of the `±3%` seed window.

---

## Audit 3: Expanded Injection-Recovery & Model-Misspecification Grid

Executed across 10 GitHub Actions runners (`350` realizations across 58 batches on bracketing real cadences `IRAS 07134+1005` 9.31 yr and `IRAS 04296+3429` 16.96 yr top-2 bands; total worker CPU time `32,870.99 s` = `9.13 hr`; [audit_expanded_calib_v37.py](../../scripts/audit_expanded_calib_v37.py), [expanded_calibration_summary.csv](./expanded_calibration_summary.csv)). *Methodological note:* synthetic `M1`/`M2` grid runs passed exact injected periods $(P_1, P_2)$ as seeds, whereas `aperiodic_*` and `harmonic_cubic_linear` also evaluated pipeline `gls_prewhiten_seeds`.

### 3.1 Pooled Performance & Exact 95% Clopper–Pearson CIs

| Sub-Regime | Cadence | $N_{\rm rep}$ | Primary Metric | $k / n$ | Rate | 95% Clopper–Pearson CI | Med $\Delta\ln Z_{M_1-M_2}$ | Med $\Delta\ln Z_{M_2-M_4}$ | Med $Q_{50}$ | `min_ess` | `hit_maxcall` | Secondary Diagnostic |
|---|---|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---|
| `low_amp_A003_M1` | **POOLED** | 30 | `M1` recovery ($\Delta\ln Z \ge 5$) | `2/30` | `6.7%` | `[0.8%, 22.1%]` | `+0.23` | `+50.85` | `72.56` | `568.5` | `0/30` | False `M2`: **`0/30`** (`[0%, 11.6%]`) |
| `low_amp_A003_M2_Q2` | **POOLED** | 30 | `M1` false pos. ($\Delta\ln Z \ge 5$) | `0/30` | `0.0%` | `[0.0%, 11.6%]` | `-183.70` | `+7.77` | `2.16` | `569.7` | `0/30` | `M2>M4`: `19/30` (`[43.9%, 80.1%]`), `Q_res`: `27/30` (`[73.5%, 97.9%]`) |
| `low_amp_A003_M2_Q5` | **POOLED** | 30 | `M1` false pos. ($\Delta\ln Z \ge 5$) | `0/30` | `0.0%` | `[0.0%, 11.6%]` | `-159.26` | `+15.49` | `4.60` | `571.4` | `0/30` | `M2>M4`: `27/30` (`[73.5%, 97.9%]`), `Q_res`: `5/30` (`[5.6%, 34.7%]`) |
| `ratio_102_M1` ($1.02\times$) | **POOLED** | 20 | `M1` recovery ($\Delta\ln Z \ge 5$) | `4/20` | `20.0%` | `[5.7%, 43.7%]` | `+2.83` | `+104.09` | `276.84` | `574.1` | **`1/20`** | False `M2`: **`0/20`** (`[0%, 16.8%]`) |
| `ratio_102_M2_Q2` | **POOLED** | 20 | `M1` false pos. ($\Delta\ln Z \ge 5$) | `0/20` | `0.0%` | `[0.0%, 16.8%]` | `-484.15` | `+12.26` | `2.21` | `540.1` | `0/20` | `M2>M4`: `14/20` (`[45.7%, 88.1%]`) |
| `ratio_112_M1` ($1.12\times$) | **POOLED** | 20 | `M1` recovery ($\Delta\ln Z \ge 5$) | `20/20` | `100.0%` | `[83.2%, 100.0%]` | `+28.79` | `+82.18` | `41.83` | `577.9` | `0/20` | False `M2`: **`0/20`** (`[0%, 16.8%]`) |
| `ratio_112_M2_Q2` | **POOLED** | 20 | `M1` false pos. ($\Delta\ln Z \ge 5$) | `0/20` | `0.0%` | `[0.0%, 16.8%]` | `-490.79` | `+10.35` | `1.88` | `586.9` | `0/20` | `M2>M4`: `14/20` (`[45.7%, 88.1%]`) |
| `outliers_unclipped` | **POOLED** | 30 | `M1` recovery ($\Delta\ln Z \ge 5$) | `10/30` | `33.3%` | `[17.3%, 52.8%]` | `+3.41` | `—` | `66.04` | `580.9` | `0/30` | False `M2`: **`0/30`** (`[0%, 11.6%]`) |
| `outliers_clip3sig` | **POOLED** | 30 | `M1` recovery ($\Delta\ln Z \ge 5$) | `22/30` | `73.3%` | `[54.1%, 87.7%]` | `+7.09` | `—` | `73.05` | `571.9` | `0/30` | False `M2`: **`0/30`** (`[0%, 11.6%]`) |
| `aperiodic_RealTerm_OU` | **POOLED** | 30 | False osc. ($\Delta\ln Z_{M_2-M_4}\ge 5$) | `0/30` | `0.0%` | `[0.0%, 11.6%]` | `—` | `-25.28` | `0.56` | **`51.5`** | **`15/30`** | `M4` wins ($\le -5$): `30/30`, $\max=-5.78$ |
| `aperiodic_SHO_Q035` | **POOLED** | 30 | False osc. ($\Delta\ln Z_{M_2-M_4}\ge 5$) | `0/30` | `0.0%` | `[0.0%, 11.6%]` | `—` | `-18.99` | `0.59` | **`97.3`** | **`14/30`** | `M4` wins ($\le -5$): `28/30`, $\max=-4.45$ |
| **`harmonic_cubic_linear`** | **POOLED** | 30 | `M1` recovery ($\Delta\ln Z \ge 5$) | **`0/30`** | **`0.0%`** | `[0.0%, 11.6%]` | **`-89.17`** | `—` | `9.30` | `584.2` | `0/30` | **False `M2` (`≤-5`): `30/30 = 100.0%` `[88.4%, 100%]`** |
| **`harmonic_cubic_spline500`** | **POOLED** | 30 | `M1` recovery ($\Delta\ln Z \ge 5$) | **`0/30`** | **`0.0%`** | `[0.0%, 11.6%]` | **`-38.98`** | `—` | `14.11` | `580.6` | `0/30` | **False `M2` (`≤-5`): `29/30 = 96.7%` `[82.8%, 99.9%]`** |

### 3.2 Cadence Split (`IRAS 07134+1005` 9.31 yr vs `IRAS 04296+3429` 16.96 yr) & Misspecification Diagnosis
1. **Low-$A$ (`0.03 mag`) & Tight-Doublet (`1.02x`) Sensitivity Split:**
   - `low_amp_A003_M1`: `2/15` (`13.3%`, `[1.7%, 40.5%]`) on 16.96 yr vs `0/15` (`0%`, `[0%, 21.8%]`) on 9.31 yr.
   - `low_amp_A003_M2_Q2` oscillation detection ($\Delta\ln Z_{M_2-M_4} \ge 5$): `15/15` on `04296` (med `+12.51`) vs only `4/15` (`26.7%`) on `07134` (med `+3.16`); `Q5` gives `15/15` (med `+31.19`) vs `12/15` (`80.0%`, med `+10.76`).
   - `ratio_102_M1`: `4/10` (`40.0%`, `[12.2%, 73.8%]`, `1` `hit_maxcall`) on 16.96 yr vs `0/10` (`0%`, `[0%, 30.8%]`) on 9.31 yr, where $\Delta f \approx 2.3 \times 10^{-4}\text{ d}^{-1}$ falls below the ~3400 d Rayleigh resolution limit ($2.9 \times 10^{-4}\text{ d}^{-1}$).
2. **`4σ` Non-Gaussian Outliers:**
   - Unclipped outliers suppress `M1` recovery to `9/15` (`60.0%`) on `04296` and **`1/15` (`6.7%`, med $\Delta\ln Z = +1.33$) on `07134`**.
   - Enabling `v3.7` `clip3sig` (iteratively clipping `11` points median on `07134`, `37` on `04296`—also clipping some genuine pulsation extrema on multi-band peaks) boosts recovery to **`13/15` (`86.7%`, `[59.5%, 98.3%]`)** on `04296` and **`9/15` (`60.0%`, `[32.3%, 83.7%]`)** on `07134`, with **`0/30` false `M2` wins**.
3. **Aperiodic Nulls & Nested-Sampling Budget Exhaustion:**
   - Across `RealTerm` OU ($\tau \in [20, 150]\text{ d}$) and overdamped SHO ($Q=0.35$, $\rho \in [40, 150]\text{ d}$), false-oscillation rate is `0/60` (`[0%, 11.6%]` per kernel, `[0%, 6.0%]` combined).
   - **Important compute-budget bug found in `v3.7` injection settings:** On the `IRAS 04296+3429` cadence ($N \approx 1161$ top-2 bands), **`15/15` `RealTerm_OU` (`min_ess = 51.45`, med `154.5`) and `14/15` `SHO_Q035` (`min_ess = 97.28`, med `510.7`) exhausted `maxcall_inj = 120,000`** (`0/30` hits on `IRAS 07134+1005`, `min_ess >= 570`). While `M4` still won strongly (`-93.9` to `-6.9` nats), `maxcall_inj = 120,000` is too tight for large-$N$ GP injection fits.
4. **Coherent Doublet + 20% 2nd Harmonic + 0.10 mag Cubic Trend (`harmonic_cubic_*`):**
   - `has_slow_power` stayed `False` in `30/30` `linear`-detrended realizations because linear regression absorbs most of the odd cubic term $0.10\,t_{\rm norm}^3$ without triggering the $>400\text{ d}$ GLS amplitude ratio test.
   - More critically, **`harmonic_cubic_spline500` completely removes the cubic trend yet still triggers `29/30` (`96.7%`) false `M2` wins** (med $\Delta\ln Z_{M_1-M_2} = -75.1$ on `04296`, `-27.3` on `07134`; max `+4.94` still inconclusive; inflated $Q_{50} = 18.47$ and `12.81`, $Q_{95} = 50.0$ and `33.8` $> Q_{\rm res}$). This happens because **`M1` omits the `2/P1` harmonic (`0.016 mag`)**, leaving unmodeled periodic power that `M2` absorbs as apparent stochastic broadening. This proves the `M0` (harmonic) comparator in the full `v3.7` pipeline is mandatory—`M1` alone is fragile to nonsinusoidal light-curve shapes.

---

## Audit 4: Alternative Red-Noise Kernels & 3-Mode Stationary Comparator (`6` Oscillatory Stars)

Executed via [audit_alt_models_v37.py](../../scripts/audit_alt_models_v37.py) across 5 cloud workers (and verified independently locally on Windows; [alt_models_osc6.csv](./alt_models_osc6.csv)). Every fit converged cleanly with **`hit_maxcall = False` (0/20 cloud fits)** and **`min_ess >= 1340.0`**. Exact dense Cholesky cross-check of `M4_Mat52` (`M4_Mat52_dense`) agreed to `0.0004` nats (`AFGL 2688`: `1198.2516` dense vs `1198.2520` $O(N)$) and `0.0614` nats (`IRAS 23304+6147`: `1016.6218` vs `1016.5604`).

| Star | $N_{\rm obs}$ | $P_3$ ($\text{d}$) | $A_3$ ($\text{mag}$) | $\Delta\ln Z_{M_1-M_2}^{\rm locked}$ | $\Delta\ln Z_{M_{1,\text{3-mode}}-M_2}$ | Gain ($M_{1,3}-M_1$) | $\Delta\ln Z_{M_2-M_4}^{\rm locked}$ | $\Delta\ln Z_{M_2-M_{4,\mathrm{OU}}}$ | $\Delta\ln Z_{M_2-M_{4,\mathrm{Mat52}}}$ | `min_ess` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `IRAS 22223+4327` | 1122 | `116.32` | `0.0188` | `-895.66` | **`-823.88`** | `+71.78` | `+38.95` | `+118.77` | **`+25.84`** | `1725` |
| `IRAS 04296+3429` | 1321 | `52.17` | `0.0110` | `-133.36` | **`-139.84`** | `-6.49` | `+35.26` | `+47.19` | **`+33.29`** | `1761` |
| `IRAS 23304+6147` | 389 | `82.26` | `0.0120` | `-197.23` | **`-175.81`** | `+21.42` | `+29.32` | `+47.94` | **`+24.68`** *(dense `+24.61`)* | `1340` |
| `IRAS 19500-1709` | 840 | `42.63` | `0.0132` | `-542.83` | **`-517.93`** | `+24.90` | `+20.60` | `+49.46` | **`+16.86`** | `1560` |
| **`IRAS 22272+5435`** | 1134 | `162.86` | `0.0401` | `-1488.96` | **`-1429.92`** | `+59.04` | `+19.45` | `+129.36` | **`+4.57`** *(loc `+4.77`)* | `1560` |
| **`AFGL 2688`** | 450 | `113.07` | `0.0108` | `-272.71` | **`-270.11`** | `+2.60` | `+8.35` | `+33.49` | **`+3.65`** *(loc `+3.74`, dense `+3.65`)* | `1382` |

**Key Conclusions from Audit 4:**
1. **3-Mode Stationary Model Rejected:** Adding a third stationary coherent mode with full Occam prior adjustment improves over 2-mode $M_1$ by `+2.6 to +71.8` nats on 5/6 stars, but remains `-139.8` to `-1429.9` nats below $M_2$ across all 6 oscillatory stars. Phase incoherence is not merely an unmodeled 3rd coherent beat.
2. **OU Kernel Comparison:** All 6 stars reject pure OU red noise (`RealTerm`) even more overwhelmingly (`+33.49` to `+129.36` nats) than `v3.7` `M4`.
3. **Matérn-5/2 Kernel-Choice Boundary (`AFGL 2688` & `IRAS 22272+5435`):** Using a twice-differentiable exact Matérn-5/2 GP ($\mathrm{PSD} \propto \omega^{-6}$) preserves decisive oscillation evidence ($\ge +16.86$ nats) on the 4 higher-$Q$ or sharper-peak stars (`04296`, `22223`, `23304`, `19500`), **but drops `IRAS 22272+5435` (`+4.57` cloud / `+4.77` local) and `AFGL 2688` (`+3.65` cloud / `+3.74` local) below the paper's `ΔlnZ >= +5` decisive threshold.** Physically, both stars have low $Q_{50} < 2$ (`1.81` and `1.90`), where the broader Lorentzian hump overlaps more substantially with a smooth Matérn-5/2 red-noise rollover—making `+3.65` and `+4.57` moderate/strong Jeffreys support rather than cutoff-insensitive decisive evidence.

---

## Audit 5: Exploratory Correlations on Locked `v3.7` Data

Computed via [audit_correlations_v37.py](../../scripts/audit_correlations_v37.py) across `all_12_cool`, `oscillatory_6`, and `resolved_osc_5` ([correlations_v37.csv](./correlations_v37.csv)):

| Subset ($n_{\rm valid}$) | Variable Pair | Spearman $\rho$ | Spearman $p$ *(asymptotic!)* | Kendall $\tau$ | Kendall $p$ *(exact)* | Interpretation |
|---|---|---:|---:|---:|---:|---|
| `all_12_cool` (`12`) | `sigma_50` vs `P_1` | **`+0.888`** | `1.14e-4` | **`+0.727`** | **`4.99e-4`** | **Robust positive scaling** (longer $P_1$ $\to$ larger stochastic amplitude) |
| `oscillatory_6` (`6`) | `sigma_50` vs `P_1` | **`+0.943`** | `4.80e-3` | **`+0.867`** | **`0.0167`** | **Persists within oscillatory shells** |
| `resolved_osc_5` (`5`) | `sigma_50` vs `P_1` | **`+1.000`** | *`1.40e-24` (artifact)* | **`+1.000`** | **`0.0167`** | Strictly monotonic among resolved $Q$ shells |
| `all_12_cool` (`12`) | `Q_50` vs `P_1` | `-0.559` | `0.0586` | `-0.455` | `0.0447` | Driven by long-$P_1$ red-noise stars (`20000`, `21289`) |
| `oscillatory_6` (`6`) | `Q_50` vs `P_1` | `-0.143` | `0.787` | `-0.200` | `0.719` | Absent within oscillatory subset |
| `resolved_osc_5` (`5`) | `sigma_50` vs `T_eff` | `-0.900` | `0.0374` | `-0.800` | `0.0833` | Marginal anti-correlation (`osc_6`: $\rho=-0.771, p=0.072$) |
| `oscillatory_6` (`4`) | `Q_50` vs `L_ruwe_clean` | `-0.800` | `0.200` | `-0.667` | `0.333` | Null ($n=4$ RUWE-clean subset) |
| `resolved_osc_5` (`3`) | `Q_50` vs `L_ruwe_clean` | `-1.000` | *`0.000` (artifact)* | `-1.000` | `0.333` | **Warning:** `spearmanr` asymptotic $t$-approx yields $p=0$ at $n=3$! |
| `all_12_cool` (`11`) | `Q_50` vs `T_eff` | `-0.123` | `0.718` | `-0.130` | `0.583` | Null |
| `all_12_cool` (`7`) | `Q_50` vs `L_ruwe_clean` | `+0.036` | `0.939` | `-0.048` | `1.000` | Null |
| `all_12_cool` (`11`) | `sigma_50` vs `T_eff` | `-0.269` | `0.423` | `-0.204` | `0.389` | Null |
| `all_12_cool` (`7`) | `sigma_50` vs `L_ruwe_clean` | `-0.071` | `0.879` | `-0.048` | `1.000` | Null |
| `oscillatory_6` (`6`) | `Q_50` vs `T_eff` | `-0.029` | `0.957` | `-0.067` | `1.000` | Null |
| `oscillatory_6` (`4`) | `sigma_50` vs `L_ruwe_clean` | `+0.200` | `0.800` | `0.000` | `1.000` | Null |
| `resolved_osc_5` (`5`) | `Q_50` vs `T_eff` | `+0.100` | `0.873` | `0.000` | `1.000` | Null |
| `resolved_osc_5` (`5`) | `Q_50` vs `P_1` | `-0.200` | `0.747` | `-0.200` | `0.817` | Null |
| `resolved_osc_5` (`3`) | `sigma_50` vs `L_ruwe_clean` | `+0.500` | `0.667` | `+0.333` | `1.000` | Null |

---

## Audit Stop Condition Reached

No edits were made to `results/v37/` or `pipeline/kaggle_q1_postagb_pipeline_v37.py`. Key candidates flagged for downstream `v3.8` verification:
1. **`IRAS 04296+3429` (`±3%` window):** Decide whether to note the `71.9 d` mode sensitivity (`+8.3` nats, $Q_{95} > Q_{\rm res}$) or adjust/document window/2-mode treatment.
2. **Matérn-5/2 nuance on low-$Q$ stars:** Explicitly discuss `AFGL 2688` (`+3.65`) and `IRAS 22272+5435` (`+4.57`) sensitivity to steep $\omega^{-6}$ aperiodic red noise alongside the 4 Matérn-5/2-robust oscillators ($\ge +16.86$).
3. **`|\dot{P}|_{95}$ 121-pt grid refinement vs disclosure:** Decide whether to refine the $\dot{P}$ grid in `v3.8`/Part 2 (which moves `IRAS 23304+6147` from `0.578` to `0.660 d yr^-1`) or document grid resolution.
4. **Harmonic comparator (`M0` vs `M2`) & `maxcall_inj` budget:** Emphasize `M0` protection against nonsinusoidal shapes, report Audit 3 stress-test CIs, and document small-$n$ Kendall $p$-values for `sigma_50` vs `P_1`.

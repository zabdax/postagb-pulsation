<div align="center">

<h1>postagb-pulsation</h1>

<p><b>Short-Lived Oscillations Favored over Coherent Beating in Cool Post-AGB Stars</b></p>

<p>Code, archival photometry, frozen sampler outputs, and a one-command reproducibility check</p>

[![verify](https://img.shields.io/github/actions/workflow/status/zabdax/postagb-pulsation/verify.yml?branch=main&label=reproducibility%20check&logo=githubactions&logoColor=white&style=flat-square)](https://github.com/zabdax/postagb-pulsation/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24961192.svg)](https://doi.org/10.5281/zenodo.24961192)
[![release](https://img.shields.io/badge/release-v4.0-24292f?style=flat-square)](https://github.com/zabdax/postagb-pulsation/releases/tag/v4.0)
[![pipeline](https://img.shields.io/badge/pipeline-v3.7%20frozen-24292f?style=flat-square)](pipeline/)
[![tests](https://img.shields.io/badge/pytest-28%20passed-2ea44f?style=flat-square)](tests/)
<br>
[![python](https://img.shields.io/badge/python-3.11%2B-3776ab?style=flat-square&logo=python&logoColor=white)](requirements.txt)
[![dynesty](https://img.shields.io/badge/sampler-dynesty-57606a?style=flat-square)](https://github.com/joshspeagle/dynesty)
[![celerite2](https://img.shields.io/badge/GP-celerite2-57606a?style=flat-square)](https://github.com/exoplanet-dev/celerite2)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0002--2322--8553-a6ce39?style=flat-square&logo=orcid&logoColor=white)](https://orcid.org/0009-0002-2322-8553)
[![license](https://img.shields.io/badge/license-MIT-57606a?style=flat-square)](LICENSE)

[Current results](#current) &nbsp;·&nbsp;
[v3.9 findings](#findings) &nbsp;·&nbsp;
[Reproduce](#reproduce) &nbsp;·&nbsp;
[Models](#models) &nbsp;·&nbsp;
[Validation](#validation) &nbsp;·&nbsp;
[Repository map](#repository-map) &nbsp;·&nbsp;
[Data](#data-sources) &nbsp;·&nbsp;
[Cite](#citation)

</div>

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/lightcurve_dark.svg">
  <img src="docs/assets/lightcurve_light.svg" width="100%" alt="Differential V-band light curve of IRAS 22272+5435 as used in the v3.7 fit">
</picture>

<sub>IRAS 22272+5435: differential V-band epochs exactly as the frozen fit read them from
<a href="results/v37/prepared/cool_lcs/"><code>results/v37/prepared/</code></a>
(plot: <a href="scripts/make_readme_assets.py"><code>scripts/make_readme_assets.py</code></a>).</sub>

## About

Cool post-AGB stars and protoplanetary nebulae show close Fourier doublets and
cycle-to-cycle amplitude changes that are often read as multi-mode beating. This
repository tests that reading with calibrated Bayesian model comparison on
7.6–17.0 yr multi-band light curves of **12 cool post-AGB stars**. It compares
coherent, amplitude-modulated, harmonic, chirping, damped-stochastic and aperiodic
models, calibrates every decision threshold with injections on the stars' exact
observing cadences, sets secular period-drift limits against Eddington–Plakidis
random-walk floors, and adds an **18-star TESS census** of hot post-AGB central stars.

The current tables and figures can be rebuilt from the stored fits without refitting a model,
and the `v3.9` summary tables regenerate byte-for-byte. The accompanying manuscript is not distributed in this
repository.

> [!IMPORTANT]
> **What feeds the older v3.9 numbers.** The frozen pipeline
> [`pipeline/kaggle_q1_postagb_pipeline_v37.py`](pipeline/kaggle_q1_postagb_pipeline_v37.py) and its outputs in
> [`results/v37/`](results/v37/), plus three validation layers that reuse its likelihoods unchanged:
> [`validation_v37_stress/`](results/validation_v37_stress/),
> [`validation_v38_final/`](results/validation_v38_final/) and
> [`validation_v39_rn/`](results/validation_v39_rn/). Older pipeline versions in
> [`pipeline/history/`](pipeline/history/) and the pilot in [`pilot/`](pilot/) are kept for provenance only.
> See [`REPO_STATUS.md`](REPO_STATUS.md).

<a id="current"></a>

## Current results (v4.0)

The main analysis now leaves the periods free over 15-250 d and allows red noise in both competing models.
**This changes one headline of v3.9: coherent beating is rejected in seven of the ten well-observed shells, not in all ten.**

| Question | Result | Files |
|---|---|---|
| Do the stars beat coherently? | Rejected in **7 of 10** shells, by 13.9 to 31.4 in ln Z. In six of them the margin is at least 8.7 against every coherent model tried (varying amplitude, harmonics, one or three modes, two noise terms). In IRAS 22223+4327 it falls to 6.2 with two noise terms, which is weaker evidence. Inconclusive in IRAS 05113+1347, IRAS 05341+0852 (about 100 epochs each), and IRAS Z02229+6208. | [`main_results.csv`](results/summary_main/main_results.csv) |
| How reliable is the test? | 450 simulated light curves on the real dates. With 300 or more epochs, 3 of 240 beating stars are mistaken for damped oscillators; with about 100 epochs, 13 of 60. All 150 simulated oscillators are identified. | [`simulations.csv`](results/summary_main/simulations.csv) |
| Do the stars oscillate at all? | Six of the ten do, against six noise models. Four are undecided. | [`main_results.csv`](results/summary_main/main_results.csv) |
| How strong is the damping? | Typical Q = 2.7 (68% interval 1.8-3.9), or 3.9 (2.5-5.8) if a second noise term is allowed ([`population.json`](results/revision_r10/population.json)). | [`population_current.json`](results/revision_r2/population_current.json) |
| Does the spline create the oscillation in IRAS 19500-1709? | No. It survives by 17.2 when the slow dimming is modelled and not filtered out. | [`without_spline.csv`](results/summary_main/without_spline.csv) |
| Random driving or chaos? | Open. No significant nonlinearity in the shells; R Sct has a similarly low Q but is strongly nonlinear. | [`revision_r2/chaos/`](results/revision_r2/chaos/) |
| Period drift? | None detected; limits from a single drifting sinusoid are not valid for these stars. | [`drift.csv`](results/summary_main/drift.csv) |
| Do the numbers hold in a second program? | Yes. [`r6_independent.py`](scripts/r6_independent.py) shares no code with the rest and uses a different sampler. | [`independent_check.csv`](results/summary_main/independent_check.csv) |

> [!NOTE]
> **Corrected on 2026-12-27.** The Valparaiso photometry comes without errors for single measurements. The pipeline had assigned 0.015 mag;
> the published range is 0.005-0.010 mag, except for IRAS 04296+3429 (about 0.020 mag). The results above use 0.005 mag plus a fitted noise term (`VUO_ERR=0.005 SIM_JIT=0.006` for the scripts).
> The results with the old value are in [`results/errors_0015/`](results/errors_0015/). They give the same seven rejections of beating.

Plans written before the fits: [`five/PLAN.md`](five/PLAN.md), [`review/PLAN.md`](review/PLAN.md), [`wider_search/CUTS.md`](wider_search/CUTS.md).

Rebuild the current tables and figures from the stored fits (a few minutes, no refitting; LaTeX fragments and figures go to an ignored `paper/` folder):

```bash
mkdir -p paper
python scripts/r7_summary.py
python scripts/r9_population.py && python scripts/r10_population.py
python scripts/r2_macros.py && python scripts/r4_macros.py && python scripts/r5_macros.py && python scripts/r2_figures.py
```

The fits ran on GitHub Actions; the workflows are in [`docs/cloud_workflows/`](docs/cloud_workflows/) and the runs in [byzubooo-svg/RFG_Stars](https://github.com/byzubooo-svg/RFG_Stars/actions).
Figures 2 and 7 of the paper: `FIGS=fig2,fig3 python scripts/polish_figures_v37.py`. Figure 8: `python scripts/make_fig7_afgl.py`.

This section is new in release v4.0. The archived v3.9 record contains only the first analysis, described below.

<a id="findings"></a>

## <img src="docs/assets/icons/results.svg" width="16" height="16" alt=""> Findings of v3.9 (narrow period windows; partly superseded, see above)

| Question | Result | Source |
|---|---|---|
| Can the method tell coherent beating from a damped stochastic oscillator? | On exact cadences (`558` injections, `1,116` fits): **0 / 300** false positives and **75 / 75** true positives at `ΔlnZ = +5`; `0 / 90` false oscillations from aperiodic nulls. Separation degrades at low amplitude, for sub-Rayleigh doublets and for unmodelled harmonics. | [`injection_calibration.csv`](results/v37/results/injection_calibration.csv), [`tableA2_stress_grid.csv`](results/summary_tables/tableA2_stress_grid.csv) |
| Do the stars beat coherently? | **No.** All `12` prefer the damped oscillator `M₂` over coherent doublets with white residuals (`ΔlnZ ≤ −38.7`). Those margins overstate the case, because injected coherent doublets *with red noise* also lose to `M₂` (`20 / 20`). With red noise on both sides (`v3.9`), the oscillator still wins in **all 10 Valparaiso shells**, by `7.7–32.5` nats; **8 of the 10** fall inside the calibrated oscillator range. | [`tableA4_rn.csv`](results/summary_tables/tableA4_rn.csv), [`RN_AUDIT_REPORT.md`](results/validation_v39_rn/RN_AUDIT_REPORT.md) |
| Oscillation or aperiodic red noise? | **6** shells prefer the oscillator over Matérn-3/2 red noise: **4** stay decisive against every red-noise kernel tested; `AFGL 2688` and `IRAS 22272+5435` are kernel-sensitive (`+3.65`, `+4.57` against Matérn-5/2). **4** are damped border cases; the **2** survey-only light curves are aperiodic. | [`table2_ladder.csv`](results/summary_tables/table2_ladder.csv), [`tableA3_alt_models.csv`](results/summary_tables/tableA3_alt_models.csv) |
| How coherent are the oscillations? | Four shells have resolved `Q₅₀ = 1.81–3.58` (coherence lifetimes of `0.6–1.1` cycles); `IRAS 23304+6147` (`Q > 2.8`) and `IRAS 04296+3429` (`Q > 4.9`, at its `71.9 d` mode) are unresolved. `Q` rises when a red-noise term is added, so these are best read as lower bounds. | [`tableA1_period_window.csv`](results/summary_tables/tableA1_period_window.csv), [`tableA4_rn.csv`](results/summary_tables/tableA4_rn.csv) |
| Is any secular period drift detected? | **0 / 12** clear the drift gate. **5 / 12** have 95% upper limits below `0.6 d yr⁻¹`, down to `0.044 d yr⁻¹` (`IRAS 04296+3429`, spectroscopic `T_eff = 7000 K`). | [`table3_drift_ep.csv`](results/summary_tables/table3_drift_ep.csv) |
| Do hot central stars pulsate coherently? | **17 / 18** show no coherent `0.1–10 d` signal above `99.9%` bootstrap limits; **4** nulls are constrained below `10 mmag` (`1.19–4.00 mmag`). `BD+13 2491` (`P = 2.628 d`, `1.73 mmag`, QLP only) is an unverified candidate. | [`table4_tess.csv`](results/summary_tables/table4_tess.csv) |
| Are the fits converged and robust? | `0` call-ceiling hits in any real-star fit; minimum effective sample sizes `1,225` (ladder), `1,402` (`M₁,H`), `1,384` (`M₄,2OU`), `1,811` (unguided search), `1,423` (`M₁,RN` / `M₂,RN`). No `M₁`-vs-`M₂` verdict flips across `53` preprocessing variants. | [`validation_v38_final/`](results/validation_v38_final/), [`validation_v39_rn/`](results/validation_v39_rn/) |

> [!NOTE]
> **Valparaiso shells** are the ten carbon-rich nebulae with pointed Valparaiso University
> Observatory photometry (all of the eleven Hrivnak targets except `IRAS 20000+3239`).
> Temperatures quoted for physical comparisons are spectroscopic values compiled by
> Hrivnak et al. (2022), stored in
> [`data/literature/spec_teff_hrivnak2022.csv`](data/literature/spec_teff_hrivnak2022.csv);
> the catalog SED temperatures are kept alongside them in `table1_sample.csv`.

<details>
<summary><b>Per-star values</b></summary>
<br>

`ΔlnZ` is a log-evidence difference (positive favours the first model). `Q₅₀` carries
`[Q₀₂₅, Q₉₅]`; `Q_res` is the baseline resolution limit; *coh − osc* is
`lnZ(M₁,RN) − max(lnZ(M₂), lnZ(M₂,RN))`. Rows follow `ΔlnZ(M₂−M₄)`.

| Star | T_eff,spec (K) | ΔlnZ(M₁−M₂) | ΔlnZ(M₁,H−M₂) | coh − osc | ΔlnZ(M₂−M₄) | Q₅₀ [Q₀₂₅, Q₉₅] | Q_res | σ₅₀ (mag) | Class |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| IRAS 22223+4327 | 6500 | −895.7 | −833.4 | −12.0 | +38.9 | 3.58 [2.35, 5.25] | 6.63 | 0.048 | oscillator (robust) |
| IRAS 04296+3429 | 7000 | −133.4 | −155.1 | −25.6 | +35.3 | 6.35 [3.91, 10.31]<sup>a</sup> | 12.22 | 0.040 | oscillator (robust) |
| IRAS 23304+6147 | 6750 | −197.2 | −205.4 | −28.8 | +29.3 | 4.82 [2.82, 7.97]<sup>a</sup> | 6.13 | 0.036 | oscillator (robust) |
| IRAS 19500−1709 | 8000 | −542.8 | −570.9 | −32.5 | +20.6 | 2.12 [1.42, 2.98] | 16.52 | 0.030 | oscillator (robust) |
| IRAS 22272+5435 | 5750 | −1489.0 | −1443.7 | −17.7 | +19.5 | 1.81 [1.22, 2.57] | 4.35 | 0.100 | oscillator (kernel-sensitive) |
| AFGL 2688 | 6500 | −272.7 | −287.6 | −23.0 | +8.3 | 1.90 [1.21, 3.00] | 8.31 | 0.034 | oscillator (kernel-sensitive) |
| IRAS Z02229+6208 | 5500 | −443.1 | −450.7 | −7.7 | +2.9 | 1.36 [0.91, 2.21] | 3.01 | 0.146 | border |
| IRAS 07134+1005 | 7250 | −376.3 | −388.0 | −18.3 | +0.4<sup>b</sup> | 1.32 [0.88, 1.94] | 10.06 | 0.048 | border |
| IRAS 05113+1347 | 5250 | −87.3 | −88.5 | −8.7 | +0.4 | 1.80 [0.96, 3.72] | 4.81 | 0.178 | border |
| IRAS 05341+0852 | 6750 | −19.2 | −38.7 | −13.8 | −0.7 | 2.09 [0.93, 5.24] | 8.88 | 0.021 | border |
| IRAS 20000+3239 | 5000 | −56.4 | −45.7 | —<sup>c</sup> | −63.1 | 0.66 [0.51, 0.95] | 2.24 | 0.346 | aperiodic |
| IRAS 21289+5815 | — | −1776.5 | −1728.3 | —<sup>c</sup> | −417.4 | 0.50 [0.50, 0.51] | 2.45 | 0.993 | aperiodic |

<sup>a</sup> Upper tail of `Q` unresolved: `IRAS 23304+6147` in the primary window (`Q₉₅ = 7.97 > 6.13`); `IRAS 04296+3429` under the unguided `[15, 250]` d prior (`Q₅₀ = 9.05`, `Q₉₅ = 17.4 > Q_res = 13.5`).<br>
<sup>b</sup> Prior-dependent: `ΔlnZ(M₂−M₄) = +7.2` under the unguided `[15, 250]` d search.<br>
<sup>c</sup> Not informative: for the two survey-only light curves the SHO term of `M₂,RN` is near-critically damped or unconstrained, so it acts as a second red-noise component.

CSV sources: [`table1_sample.csv`](results/summary_tables/table1_sample.csv) · [`table2_ladder.csv`](results/summary_tables/table2_ladder.csv) · [`tableA4_rn.csv`](results/summary_tables/tableA4_rn.csv).
</details>

<a id="reproduce"></a>

## <img src="docs/assets/icons/check.svg" width="16" height="16" alt=""> Reproduce

```bash
git clone https://github.com/zabdax/postagb-pulsation
cd postagb-pulsation
python -m pip install -r requirements.txt
python scripts/check_reproducibility.py
pytest -v
```

```text
[PASS] data: 38/38 files match
[PASS] results/v37: 47/47 files match
[PASS] pipeline: 5/5 files match
[PASS] results/validation_v39_rn: 71/71 files match
... (eight more folders of the v4.0 analysis)

[PASS] checksums of frozen data, results and pipeline
[PASS] summary CSVs, classifications and verified values regenerate byte-identically
[PASS] docs/NUMBERS.md reports zero mismatches

REPRODUCIBILITY CHECK: PASS
```

The check runs offline in seconds and never refits a model: it verifies `3,780` SHA-256
checksums, regenerates every summary CSV and verified value byte-for-byte, and confirms
`docs/NUMBERS.md`. `pytest -v` (one to two minutes, `28` tests) adds dense-Cholesky likelihood
parity for every model, including the `v3.9` red-noise comparators. CI runs both on every
push ([`verify.yml`](.github/workflows/verify.yml)).

<details>
<summary><b>All verification levels</b></summary>
<br>

| Level | What it proves | Command |
|---|---|---|
| **0. Checksums** | Inputs, pipeline code, frozen `v3.7` outputs, `v3.9` audit outputs and the `v4.0` results match their SHA-256 manifests (`3,780` files). | `python scripts/checksums.py --check` |
| **1. Values & tables** | Every summary CSV, `classification_v38.csv`, `summary_values_v38.json` and `docs/NUMBERS.md` regenerate byte-identically. | `python scripts/check_reproducibility.py` |
| **2. Math & refits** | Dense-Cholesky parity of Eq. 1/2 and the `v3.8`/`v3.9` models, dense `2,001`-point drift profiles, CSV parity, GLS seed check, and a clean-room `AFGL 2688` refit. | `pytest -v` · `python scripts/verify_reproducibility.py --refit AFGL2688` |
| **3. Full rerun** | Frozen outputs follow from the raw photometry under the frozen code. | `run_pipeline_v37.yml`, `final_audit_v38.yml`, `rn_audit_v39.yml` + `python scripts/compare_rerun.py <out>` |

Step-by-step instructions and tolerances: [`docs/REPRODUCING.md`](docs/REPRODUCING.md).
`docs/NUMBERS.md` traces `87` core values to the code that computes them.

</details>

<a id="models"></a>

## <img src="docs/assets/icons/flow.svg" width="16" height="16" alt=""> Models and pipeline

All models are fit jointly across photometric bands with per-band offsets, amplitude
scales and jitters. Linear models use an analytically marginalised Woodbury likelihood;
Gaussian-process models use `celerite2` with the per-band offsets (and, for `M₁,RN`, the
sinusoid weights) marginalised analytically. Evidences come from `dynesty`
(`250` live points, up to `2.5 × 10⁶` calls per real-star fit).

| Model | Added in | Definition |
|---|---|---|
| `M₀` | `v3.7` | Single coherent sinusoid at `P₁` plus its first harmonic |
| `M₁` | `v3.7` | Stationary coherent doublet (`P₁`, `P₂`), white residuals |
| `M₁,AM` | `v3.7` | Coherent doublet with quadratic amplitude modulation on `P₁` |
| `M₁,H` | `v3.8` | Harmonic doublet (`P₁`, `2/P₁`, `P₂`, `2/P₂`) plus cubic baseline |
| `M₁,RN` | `v3.9` | Coherent doublet `M₁` with Matérn-3/2 red-noise residuals (priors of `M₄`) |
| `M₂` | `v3.7` | Stochastically driven damped oscillator (`SHOTerm`) |
| `M₂,RN` | `v3.9` | `M₂` plus the same Matérn-3/2 red-noise term |
| `M₃` | `v3.7` | Linearly chirping coherent mode (`\|Ṗ\| ∈ [10⁻⁴, 5] d yr⁻¹`) |
| `M₄` | `v3.7` | Aperiodic Matérn-3/2 red noise (`Matern32Term`) |
| `M₄,OU` · `M₄,5/2` · `M₄,2OU` | audit · `v3.8` | Ornstein–Uhlenbeck, Matérn-5/2, and ordered two-component OU red noise |

```mermaid
flowchart LR
    subgraph IN["Inputs (frozen, checksummed)"]
        A1["Valparaiso B V Rc<br/>(Hrivnak et al., VizieR)"]
        A2["ZTF DR24<br/>zg zr zi"]
        A3["ASAS-SN SP2<br/>V g"]
        A4["Gaia DR3 · Kluska 2022<br/>catalogs"]
        A5["TESS SPOC / QLP"]
    end
    A1 & A2 & A3 & A4 --> P["prepare<br/>12 cool stars"]
    A5 --> T["tess<br/>18 hot stars"]
    P --> C["model ladder<br/>dynesty + celerite2"]
    P --> K["exact-cadence<br/>injections"]
    C & K & T --> R[("results/v37/<br/>frozen outputs")]
    R --> V7[("validation_v37_stress/")]
    R --> V8[("validation_v38_final/")]
    R --> V9[("validation_v39_rn/")]
    R & V7 & V8 & V9 --> M["compute_verified_values.py"]
    L["data/literature/<br/>spectroscopic T_eff"] --> M
    M --> OUT["results/summary_tables/<br/>docs/NUMBERS.md"]
```

<a id="validation"></a>

## <img src="docs/assets/icons/audit.svg" width="16" height="16" alt=""> Validation layers

Each layer reuses the frozen `v3.7` likelihoods and priors; only the quantities named change.

| Layer | Scope | Outcome |
|---|---|---|
| **Likelihood math** | Dense-Cholesky parity for every model and kernel; Occam terms; `2,001`-point drift profiles | `≤ 10⁻¹⁰` nats for exact kernels (`2 × 10⁻⁵` for the 3-pole Matérn-5/2 expansion) |
| **Period windows** (`v3.7`, `v3.8`) | Shifted windows; unguided `[15, 250]` d search on all `12` stars | Only `IRAS 07134+1005` changes class (border → candidate oscillator); `IRAS 04296+3429` moves to its `71.9 d` mode with unresolved `Q` |
| **Stress calibration** (`v3.7`, `v3.8`) | Low amplitude, sub-Rayleigh doublets, outliers, harmonic + trend misspecification, aperiodic nulls | `0 / 120` false oscillations; `M₁,H` recovers `60 / 60` harmonic + trend doublets that defeat `M₁` |
| **Alternative comparators** | Three-mode doublet, OU, Matérn-5/2, two-component OU on the `6` oscillatory shells | `M₂` wins against all; `4 / 6` stay decisive against Matérn-5/2 |
| **Red-noise residuals** (`v3.9`) | `M₁,RN`, `M₂,RN` on all `12` stars; `80` exact-cadence injections | Coherent + red-noise truth: `14 / 20` recovered, `0 / 20` false oscillations; oscillator truth: `0 / 60` false coherent |

Summaries: [`STRESS_AUDIT_SUMMARY.md`](results/validation_v37_stress/STRESS_AUDIT_SUMMARY.md) ·
[`FINAL_STRESS_REPORT.md`](results/validation_v38_final/FINAL_STRESS_REPORT.md) ·
[`RN_AUDIT_REPORT.md`](results/validation_v39_rn/RN_AUDIT_REPORT.md).
Compute runs and checksums are recorded in [`docs/PROVENANCE.md`](docs/PROVENANCE.md).

<a id="repository-map"></a>

## <img src="docs/assets/icons/folder.svg" width="16" height="16" alt=""> Repository map

```text
postagb-pulsation/
├── pipeline/                  frozen v3.7 pipeline, history/ (v3.3–v3.6), SHA256SUMS
├── data/                      archival bundle, raw/, literature/ (spectroscopic T_eff), SHA256SUMS
├── acquisition/               scripts and raw archive fetches that built the bundle
├── config/                    frozen selection cuts and priors
├── pilot/                     early pilot scripts and logs (historical)
├── five/                      plan and light curves of the five additional ZTF stars
├── review/                    plans of the v4.0 tests, results of the second program
├── wider_search/              rules, scripts and result of the wider star search (not used in the results)
├── results/
│   ├── v37/                   frozen v3.7 outputs (47 files) + SHA256SUMS
│   ├── validation_v37_stress/ stress audits 1–5
│   ├── validation_v38_final/  M₁,H, two-component OU, unguided search, extended calibration
│   ├── validation_v39_rn/     red-noise comparators, calibration, report + SHA256SUMS
│   ├── validation_r1_*/       drift and calibration checks made between v3.9 and v4.0
│   ├── afgl2688_lobes/        test of the two lobes of AFGL 2688
│   ├── revision_r2 … r11/     current analysis (v4.0): fits, simulations, population model
│   ├── errors_0015/           the same with the old 0.015 mag error
│   ├── summary_main/          CSV summary of the current results
│   └── summary_tables/        v3.9 tables: table1–4, tableA1–A4, classification, verified values
├── scripts/                   v4.0 analysis (r2_* to r11_*), v3.8/v3.9 runners, checks
├── tests/                     likelihood-math, model and value-parity tests
├── docs/                      NUMBERS.md · PROVENANCE.md · REPRODUCING.md · releases/ · cloud_workflows/ · assets/
├── .github/workflows/         verify.yml · run_pipeline_v37.yml · final_audit_v38.yml · rn_audit_v39.yml
└── CITATION.cff · LICENSE · NOTICE · CONTRIBUTING.md · REPO_STATUS.md · requirements.txt · environment_v38_lock.txt
```

<a id="data-sources"></a>

## <img src="docs/assets/icons/data.svg" width="16" height="16" alt=""> Data sources

All inputs are public archival data: Valparaiso University Observatory photometry from
Hrivnak et al. (VizieR `J/ApJ/901/9`, `J/AJ/162/248`, `J/ApJ/939/32`, `J/AJ/167/30`,
`J/ApJ/805/78`, `J/ApJ/709/1042`); Zwicky Transient Facility DR24 (IRSA); ASAS-SN Sky Patrol v2; *Gaia* DR3;
Kluska et al. (2022, `J/A+A/658/A36`); *TESS* SPOC and QLP light curves (MAST);
AAVSO visual observations of R Sct (the control star of the nonlinearity test); and
spectroscopic temperatures compiled by Hrivnak et al. (2022, ApJ 939, 32).
Details and original references: [`data/README.md`](data/README.md). Third-party terms: [`NOTICE`](NOTICE).

<a id="citation"></a>

## <img src="docs/assets/icons/cite.svg" width="16" height="16" alt=""> Citation

If you use this code, the data bundle or the verified outputs, please cite the archived
software package, [doi:10.5281/zenodo.24961192](https://doi.org/10.5281/zenodo.24961192)
([`CITATION.cff`](CITATION.cff)):

```bibtex
@software{Shaad2026postagb,
  author  = {Shaad, Zubayer Hasan},
  title   = {postagb-pulsation: Short-Lived Oscillations Favored over Coherent Beating in Cool Post-AGB Stars (Reproducibility Package)},
  year    = {2026},
  version = {4.0.0},
  publisher = {Zenodo},
  doi     = {10.5281/zenodo.24961192},
  url     = {https://doi.org/10.5281/zenodo.24961192}
}
```

The DOI above covers all versions and resolves to the latest one. To cite a fixed version, use the DOI shown on its Zenodo page;
release `v3.9` (first analysis only) is [10.5281/zenodo.24961193](https://doi.org/10.5281/zenodo.24961193).

Questions and reports are welcome through GitHub [issues](https://github.com/zabdax/postagb-pulsation/issues/new/choose); see [`CONTRIBUTING.md`](CONTRIBUTING.md).

<a id="license"></a>

## <img src="docs/assets/icons/law.svg" width="16" height="16" alt=""> License

Code, documentation and derived tables: [MIT](LICENSE). Archival data keep the terms of
their original archives; see [`NOTICE`](NOTICE).

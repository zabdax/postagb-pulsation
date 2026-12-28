# Provenance of frozen inputs, code versions, and outputs

This document records how the archival data bundle, pipeline versions, and
frozen result archives were assembled and checksum-verified.

## Verification chain

```text
data/bundle/kaggle_bundle/ (24 archival files)
  + pipeline/kaggle_q1_postagb_pipeline_v37.py (sha256 in pipeline/SHA256SUMS)
  --> Actions compute run 47267449760 (15-job matrix)
  --> results/v37/ (47 files, sha256 in results/v37/SHA256SUMS)
        + results/validation_v37_stress/ (Audits 1-5, Actions run 47367107582 + local pytest)
        + results/validation_v38_final/ (v3.8 extensions, Actions run 47412202172 + E1 seed audit)
        + results/validation_v39_rn/ (v3.9 red-noise comparators, Actions run 47671752188, sha256 in SHA256SUMS)
        + data/literature/spec_teff_hrivnak2022.csv (spectroscopic T_eff, Hrivnak et al. 2022)
  --> scripts/compute_verified_values.py
  --> results/summary_tables/ (*.csv tables incl. tableA4_rn.csv, classification_v38.csv, summary_values_v38.json)
  --> docs/NUMBERS.md (87 core values AST-traced to compute_core_values())
```

| Link | Identifier | Verification |
|---|---|---|
| Input data bundle | `data/bundle/kaggle_bundle/` (`postagb-q1-data.zip` SHA-256 `9dbe759f7ef331b1d6ba2ae1a6c72780adb809dba8c61847fd491ca4feb71cac`) | `python scripts/checksums.py --check` (`38/38` files in `data/SHA256SUMS`). |
| Pipeline code | `pipeline/kaggle_q1_postagb_pipeline_v37.py` | `pipeline/SHA256SUMS` (`5/5` files across `v3.3`, `v3.4`, `v3.6`, `v3.7`, `CHANGELOG.md`). |
| Frozen `v3.7` compute deliverables | Actions run `47267449760` (`ubuntu-latest`, Python 3.11); artifact digest `sha256:a0afe6485d5d37cf5769068950023275b13b9af44917dab5e219599ab7293fa8` (`706,952` bytes) | `results/v37/SHA256SUMS` (`47/47` files). |
| Stress audit (`v3.7`) | Actions run `47367107582` (`scripts/audit_*.py`) + dense-Cholesky `pytest` (`tests/test_likelihood_math_v37.py`) | Stored in `results/validation_v37_stress/`. |
| Final validation (`v3.8`) | Actions run `47412202172` (`scripts/run_v38_final.py`, `scripts/v38_models.py`) + `scripts/audit_gls_seed_accuracy_e1.py` | Stored in `results/validation_v38_final/`. |
| Red-noise audit (`v3.9`) | Actions run `47671752188` (`scripts/run_v39_rn.py`, `scripts/v39_rn_models.py`; dense-Cholesky gate `tests/test_v39_rn.py`) | Stored in `results/validation_v39_rn/`; checksummed by `results/validation_v39_rn/SHA256SUMS`; summarized in `RN_AUDIT_REPORT.md`. |
| Current analysis (`v4.0`) | Actions runs in [`zabdax/RFG_Stars`](https://github.com/zabdax/RFG_Stars/actions) between 2026-12-24 and 2026-12-27 (workflows and list of runs in `docs/cloud_workflows/`); main runs `51507818974` (models and simulations), `51575573848` and `51577792844` (five additional stars), `51606974083` and `51614770814` (external-review tests), `51620198010` (independent program), and the successful `Corrected errors` runs of 2026-12-27 | Stored in `results/revision_r*/`, `results/errors_0015/`, `results/summary_main/`, each with `SHA256SUMS`; headline numbers recomputed by `tests/test_main_results.py`. |
| Summary tables & value ledger | `results/summary_tables/` + `docs/NUMBERS.md` | `python scripts/check_reproducibility.py` regenerates byte-identically from frozen CSVs/JSONs. |

## Pipeline version evolution

See [`pipeline/history/CHANGELOG.md`](../pipeline/history/CHANGELOG.md) and [`pilot/README.md`](../pilot/README.md):
- `pilot/`: initial Gate 1 local window/injection tests (`00_*.py`), stopped before production.
- `v3.3` (`pipeline/history/kaggle_q1_postagb_pipeline_v33.py`): initial cloud runner.
- `v3.4`: fixed `gp.sample`, parallel calibration, and ASAS-SN SP2 masking.
- `v3.6`: deployed 15-job parallel matrix workflow.
- `v3.7` (`pipeline/kaggle_q1_postagb_pipeline_v37.py`): authoritative pipeline (`6` cool shards, `maxcall = 2.5e6` with zero call truncations, corrected TESS timestamp/sector deduplication).
- `v3.8` (`scripts/v38_models.py`, `scripts/run_v38_final.py`): added `M1,H` (harmonic doublet + cubic baseline), `M4,2OU` (ordered two-component OU kernel), all-12 unguided `[15, 250]` d search, uncapped (`maxcall_inj = 1e6`) 4-cadence calibration grid, clean-room `AFGL2688` refit, and `E1` GLS seed check.
- `v3.9` (`scripts/v39_rn_models.py`, `scripts/run_v39_rn.py`): added `M1,RN` (coherent doublet with Matérn-3/2 red-noise residuals) and `M2,RN` (SHO plus the same red-noise term) on all 12 cool stars, an 80-curve exact-cadence calibration (coherent + red noise, SHO `Q = 2, 5`, SHO + red noise), spectroscopic `T_eff` from Hrivnak et al. (2022) in `table1_sample.csv`, `tableA4_rn.csv`, and the corrected designation `BPS CS 22946-0005` (frozen `v3.7` files keep `IRAS 2946-0005`).
- `v4.0` (`scripts/r2_*.py` to `scripts/r11_rich_noise.py`): free periods, red noise in both models, 450 new simulations, one-mode and two-noise models, a population model, a nonlinearity test, five additional stars, an independent second program, and the corrected photometric error (`0.005` mag instead of `0.015` mag).

The Actions runs of `v3.3` to `v3.9` took place in a private compute repository (`zabdax/postagb-pulsation-audit-compute`), so links to them do not open for others. Their code, inputs and outputs are all included here.

## Live-archive caveats (`TESS` & `prepare`)

* **Cached vs live TESS targets:** `data/bundle/kaggle_bundle/lightcurves_tess/` caches 7 targets locally. The `tess` pipeline stage queries MAST via `lightkurve` for remaining `Tier_C` targets (`18` total), so live reruns depend on current MAST FFI/SPOC/QLP holdings. Frozen outputs are in `results/v37/results/tess_hot_census.csv`.
* **Frozen prepared inputs:** `results/v37/prepared/` stores the exact 12 cool-star light curves (`cool_lcs/*.parquet`) and enriched catalog read by downstream sampler stages.
* **Package versions:** `requirements.txt` states minimum versions; `environment_v38_lock.txt` records the exact local Python environment used for `v3.8` verification; the `v3.9` Actions jobs installed current releases of the same packages on Python 3.11, so their exact versions are not pinned.

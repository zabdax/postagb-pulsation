# Reproducing and verifying all numbers

Four verification levels are supported, from seconds-long checksum verification to a full multi-hour pipeline rerun.

| Level | What it verifies | Typical time | Command |
|---|---|---|---|
| **0. Checksums** | Frozen inputs, pipeline code, and the frozen `v3.7`, `v3.9` and `v4.0` results match SHA-256 manifests. | seconds | `python scripts/checksums.py --check` |
| **1. Values & CSVs** | Every derived table (`results/summary_tables/*.csv`) and value ledger (`docs/NUMBERS.md`, `summary_values_v38.json`) regenerates byte-identically from frozen results. | ~10 s | `python scripts/check_reproducibility.py` |
| **2. Math & refit tests** | Independent dense-Cholesky re-derivation of `M0/M1/M1,AM/M1,H/M2/M3/M4/M4,OU/M4,Mat52/M4,2OU` likelihoods, Occam volume, dense 2001-pt drift profiles, CSV parity, and clean-room `dynesty` refit of `AFGL 2688`. | ~2-5 min | `pytest -v` / `python scripts/verify_reproducibility.py --values --refit AFGL2688` |
| **3. Full rerun** | Frozen `v3.7` results follow from raw inputs and `v3.8` scripts reproduce from `results/v37/`. | ~1.2 h on 15 runners | `python pipeline/kaggle_q1_postagb_pipeline_v37.py --stage ...` + `python scripts/compare_rerun.py <out>` |

```bash
python -m pip install -r requirements.txt
```

## Level 0: checksums

```bash
python scripts/checksums.py --check
```

Verifies `3,780` files in 12 manifests: `data/` (`38`), `results/v37/` (`47`), `pipeline/` (`5`), `results/validation_v39_rn/` (`71`), and the eight folders of the `v4.0` analysis (`results/revision_r*/`, `results/errors_0015/`, `results/summary_main/`).

## Level 1: deterministic values & summary CSVs

```bash
python scripts/check_reproducibility.py
python scripts/compute_verified_values.py
python scripts/make_numbers_ledger.py
python scripts/verify_reproducibility.py --values
```

- `check_reproducibility.py` runs `checksums.py --check`, regenerates `results/summary_tables/*` in place, verifies zero byte differences (restoring any changes), and checks `docs/NUMBERS.md`.
- `verify_reproducibility.py --values` copies `scripts/`, `results/`, and `pipeline/` into an isolated temporary directory, deletes `results/summary_tables/`, runs `compute_verified_values.py`, and verifies byte-for-byte parity.

## Level 2: mathematical verification, table parity & clean-room `dynesty` refit

```bash
pytest -v
python scripts/audit_gls_seed_accuracy_e1.py
python scripts/verify_reproducibility.py --refit AFGL2688
```

- `tests/test_likelihood_math_v37.py`: independent dense-Cholesky verification of Woodbury Eq. (1) and GP Eq. (2) likelihoods, 2D numerical quadrature offset-prior checks, analytical Occam factors, dense 2,001-pt profile `|Pdot|_95` reproduction, and exact CSV/value parity.
- `tests/test_v38_models.py`: dense-Cholesky verification of `M1,H`, `M4,2OU`, `M4,OU`, `M4,Mat52`, and ordered-prior simplex transforms.
- `tests/test_v39_rn.py`: dense-Cholesky verification of `M1,RN` and `M2,RN`.
- `tests/test_main_results.py`: recomputes the headline numbers of the `v4.0` analysis from the stored fits.
- `tests/test_v38_values.py`: end-to-end verification of `table2_ladder.csv`, `tableA1_period_window.csv`, `tableA2_stress_grid.csv`, `tableA3_alt_models.csv`, `classification_v38.csv`, Clopper-Pearson intervals, and `summary_values_v38.json`.
- `verify_reproducibility.py --refit AFGL2688`: copies only `pipeline/kaggle_q1_postagb_pipeline_v37.py` and `results/v37/prepared/` into a temporary directory, runs `--stage cool`, and checks evidences/posteriors within expected nested-sampling tolerances.

## Level 3: full pipeline rerun

### Via GitHub Actions

Use `.github/workflows/run_pipeline_v37.yml` (set `use_frozen_prepared=true` to use the exact frozen cool-star light curves in `results/v37/prepared/`), then check tolerances:

```bash
python scripts/compare_rerun.py path/to/extracted/q1_postagb_deliverables
```

### Locally

```bash
python pipeline/kaggle_q1_postagb_pipeline_v37.py --stage prepare
python pipeline/kaggle_q1_postagb_pipeline_v37.py --stage cool --shard-idx 0 --num-shards 1
python pipeline/kaggle_q1_postagb_pipeline_v37.py --stage calib --window-idx 0 --part-idx 0
python pipeline/kaggle_q1_postagb_pipeline_v37.py --stage tess
python pipeline/kaggle_q1_postagb_pipeline_v37.py --stage assemble
```

Outputs write to `q1_postagb_output/` (git-ignored). For `v3.8` extensions, see `.github/workflows/final_audit_v38.yml` and `scripts/run_v38_final.py`. For the `v3.9` red-noise comparators, run `pytest -v tests/test_v39_rn.py`, then `python scripts/run_v39_rn.py --part real` and `--part calib` (with `--shard-idx`/`--num-shards` to split work) and `python scripts/run_v39_rn.py --assemble`; `.github/workflows/rn_audit_v39.yml` runs the same steps on Actions. Nested-sampling runs across different library versions can vary by a few tenths of a nat in `ln Z`; `compare_rerun.py` checks that all decisive verdicts (`|Delta ln Z| >= 5`) and resolved-`Q`/drift flags agree.

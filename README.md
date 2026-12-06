# Post-AGB Pulsation Audit — Code, Data & Reproducibility Package

Public verification and reproducibility repository containing the analysis pipeline (`v3.7`), historical pipeline versions (`pilot/`, `v3.3`–`v3.6`), archival input datasets (`data/`), frozen sampler outputs (`results/`), audit/model extensions (`v3.7` stress audits and `v3.8` validations), and independent unit tests (`tests/`).

> **Scope note:** No manuscript `.pdf`, `.tex`, draft text, figure previews, or pre-publication narrative files are included in this repository. Only source code, frozen inputs, frozen outputs, machine-readable numerical tables, and verification scripts/tests are provided.

---

## Verify everything in one command

```bash
python -m pip install -r requirements.txt
python scripts/check_reproducibility.py
pytest -v
```

Expected output of `python scripts/check_reproducibility.py`:

```text
[PASS] data: 35/35 files match
[PASS] results/v37: 47/47 files match
[PASS] pipeline: 5/5 files match

[PASS] checksums of frozen data, results and pipeline
[PASS] summary CSVs, classifications and verified values regenerate byte-identically
[PASS] docs/NUMBERS.md reports zero mismatches

REPRODUCIBILITY CHECK: PASS
```

All verification levels (Level 0 checksums, Level 1 deterministic values, Level 2 dense-Cholesky math & clean-room `dynesty` refit, Level 3 full pipeline rerun) are documented in [`docs/REPRODUCING.md`](docs/REPRODUCING.md).

---

## How the computations work (methodology & versions)

1. **Frozen archival data (`acquisition/`, `data/`, `config/`):**
   - Archival catalog (`422` targets) and photometric light curves from Hrivnak et al. (VizieR `J/ApJ/901/9`, `J/AJ/162/248`, `J/ApJ/939/32`, `J/AJ/167/30`, `J/ApJ/805/78`), ZTF DR24, ASAS-SN SP2, *Gaia* DR3, Kluska et al. (`J/A+A/658/A36`), and *TESS* (MAST SPOC/QLP).
   - Frozen cuts and priors in [`config/cuts_v3.yaml`](config/cuts_v3.yaml) and [`config/priors_v3.yaml`](config/priors_v3.yaml).
   - Integrity manifest in [`data/SHA256SUMS`](data/SHA256SUMS) (`35` files); bundle packager in [`scripts/make_data_bundle.py`](scripts/make_data_bundle.py).

2. **Pipeline versions (`pilot/`, `pipeline/`):**
   - [`pilot/`](pilot/): Gate 1 pre-production benchmark and injection pilot (retained for provenance; excluded from production results).
   - [`pipeline/history/`](pipeline/history/): archived `v3.3`, `v3.4`, `v3.6` compute scripts and [`pipeline/history/CHANGELOG.md`](pipeline/history/CHANGELOG.md).
   - [`pipeline/kaggle_q1_postagb_pipeline_v37.py`](pipeline/kaggle_q1_postagb_pipeline_v37.py) (`v3.7`, authoritative run `47267449760`): joint multi-band likelihoods with analytic per-band offset marginalization and scale Jacobians, `celerite2` GPs (`M2` SHOTerm, `M4` Matérn-3/2), linear/chirp Woodbury marginal likelihoods (`M0`, `M1`, `M1,AM`, `M3`), `dynesty` nested sampling (`maxcall = 2.5e6`, `nlive = 250`, seed `20261202`), `558` exact-window calibration realizations, Eddington-Plakidis period-drift floors, and `18`-target TESS hot-star census.

3. **Independent stress audits & `v3.8` extensions (`scripts/`, `results/`):**
   - **v3.7 Stress Audits (`results/validation_v37_stress/`):** dense-Cholesky math parity (`< 3.1e-11` nats for Eq. 1/2), dense 2,001-pt profile `|Pdot|_95` bounds, period-window priors (`audit_period_windows_v37.py`), expanded injection grid (`audit_expanded_calib_v37.py`), alternative comparators (`M1_3mode`, `M4_OU`, `M4_Mat52` via `audit_alt_models_v37.py`), and exact Kendall rank tests (`audit_correlations_v37.py`).
   - **v3.8 Validation (`results/validation_v38_final/`, [`scripts/v38_models.py`](scripts/v38_models.py), [`scripts/run_v38_final.py`](scripts/run_v38_final.py)):** adds harmonic doublet + cubic baseline (`M1,H`), ordered two-component OU kernel (`M4,2OU`), unguided `[15, 250]` d search across all 12 stars, uncapped (`maxcall_inj = 1e6`) 4-cadence calibration grid (`360` records from `300` synthetic light curves), `E1` GLS seed-accuracy audit (`audit_gls_seed_accuracy_e1.py`), and clean-room `AFGL 2688` refit (`verify_reproducibility.py --refit AFGL2688`).

---

## Verified numerical outputs & directory map

```text
├── acquisition/                 archival fetch/build scripts and raw query files
├── config/                      frozen selection cuts (cuts_v3.yaml) and priors (priors_v3.yaml)
├── data/                        checksummed archival bundle (bundle/kaggle_bundle/, raw/, SHA256SUMS)
├── pilot/                       Gate 1 pilot scripts, logs, and checkpoints (historical)
├── pipeline/                    authoritative v3.7 pipeline + history/ (v3.3, v3.4, v3.6) + SHA256SUMS
├── results/
│   ├── v37/                     47 frozen v3.7 deliverable files + SHA256SUMS
│   ├── validation_v37_stress/   Audits 1-5 CSVs, JSON error ledgers, checkpoints, summary
│   ├── validation_v38_final/    v3.8 CSVs, JSON error ledgers, checkpoints, stress report, E1 seed check
│   └── summary_tables/          verified CSV tables (table1..4, tableA1..A3, classification_v38.csv, summary_values_v38.json)
├── scripts/                     value verification, checksums, v3.8 models/runners, audits, rerun comparison
├── tests/                       dense-Cholesky math, v3.8 models, and CSV/value parity pytest suite
├── docs/
│   ├── NUMBERS.md               87 core values AST-traced directly to frozen results
│   ├── PROVENANCE.md            SHA-256 chain from raw inputs to verified outputs
│   └── REPRODUCING.md           Level 0-3 reproduction commands
├── .github/workflows/           verify.yml (CI), run_pipeline_v37.yml, final_audit_v38.yml
├── CITATION.cff · CONTRIBUTING.md · LICENSE · REPO_STATUS.md
└── requirements.txt · environment_v38_lock.txt
```

Every core computed number is indexed with its exact Pandas/SciPy expression in [`docs/NUMBERS.md`](docs/NUMBERS.md), and all verified tabular outputs are exported as plain CSVs under [`results/summary_tables/`](results/summary_tables/).

---

## License

Code and documentation: [MIT](LICENSE). Archival photometric and catalog datasets retain the terms of their original archives.

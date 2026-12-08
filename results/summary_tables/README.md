# Verified Summary Tables (v3.9)

Regenerate with `python scripts/compute_verified_values.py` (no model refits).

| File | Generating script | Source data |
|---|---|---|
| `table1_sample.csv` | `scripts/compute_verified_values.py` | `results/v37/results/cool_sample_results.csv`, `data/literature/spec_teff_hrivnak2022.csv` |
| `table2_ladder.csv` | same | `results/v37/results/cool_sample_results.csv`, `results/validation_v38_final/m1h_all12.csv`, `m4_2ou_osc6.csv` |
| `table3_drift_ep.csv` | same | `results/v37/results/cool_sample_results.csv`, `ep_floors_summary.csv`, `results/validation_v37_stress/profile_pdot_constant_check.csv` |
| `table4_tess.csv` | same | `results/v37/results/tess_hot_census.csv` (designation `IRAS 2946-0005` corrected to `BPS CS 22946-0005`) |
| `tableA1_period_window.csv` | same | `results/validation_v38_final/unguided_all12.csv` |
| `tableA2_stress_grid.csv` | same | `results/validation_v37_stress/expanded_calibration*.csv`, `results/validation_v38_final/expanded_calib_v38.csv` |
| `tableA3_alt_models.csv` | same | `results/validation_v37_stress/alt_models_osc6.csv`, `results/validation_v38_final/m4_2ou_osc6.csv` |
| `tableA4_rn.csv` | same | `results/validation_v39_rn/rn_real12.csv` (v3.9 red-noise comparators) |
| `classification_v38.csv` | same | Derived data-driven tiers across all 12 cool stars |
| `summary_values_v38.json` | same | Core v3.7, v3.7 stress, and v3.8 verification summary values |

Provenance:
- Locked v3.7 pipeline outputs: Actions run `47267449760` (`pipeline/kaggle_q1_postagb_pipeline_v37.py`).
- Stress audit (Audits 2-4): Actions run `47367107582` (`scripts/audit_*.py`).
- Audit 1 dense profile grid: `tests/test_likelihood_math_v37.py::test_profile_pdot_ul95_constant_and_table3_impact`.
- v3.8 extensions: Actions run `47412202172` (`scripts/run_v38_final.py`, `scripts/v38_models.py`).
- v3.9 red-noise comparators: Actions run `47671752188` (`scripts/run_v39_rn.py`, `scripts/v39_rn_models.py`).

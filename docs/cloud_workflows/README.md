# Workflows of the v4.0 analysis

Copies of the GitHub Actions workflows that ran the fits in [byzubooo-svg/RFG_Stars](https://github.com/byzubooo-svg/RFG_Stars/actions). They are kept as a record and do not run from this folder. Some paths follow the layout of that repository.

| File | Purpose |
|---|---|
| `run_r2.yml` | First red-noise fits, simulated populations, nonlinearity test |
| `five.yml`, `five_nulls.yml` | Five additional ZTF stars (`five/results/` there is `results/revision_r4/` here) |
| `review.yml` | Free-period fits and simulations, with the old photometric errors |
| `errors.yml` | The complete analysis with the corrected errors, and the later models: **the current results** |
| `independent.yml` | Second program |
| `pilot.yml`, `pilot_gaia2.yml`, `pilot_finish.yml` | Wider star search (`pilot/` there is `wider_search/` here) |

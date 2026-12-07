# v3.9 red-noise-residual audit

GitHub Actions run `47671752188` (compute repo, branch `rn-audit-v39`); all jobs succeeded, no fit reached its call ceiling.

## Question

In the main ladder the coherent models (`M0`, `M1`, `M1,AM`, `M1,H`, `M3`) have white residuals while `M2` and `M4`
are Gaussian processes. Does that asymmetry alone produce the coherent-versus-oscillatory verdict?

## Models (`scripts/v39_rn_models.py`)

| Model | Definition |
|---|---|
| `M1,RN` | `M1` doublet (same ±3 % seed windows, Occam correction, weight priors) + Matérn-3/2 red noise (priors of `M4`) |
| `M2,RN` | `M2` SHO oscillator + the same Matérn-3/2 red-noise term |

All linear weights (per-band offsets, sinusoid weights) are marginalized analytically in the rescaled-GP likelihood.
Dense-Cholesky gate (`tests/test_v39_rn.py`, cloud log `pytest_v39_cloud.log`): `M1,RN` 1.1e-10 nats, `M2,RN` 3.4e-11 nats;
`M1,RN` reduces to the Eq. 1 Woodbury likelihood of `M1` as the red-noise amplitude vanishes (5.8e-9 nats).

## Calibration (`rn_calib.csv`, `rn_calib_summary.csv`)

80 light curves on the IRAS 07134+1005 and IRAS 22223+4327 cadences (top two bands, 10 per cadence and regime), each fit
with `M1`, `M1,RN`, `M2`, `M2,RN`. Statistic: `coh_vs_osc = lnZ(M1,RN) − max(lnZ(M2), lnZ(M2,RN))`.

| Truth (n = 20 each) | `M1` falsely loses to `M2` (ΔlnZ ≤ −5) | `coh_vs_osc ≥ +5` | `coh_vs_osc ≤ −5` | range of `coh_vs_osc` |
|---|---|---|---|---|
| doublet (0.08 + 0.04 mag) + Matérn-3/2 (0.04 mag, ρ 30–300 d) | **20/20** (median −188) | 14/20 (10/10 on 22223, 4/10 on 07134) | **0/20** | −1.6 to +25.9 |
| SHO Q = 2 | 20/20 | 0/20 | 20/20 | −40.8 to −12.2 |
| SHO Q = 5 | 20/20 | 0/20 | 20/20 | −71.1 to −18.6 |
| SHO Q = 2 + Matérn-3/2 | 20/20 | 0/20 | 20/20 | −29.8 to −10.1 |

A decisive white-residual `M1` rejection is therefore not, by itself, evidence for stochastic oscillation.

## Real stars (`rn_real12.csv`)

`coh_vs_osc` for the ten Hrivnak shells: −32.5 (IRAS 19500−1709), −28.8 (IRAS 23304+6147), −25.6 (IRAS 04296+3429),
−23.0 (AFGL 2688), −18.3 (IRAS 07134+1005), −17.7 (IRAS 22272+5435), −13.8 (IRAS 05341+0852), −12.0 (IRAS 22223+4327),
−8.7 (IRAS 05113+1347), −7.7 (IRAS Z02229+6208). All pass the −5 threshold; the first six lie inside the calibrated
oscillator range. `M2,RN` changes the shells' evidence by at most 4.0 nats relative to `M2`, but `Q` rises when red noise is
included (e.g. AFGL 2688 1.90 → 3.32; IRAS 22223+4327 3.58 → 5.79 with `Q95` 16.3 > `Q_res`).

For the two aperiodic survey light curves the `M2,RN` SHO term is near-critically damped or unconstrained
(IRAS 21289+5815 `Q50` = 0.61; IRAS 20000+3239 `Q95` = 72), so `M2,RN` acts as two-component red noise there.

## Reproduce

```bash
pytest -v tests/test_v39_rn.py
python scripts/run_v39_rn.py --part real  --shard-idx 0 --num-shards 1 --workers 4
python scripts/run_v39_rn.py --part calib --shard-idx 0 --num-shards 1 --workers 4
python scripts/run_v39_rn.py --assemble
```

## Note on a target designation

The hot-star TESS target listed as `IRAS 2946-0005` in the frozen `v3.7` catalog and summary tables is
**BPS CS 22946−0005** (RA 01:16:52.9, Dec −22:12:09). The frozen, checksummed files are left unchanged; use the
corrected designation when citing this target.

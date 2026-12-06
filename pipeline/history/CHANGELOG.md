# Pipeline version history

Only [`../kaggle_q1_postagb_pipeline_v37.py`](../kaggle_q1_postagb_pipeline_v37.py) (`v3.7`) feeds the manuscript and [`../../results/v37/`](../../results/v37/). Earlier versions below are archived from [`zabdax/postagb-pulsation-audit-compute`](https://github.com/zabdax/postagb-pulsation-audit-compute) for transparency only.

| Version | Compute commit | Date (UTC) | Actions run | Outcome | Notes |
|---|---|---|---|---|---|
| `v3.3` | `d99d38a` | 2026-12-03 04:50:18 | `47038219178` | failure | Initial cloud compute runner ("Add Q1 Post-AGB cloud compute runner"). |
| `v3.4` | `60db1ae` | 2026-12-03 17:43:26 | `47165706427` | cancelled | Fixed `gp.sample`, parallel calibration, and ASAS-SN SP2 masking; replaced by matrix workflow. |
| `v3.6` | `4a49085` | 2026-12-04 03:27:13 | `47259344580` | superseded | Deployed 15-job parallel matrix workflow; superseded by `v3.7`. |
| `v3.7` | `e2feee0` | 2026-12-04 04:33:12 | [`47267449760`](https://github.com/zabdax/postagb-pulsation-audit-compute/actions/runs/47267449760) | **authoritative** | 6 cool shards, `maxcall` raised to 2.5 M (zero truncations), fixed TESS timestamp/sector deduplication. |

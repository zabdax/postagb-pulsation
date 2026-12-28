# Contributing

This repository packages the frozen archival inputs, pipeline versions,
validation extensions, and independent numerical verification tests.

## Reporting a verification issue

* **A check or rerun does not reproduce:** include the exact command, complete
  output, and Python/package environment (`environment_v38_lock.txt`).
  Please run `python scripts/check_reproducibility.py` and `pytest -v` first.
* **A computed value looks inconsistent:** check [`docs/NUMBERS.md`](docs/NUMBERS.md)
  for the exact expression and source CSV under `results/`.

## Freeze policy

| Path | Policy |
|---|---|
| `data/`, `results/v37/`, `pipeline/kaggle_q1_postagb_pipeline_v37.py` | Frozen and SHA-256 checksummed (`SHA256SUMS`). Changed only to correct a documented defect. |
| `results/revision_r*/`, `results/errors_0015/`, `results/summary_main/` | Results of the `v4.0` analysis, SHA-256 checksummed. Changed only to correct a documented defect. |
| `results/validation_*/` | Frozen audit and validation outputs. |
| `scripts/`, `tests/`, `docs/` | Open to fixes; `python scripts/check_reproducibility.py` and `pytest -v` must pass. |
| `pipeline/history/`, `pilot/` | Archival version record (`v3.3`, `v3.4`, `v3.6`, Gate 1 pilot); read-only. |

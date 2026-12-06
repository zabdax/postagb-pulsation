# Gate 1 pre-registration pilot (`pilot/`)

This folder preserves the local Gate 1 window-function and injection-recovery pilot executed prior to Stage 1 production. **It was stopped by design and is not used for any production number.**

## Structure

- `src/`: early pilot scripts (`00_run0_injection_pilot.py`, `00b_gate1b_smoke.py` through `00g_gate1_optimized.py`, `bench_dynesty.py`, and TAP/ZTF helpers).
- `run0_pilot/`: execution logs, JSON summaries, and diagnostic memos:
  - [`run0_pilot/GATE1_DIAGNOSTICS.md`](run0_pilot/GATE1_DIAGNOSTICS.md): Run 0 BIC-proxy diagnostic (stopped before Stage 1).
  - [`run0_pilot/GATE1B_DIAGNOSTICS.md`](run0_pilot/GATE1B_DIAGNOSTICS.md): Gate 1b `dynesty` smoke test and likelihood-conditioning fixes.
  - [`run0_pilot/GATE1C_DIAGNOSTICS.md`](run0_pilot/GATE1C_DIAGNOSTICS.md): Gate 1c high-SNR M1/M2 parity test and IRSA TAP ZTF retrieval validation.
  - [`run0_pilot/GLS_DISCREPANCY_NOTE.md`](run0_pilot/GLS_DISCREPANCY_NOTE.md): notes on legacy GLS period-matching discrepancies.

The lessons from Gate 1 (global timestamp sorting, free per-band jitter, analytic linear marginalization, GLS-seeded frequency priors, and parallel sharding) were incorporated into the production pipeline in [`../pipeline/`](../pipeline/).

#!/usr/bin/env python3
"""Compare a fresh pipeline rerun with the frozen v3.7 results.

Usage:
    python scripts/compare_rerun.py path/to/rerun_deliverables [--frozen results/v37]

The rerun folder is the extracted `q1_postagb_deliverables.zip` from the
"Run pipeline v3.7" workflow, or a local `q1_postagb_output/` folder. Files
are found by name anywhere below it.

What counts as a reproduction:
  * every cool star keeps its classification (oscillatory vs. M4, resolved Q,
    drift pass) and the sign of every ladder log-evidence difference whose
    frozen magnitude is >= 5 (the decision threshold used in the paper);
  * the injection-calibration M2 recovery rate agrees to within 5 points;
  * the TESS census detects the same targets (reported, not enforced, because
    the TESS stage downloads live MAST products; see docs/PROVENANCE.md).

Log-evidence values themselves are reported as differences: a few tenths is
ordinary nested-sampling noise across library versions.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DLNZ = ["dlnz_M1_M2", "dlnz_M1AM_M2", "dlnz_M0_M2", "dlnz_M2_M4", "dlnz_M3_M2"]
VERDICTS = ["oscillatory_vs_M4", "resolved_Q", "h3_drift_pass"]
THRESH = 5.0


def find(base: Path, name: str) -> Path:
    hits = sorted(base.rglob(name))
    if not hits:
        sys.exit(f"[ERROR] {name} not found below {base}")
    return hits[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rerun", type=Path)
    ap.add_argument("--frozen", type=Path, default=ROOT / "results" / "v37")
    a = ap.parse_args()
    failures = []

    # --- cool-star model ladder -------------------------------------------------
    f = pd.read_csv(find(a.frozen, "cool_sample_results.csv")).set_index("canon")
    r = pd.read_csv(find(a.rerun, "cool_sample_results.csv")).set_index("canon")
    missing = sorted(set(f.index) - set(r.index))
    if missing:
        failures.append(f"cool stars missing from rerun: {missing}")
    common = [c for c in f.index if c in r.index]
    print(f"Cool sample: {len(common)}/{len(f)} stars present in rerun\n")
    print(f"{'star':<17}" + "".join(f"{c.replace('dlnz_', 'dlnZ '):>16}" for c in DLNZ))
    for star in common:
        cells = []
        for col in DLNZ:
            fv, rv = f.at[star, col], r.at[star, col]
            cells.append(f"{rv - fv:+16.2f}")
            if abs(fv) >= THRESH and np.sign(fv) != np.sign(rv):
                failures.append(f"{star}: sign of {col} flipped ({fv:.1f} -> {rv:.1f})")
        for col in VERDICTS:
            if str(f.at[star, col]) != str(r.at[star, col]):
                failures.append(f"{star}: {col} changed ({f.at[star, col]} -> {r.at[star, col]})")
        print(f"{star:<17}" + "".join(cells))
    diffs = np.abs(r.loc[common, DLNZ].to_numpy() - f.loc[common, DLNZ].to_numpy())
    print(f"\n(rerun minus frozen) max |difference| = {np.nanmax(diffs):.2f}, median = {np.nanmedian(diffs):.2f}")

    # --- injection calibration --------------------------------------------------
    fi = pd.read_csv(find(a.frozen, "injection_calibration.csv"))
    ri = pd.read_csv(find(a.rerun, "injection_calibration.csv"))

    def m2_rate(df):
        m2 = df[df["truth"] == "M2"]
        return 100.0 * (m2["dlnz"] <= -THRESH).mean(), len(m2)

    (fr, fn), (rr, rn) = m2_rate(fi), m2_rate(ri)
    print(f"\nInjection calibration: M2 recovered at dlnZ <= -{THRESH:g}: frozen {fr:.1f}% (n={fn}), rerun {rr:.1f}% (n={rn})")
    if abs(fr - rr) > 5.0:
        failures.append(f"M2 recovery rate moved by {rr - fr:+.1f} points")

    # --- TESS census (informational) ----------------------------------------------
    ft = pd.read_csv(find(a.frozen, "tess_hot_census.csv"))
    rt = pd.read_csv(find(a.rerun, "tess_hot_census.csv"))
    fdet = set(ft.loc[ft["detections"] > 0, "target"])
    rdet = set(rt.loc[rt["detections"] > 0, "target"])
    print(f"\nTESS census: frozen {len(ft)} targets / {len(fdet)} detections; rerun {len(rt)} targets / {len(rdet)} detections")
    if fdet != rdet:
        print(f"  [note] detections differ: only frozen {sorted(fdet - rdet)}, only rerun {sorted(rdet - fdet)}")

    print()
    for msg in failures:
        print(f"[FAIL] {msg}")
    print(f"RERUN COMPARISON: {'PASS' if not failures else 'FAIL'}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())

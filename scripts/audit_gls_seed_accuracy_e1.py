#!/usr/bin/env python3
"""E1 (v3.8 audit, Section 24): GLS seed accuracy on fresh v3.8-style injections.

Draws 15 new realizations per regime per cadence with the exact v3.8 signal
generators of scripts/run_v38_final.py::run_calib and runs ONLY the GLS
prewhitening seed step (P37.gls_prewhiten_seeds). No likelihood, no sampling,
no dynesty.

Regimes
  harm_cubic_linear, harm_cubic_spline500   (doublet 85.0 / 89.25 d + harmonic + cubic)
  coh_A003, coh_A008                         (pure doublet, A1 = 0.03 / 0.08)
  M2_Q2, M2_Q5                               (SHO GP, rho = 85.0 d, sigma = 0.08)

Metric: GLS p1 within +-3% of 85.0 d (all regimes); GLS p2 within +-3% of
89.25 d (doublet regimes only).

Output: results/validation_v38_final/e1_gls_seed_accuracy.csv (+ _summary.csv)
Hard limit: 60 CPU-seconds; partial results are written if the limit is hit.
"""

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_v38_final as R  # noqa: E402  (exact v3.8 generators/helpers)

import celerite2  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from celerite2 import terms  # noqa: E402

P37, CFG = R.P37, R.CFG
OUT = R.OUT_DIR / "e1_gls_seed_accuracy.csv"
OUT_SUM = R.OUT_DIR / "e1_gls_seed_accuracy_summary.csv"
N_REP = 15
CPU_LIMIT_S = 60.0
P1, P2, TOL = 85.0, 89.25, 0.03
REGIMES = ("harm_cubic_linear", "harm_cubic_spline500", "coh_A003", "coh_A008", "M2_Q2", "M2_Q5")
SEED_BASE = 20261205  # new seed stream, disjoint from CFG["seed"] + 12000 + ...


def main():
    c0 = time.process_time()
    rows, aborted = [], False
    for w_idx, w in enumerate(R.WINDOWS):
        lc0 = R.window_lc(w)
        t, err, b_idx, nb = lc0["t"], lc0["err"], lc0["b_idx"], lc0["n_bands"]
        s_true = np.ones(nb)
        s_true[1:] = 0.78
        s_vec = s_true[b_idx]
        dt = t - 0.5 * (t.min() + t.max())
        t_norm = dt / max(0.5 * lc0["baseline"], 1.0)
        diag = (err ** 2 + 0.015 ** 2) / (s_vec ** 2)
        for r_idx, regime in enumerate(REGIMES):
            rng = np.random.default_rng(SEED_BASE + 1000 * w_idx + 100 * r_idx)
            noise = lambda: rng.normal(0.0, np.hypot(err, 0.015))  # noqa: E731
            for i in range(N_REP):
                if time.process_time() - c0 > CPU_LIMIT_S:
                    aborted = True
                    break
                if regime.startswith("harm_cubic"):
                    a1, a2, ah = 0.08, 0.04, 0.016
                    ph1, ph2, phh = rng.uniform(0.0, 2.0 * np.pi, 3)
                    y = (s_vec * (a1 * np.cos(2 * np.pi * dt / P1 + ph1) + a2 * np.cos(2 * np.pi * dt / P2 + ph2)
                                  + ah * np.cos(4 * np.pi * dt / P1 + phh)) + 0.10 * t_norm ** 3 + noise())
                    lc = R._detrend_syn(lc0, y, regime.split("_")[-1])
                    doublet = True
                elif regime.startswith("coh"):
                    a1 = 0.03 if regime == "coh_A003" else 0.08
                    ph1, ph2 = rng.uniform(0.0, 2.0 * np.pi, 2)
                    y = s_vec * (a1 * np.cos(2 * np.pi * dt / P1 + ph1) + 0.5 * a1 * np.cos(2 * np.pi * dt / P2 + ph2)) + noise()
                    lc = dict(lc0, y=y)
                    doublet = True
                else:
                    q = 2.0 if regime == "M2_Q2" else 5.0
                    gp = celerite2.GaussianProcess(terms.SHOTerm(sigma=0.08, rho=P1, Q=q), mean=0.0)
                    gp.compute(t, diag=diag)
                    lc = dict(lc0, y=s_vec * P37.draw_gp_sample(gp, len(t), rng))
                    doublet = False
                sd = P37.gls_prewhiten_seeds(lc, CFG["p_min_cool"], CFG["p_max_cool"])
                p1_ok = abs(sd["p1"] / P1 - 1.0) <= TOL
                p2_ok = (abs(sd["p2"] / P2 - 1.0) <= TOL) if doublet else np.nan
                rows.append({"window": R.WINDOWS[w], "regime": regime, "rep_idx": i,
                             "n_obs": int(lc["n_obs"]), "baseline_d": float(lc["baseline"]),
                             "p1_gls": float(sd["p1"]), "p2_gls": float(sd["p2"]),
                             "p1_rel_err": float(sd["p1"] / P1 - 1.0),
                             "p2_rel_err": float(sd["p2"] / P2 - 1.0) if doublet else np.nan,
                             "p1_within_3pct": bool(p1_ok),
                             "p2_within_3pct": p2_ok,
                             "both_within_3pct": bool(p1_ok and p2_ok) if doublet else np.nan})
            if aborted:
                break
        if aborted:
            break
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)

    summ = []
    for (reg, win), g in list(df.groupby(["regime", "window"], sort=False)) + \
            [((r, "POOLED"), g) for r, g in df.groupby("regime", sort=False)]:
        d = {"regime": reg, "window": win, "n": len(g),
             "p1_within": int(g["p1_within_3pct"].sum()),
             "max_abs_p1_rel_err": float(g["p1_rel_err"].abs().max())}
        if g["p2_within_3pct"].notna().any():
            d["p2_within"] = int(g["p2_within_3pct"].astype(bool).sum())
            d["both_within"] = int(g["both_within_3pct"].astype(bool).sum())
        summ.append(d)
    pd.DataFrame(summ).to_csv(OUT_SUM, index=False)

    cpu = time.process_time() - c0
    print(f"E1: {len(df)} GLS seedings, CPU {cpu:.1f} s, aborted={aborted}")
    print(pd.DataFrame(summ).to_string(index=False))


if __name__ == "__main__":
    main()

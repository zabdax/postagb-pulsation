"""Drifting stochastic oscillator M2Pdot (revision R1).

The SHO oscillator M2 of the paper evaluated on a warped time axis
    tau(t) = dt + 0.5 * fdot * P0 * dt^2,   dt = t - t_mid,   fdot = -(Pdot / 365.25) / P0^2,
so that the oscillator phase advances as 2*pi*(f0*dt + fdot*dt^2/2): exactly the linear frequency drift of the
paper's chirp model M3 and of the drift-coverage injections (scripts/run_r1_referee.py, part driftcov). P0 is the SHO
period rho at mid-baseline. Pdot = 0 recovers M2. All M2 priors and the Eq. (2) likelihood with marginalized per-band
offsets are unchanged; Pdot has a uniform prior on [-2, 2] d/yr. Output: posterior on Pdot and lnZ(M2Pdot) - lnZ(M2).

Parts
  real   M2Pdot for the 12 cool stars on the locked light curves (real-star settings).
  calib  M2Pdot on drifting-SHO injections (driftcov generator: Q = 2, 5; Pdot = 0, -0.3, -1.0 d/yr; the star's
         P1 and sigma_50; exact timestamps and bands) for the five stars of Table A6, injection settings.
  python scripts/run_r1_drift_model.py --part real|calib --shard-idx K --num-shards N --workers W
  python scripts/run_r1_drift_model.py --assemble
"""
import argparse, json, math, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import celerite2  # noqa: E402
from celerite2 import terms  # noqa: E402
from scipy.stats import truncnorm  # noqa: E402
import run_v38_final as R38  # noqa: E402
import v38_models as V  # noqa: E402
import v39_rn_models as RN  # noqa: E402

P37, CFG, COOL = V.P37, V.CFG, R38.COOL
OUT = V.ROOT / "results" / "validation_r1_drift"
PDOT_LIM = 2.0
CAL_STARS = ("AFGL2688", "IRAS04296+3429", "IRAS05341+0852", "IRAS19500-1709", "IRAS22223+4327")
CAL_Q, CAL_PDOT, N_CAL = (2.0, 5.0), (0.0, -0.3, -1.0), 5
MAXCALL_INJ = 1_000_000


def warp(t, p0, pdot):
    dt = t - 0.5 * (t.min() + t.max())
    fdot = -(pdot / 365.25) / (p0 * p0)
    return dt + 0.5 * fdot * p0 * dt * dt


def m2pdot_loglike(t, y, err, b_idx, nb, jits, s_b, sig, rho, q, pdot):
    tau = warp(t, rho, pdot)
    if np.any(np.diff(tau) <= 0):          # the warp must preserve time order (holds for |Pdot| <= 2 on our baselines)
        return -1e30
    return RN.gp_linear_loglike(terms.SHOTerm(sigma=sig, rho=rho, Q=q), tau, y, err, b_idx, nb, jits, s_b)


def fit_m2pdot(lc, seeds, nlive, dlogz, maxcall, rstate):
    o = np.argsort(lc["t"]); t, y, err, b_idx, nb = lc["t"][o], lc["y"][o], lc["err"][o], lc["b_idx"][o], lc["n_bands"]
    (a1, b1), _, pmin, pmax = RN._windows(seeds)
    sig_lo, sig_hi = CFG["sigma_bounds"]
    tn_k = truncnorm(0.0, CFG["kappa_max"] / CFG["kappa_sigma"], loc=0.0, scale=CFG["kappa_sigma"])
    n_nl = 4
    ndim = n_nl + 2 * nb - 1

    def pt(u):
        x = np.empty_like(u)
        x[0], x[1] = RN._logu(u[0], sig_lo, sig_hi), RN._logu(u[1], a1, b1)
        x[2] = float(tn_k.ppf(np.clip(u[2], 1e-9, 1 - 1e-9)))
        x[3] = -PDOT_LIM + 2 * PDOT_LIM * u[3]
        V._band_prior(u, x, n_nl, nb)
        return x

    @RN._safe
    def ll(x):
        jits, s_b = V._unpack(x, n_nl, nb)
        return m2pdot_loglike(t, y, err, b_idx, nb, jits, s_b, x[0], x[1], 1.0 / max(x[2], 1e-6), x[3])

    _, eq, ess, lnz, lnz_err, ncall, hit = RN._run(ll, pt, ndim, nlive, dlogz, maxcall, rstate)
    occam = P37.occam_log_volume(a1, b1, pmin, pmax)
    pd_ = eq[:, 3]; q = 1.0 / np.clip(eq[:, 2], 1e-6, None)
    pc = np.percentile(pd_, [2.5, 16, 50, 84, 97.5])
    return {"lnz": lnz + occam, "lnz_err": lnz_err, "ess": ess, "ncall": ncall, "hit_maxcall": hit,
            "pdot_025": float(pc[0]), "pdot_16": float(pc[1]), "pdot_50": float(pc[2]), "pdot_84": float(pc[3]), "pdot_975": float(pc[4]),
            "pdot_abs95": float(np.percentile(np.abs(pd_), 95)), "Q_50": float(np.median(q)), "P_50": float(np.median(eq[:, 1]))}


def _save(p, o):
    p.parent.mkdir(parents=True, exist_ok=True); p.write_text(json.dumps(o, indent=2, default=R38._json_default), encoding="utf-8")


def tasks(part):
    if part == "real":
        return [(f"real__{c}", c, CFG["seed"] + 31000 + 17 * i, float(COOL.loc[c, "n_obs"])) for i, c in enumerate(COOL.index)]
    out = []
    for si, c in enumerate(CAL_STARS):
        for qi, q in enumerate(CAL_Q):
            for pi, p in enumerate(CAL_PDOT):
                for r in range(N_CAL):
                    out.append((f"calib__{c}__Q{q:g}__P{p:+.1f}__{r}", (c, q, p, r), CFG["seed"] + 32000 + 1000 * si + 100 * qi + 10 * pi + r, float(COOL.loc[c, "n_obs"])))
    return out


def inject(c, q, pdot, rng):
    """Identical generator to run_r1_referee.py driftcov (warped SHO, s_b = 0.78, jitter 0.015 mag)."""
    row, lc, seeds = R38.locked_lc_and_seeds(c)
    t, err, b_idx, nb = lc["t"], lc["err"], lc["b_idx"], lc["n_bands"]
    s_true = np.ones(nb); s_true[1:] = 0.78; s_vec = s_true[b_idx]
    p0 = float(seeds["p1"]); sig = float(COOL.loc[c, "sigma_50"])
    tau = warp(t, p0, pdot); o = np.argsort(tau)
    gp = celerite2.GaussianProcess(terms.SHOTerm(sigma=sig, rho=p0, Q=q), mean=0.0); gp.compute(tau[o], diag=np.full(len(t), 1e-12))
    f = np.empty(len(t)); f[o] = P37.draw_gp_sample(gp, len(t), rng)
    y = s_vec * f + rng.normal(0.0, np.hypot(err, 0.015))
    return row, dict(lc, y=y), seeds


def run_task(part, task):
    tid, spec, seed, _ = task
    ck = OUT / f"ckpt_{part}" / f"{tid}.json"
    if ck.exists():
        return json.loads(ck.read_text(encoding="utf-8"))
    t0 = time.time(); rng = np.random.default_rng(seed)
    if part == "real":
        row, lc, seeds = R38.locked_lc_and_seeds(spec)
        r = fit_m2pdot(lc, seeds, CFG["nlive_real"], CFG["dlogz_real"], CFG["maxcall_real"], rng)
        out = {"canon": spec, "target": str(row["target"]), "lnz_M2": float(COOL.loc[spec, "lnz_M2"]), **r}
    else:
        c, q, p, rep = spec
        row, lc, seeds = inject(c, q, p, rng)
        r = fit_m2pdot(lc, seeds, CFG["nlive_inj"], CFG["dlogz_inj"], MAXCALL_INJ, rng)
        m2 = P37.fit_gp_model(lc, seeds, "M2", False, CFG["nlive_inj"], CFG["dlogz_inj"], rng, maxcall=MAXCALL_INJ)
        out = {"canon": c, "target": str(row["target"]), "Q_true": q, "pdot_true": p, "rep": rep, "lnz_M2": m2["lnz"], **r}
    out["task"] = tid; out["elapsed_s"] = time.time() - t0
    _save(ck, out); print(f"  [DONE] {tid} ({out['elapsed_s']:.0f}s)", flush=True)
    return out


def _worker(a):
    return run_task(*a)


def lpt(ts, k, n):
    bins = [[] for _ in range(n)]; load = [0.0] * n
    for t in sorted(ts, key=lambda x: -x[3]):
        j = int(np.argmin(load)); bins[j].append(t); load[j] += t[3]
    return bins[k]


def assemble():
    for part in ("real", "calib"):
        rows = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((OUT / f"ckpt_{part}").glob("*.json"))]
        if not rows: continue
        d = pd.DataFrame(rows); d["dlnz_M2Pdot_M2"] = d.lnz - d.lnz_M2
        if part == "calib":
            d["covered"] = (d.pdot_025 <= d.pdot_true) & (d.pdot_975 >= d.pdot_true)
            d["excl_zero"] = (d.pdot_025 > 0) | (d.pdot_975 < 0)
        d.to_csv(OUT / f"drift_model_{part}.csv", index=False, float_format="%.9g")
        cols = ["target", "pdot_025", "pdot_50", "pdot_975", "dlnz_M2Pdot_M2", "Q_50", "ess", "hit_maxcall"] + (["Q_true", "pdot_true", "covered", "excl_zero"] if part == "calib" else [])
        print(f"== {part}"); print(d[cols].round(3).to_string())
        if part == "calib":
            print(d.groupby(["Q_true", "pdot_true"])[["covered", "excl_zero"]].mean())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["real", "calib"]); ap.add_argument("--shard-idx", type=int, default=0)
    ap.add_argument("--num-shards", type=int, default=1); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--assemble", action="store_true")
    a = ap.parse_args()
    if a.assemble:
        assemble(); return
    mine = lpt(tasks(a.part), a.shard_idx, a.num_shards)
    print(f"[{a.part}] shard {a.shard_idx}/{a.num_shards}: {len(mine)} tasks", flush=True)
    if a.workers <= 1:
        for t in mine: run_task(a.part, t)
    else:
        with ProcessPoolExecutor(a.workers) as ex:
            for f in as_completed([ex.submit(_worker, (a.part, t)) for t in mine]): f.result()


if __name__ == "__main__":
    main()

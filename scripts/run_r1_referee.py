"""Revision R1: computations requested by the referee-style review. All likelihoods and priors are those of the
paper (scripts/v38_models.py, scripts/v39_rn_models.py, pipeline v3.7); nothing in the primary fits is changed.

Parts
  m1hrn     M1H+RN: harmonic doublet with cubic baseline (M1H design) plus Matern-3/2 red noise (M4/M1RN priors),
            on the locked light curves of the ten Valparaiso shells. Compared with max(lnZ M2, lnZ M2RN).
  matnull   Aperiodic nulls drawn from Matern-3/2 and Matern-5/2 kernels (sigma 0.08 mag, rho log-U[30, 300] d) on the
            two-band calibration cadences of IRAS 07134+1005, IRAS 22223+4327 and AFGL 2688; GLS-seeded M2, M4 (Matern-3/2)
            and M4 Matern-5/2 fits (injection settings). False oscillation: dlnZ(M2 - M4) >= 5, and against the better null.
  detrend   M2 and M4 (real-star settings) on every preprocessing variant of every cool star (the 41 non-primary
            variants of Section 5.3), with the primary GLS seeds.
  driftcov  Coverage of the dense 2001-point profile-likelihood |Pdot|_95: SHO oscillators (Q = 2, 5; sigma = star's
            sigma_50; period = star's P1) whose frequency drifts linearly as in the paper's chirp model (Pdot = 0, -0.3, -1.0 d/yr at mid-baseline), drawn by time-warping
            the SHO process on each star's exact timestamps and bands (s_b = 0.78 for secondary bands, jitter 0.015 mag),
            for the five stars with published bounds below 0.6 d/yr.

  python scripts/run_r1_referee.py --part PART --shard-idx K --num-shards N --workers W
  python scripts/run_r1_referee.py --assemble
"""
import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import celerite2  # noqa: E402
from celerite2 import terms  # noqa: E402

import run_v38_final as R38  # noqa: E402
import v38_models as V  # noqa: E402
import v39_rn_models as RN  # noqa: E402

P37, CFG, COOL = V.P37, V.CFG, R38.COOL
OUT = V.ROOT / "results" / "validation_r1_referee"
MAXCALL_INJ = 1_000_000
VALPARAISO = [c for c in COOL.index if c not in ("IRAS20000+3239", "IRAS21289+5815")]
NULL_CADENCES = ("IRAS07134+1005", "IRAS22223+4327", "AFGL2688")
NULL_KERNELS = ("mat32", "mat52")
N_NULL = 10
DRIFT_STARS = ("AFGL2688", "IRAS04296+3429", "IRAS05341+0852", "IRAS19500-1709", "IRAS22223+4327")
DRIFT_Q = (2.0, 5.0)
DRIFT_PDOT = (0.0, -0.3, -1.0)
N_DRIFT = 100


def _save(p, o):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(o, indent=2, default=R38._json_default), encoding="utf-8")


def _raw(canon):
    return pd.read_parquet(V.DELIV_DIR / "prepared" / "cool_lcs" / f"{canon}.parquet")


# ------------------------------------------------------------------ M1H + red noise
def m1hrn_cols(t, b_idx, s_b, p1, p2, baseline):
    """M1H columns in the s_b-rescaled GP space: sinusoids/harmonics enter unscaled (they are s_b-scaled in data
    space), the cubic baseline is unscaled in data space (as M1H), hence divided by s_b here."""
    dt = t - 0.5 * (t.min() + t.max())
    tau = dt / max(0.5 * baseline, 1.0)
    s_vec = s_b[b_idx]
    w1, w2 = 2.0 * np.pi / p1, 2.0 * np.pi / p2
    cols = np.column_stack([np.cos(w1 * dt), np.sin(w1 * dt), np.cos(2 * w1 * dt), np.sin(2 * w1 * dt),
                            np.cos(w2 * dt), np.sin(w2 * dt), np.cos(2 * w2 * dt), np.sin(2 * w2 * dt),
                            tau / s_vec, tau ** 2 / s_vec, tau ** 3 / s_vec])
    sw, st = CFG["linear_prior_std"], CFG["trend_prior_std"]
    return cols, [sw, sw, 0.5 * sw, 0.5 * sw, sw, sw, 0.5 * sw, 0.5 * sw, st, st, st]


def m1hrn_loglike(t, y, err, b_idx, nb, jits, s_b, p1, p2, baseline, sig_rn, rho_rn):
    cols, stds = m1hrn_cols(t, b_idx, s_b, p1, p2, baseline)
    return RN.gp_linear_loglike(terms.Matern32Term(sigma=sig_rn, rho=rho_rn), t, y, err, b_idx, nb, jits, s_b, cols, stds)


def fit_m1hrn(lc, seeds, nlive, dlogz, maxcall, rstate):
    t, y, err, b_idx, nb = lc["t"], lc["y"], lc["err"], lc["b_idx"], lc["n_bands"]
    (a1, b1), (a2, b2), pmin, pmax = RN._windows(seeds)
    sig_lo, sig_hi = CFG["sigma_bounds"]
    rho_hi = max(lc["baseline"], 100.0)
    n_nl = 4
    ndim = n_nl + 2 * nb - 1

    def pt(u):
        x = np.empty_like(u)
        x[0], x[1] = RN._logu(u[0], a1, b1), RN._logu(u[1], a2, b2)
        x[2], x[3] = RN._logu(u[2], sig_lo, sig_hi), RN._logu(u[3], 1.0, rho_hi)
        V._band_prior(u, x, n_nl, nb)
        return x

    @RN._safe
    def ll(x):
        jits, s_b = V._unpack(x, n_nl, nb)
        return m1hrn_loglike(t, y, err, b_idx, nb, jits, s_b, x[0], x[1], lc["baseline"], x[2], x[3])

    _, eq, ess, lnz, lnz_err, ncall, hit = RN._run(ll, pt, ndim, nlive, dlogz, maxcall, rstate)
    occam = P37.occam_log_volume(a1, b1, pmin, pmax) + P37.occam_log_volume(a2, b2, pmin, pmax)
    med = np.median(eq[:, :4], axis=0)
    return {"lnz": lnz + occam, "lnz_raw": lnz, "lnz_err": lnz_err, "occam": occam, "ess": ess, "ncall": ncall,
            "hit_maxcall": hit, "P1_50": float(med[0]), "P2_50": float(med[1]), "sig_rn_50": float(med[2]), "rho_rn_50": float(med[3])}


# ------------------------------------------------------------------ tasks
def tasks(part):
    out = []
    if part == "m1hrn":
        for i, c in enumerate(VALPARAISO):
            out.append((f"m1hrn__{c}", c, CFG["seed"] + 21000 + 13 * i, float(COOL.loc[c, "n_obs"]) * 3))
    elif part == "matnull":
        for ci, w in enumerate(NULL_CADENCES):
            for ki, k in enumerate(NULL_KERNELS):
                for r in range(N_NULL):
                    out.append((f"matnull__{w}__{k}__{r}", (w, k, r), CFG["seed"] + 22000 + 1000 * ci + 100 * ki + r, 1.0))
    elif part == "detrend":
        for i, c in enumerate(COOL.index):
            used = str(COOL.loc[c, "detrend_used"])
            alt = "linear" if used == "spline500" else "spline500"
            for tag in ("v_only", "single_band", alt, "clip3sig"):
                for model in ("M2", "M4"):
                    out.append((f"detrend__{c}__{tag}__{model}", (c, tag, model), CFG["seed"] + 23000 + 37 * i,
                                float(COOL.loc[c, "n_obs"]) * (1.3 if model == "M2" else 1.0)))
    elif part == "driftcov":
        for si, c in enumerate(DRIFT_STARS):
            for qi, q in enumerate(DRIFT_Q):
                for pi, pdot in enumerate(DRIFT_PDOT):
                    out.append((f"driftcov__{c}__Q{q:g}__P{pdot:+.1f}", (c, q, pdot), CFG["seed"] + 24000 + 100 * si + 10 * qi + pi,
                                float(COOL.loc[c, "n_obs"])))
    return out


def variant_lc(canon, tag):
    used = str(COOL.loc[canon, "detrend_used"])
    kw = {"v_only": dict(mode=used, v_only=True), "single_band": dict(mode=used, single_band=True),
          "clip3sig": dict(mode=used, sigma_clip=True), "linear": dict(mode="linear"), "spline500": dict(mode="spline500")}[tag]
    return P37.clean_and_detrend(_raw(canon), **kw)


def dense_pdot(t, y, err, p0):
    """Dense 2001-point profile likelihood of the paper (reproduces Table 3 exactly)."""
    t_mid = 0.5 * (t.min() + t.max()); dt = t - t_mid; f0 = 1.0 / p0
    inv_v = 1.0 / (err ** 2 + 0.015 ** 2); ts = max(np.ptp(t), 1.0); one = np.ones_like(dt)

    def nll(pd_):
        fdot = -(pd_ / 365.25) / (p0 * p0); ph = 2 * np.pi * (f0 * dt + 0.5 * fdot * dt * dt)
        X = np.column_stack([one, dt / ts, np.cos(ph), np.sin(ph)])
        b = np.linalg.solve((X.T * inv_v) @ X + 1e-9 * np.eye(4), (X.T * inv_v) @ y)
        return 0.5 * float(np.sum(((y - X @ b) ** 2) * inv_v))

    g = np.linspace(-2.0, 2.0, 2001); n = np.array([nll(x) for x in g]); ci = g[n <= n.min() + 1.9205]
    return float(g[np.argmin(n)]), float(ci.min()), float(ci.max()), float(np.max(np.abs(ci)))


def run_task(part, task):
    tid, spec, seed, _ = task
    ck = OUT / f"ckpt_{part}" / f"{tid}.json"
    if ck.exists():
        return json.loads(ck.read_text(encoding="utf-8"))
    t0 = time.time(); rng = np.random.default_rng(seed)
    if part == "m1hrn":
        row, lc, seeds = R38.locked_lc_and_seeds(spec)
        r = fit_m1hrn(lc, seeds, CFG["nlive_real"], CFG["dlogz_real"], CFG["maxcall_real"], rng)
        out = {"canon": spec, "target": str(row["target"]), **{f"M1HRN_{k}": v for k, v in r.items()}}
    elif part == "matnull":
        w, kern, rep = spec
        lc0 = R38.window_lc(w)
        t, err, b_idx, nb = lc0["t"], lc0["err"], lc0["b_idx"], lc0["n_bands"]
        s_true = np.ones(nb); s_true[1:] = 0.78; s_vec = s_true[b_idx]
        rho = float(math.exp(rng.uniform(math.log(30.0), math.log(300.0))))
        k = terms.Matern32Term(sigma=0.08, rho=rho) if kern == "mat32" else ALT.make_matern52_celerite_term(0.08, rho, eps=0.005)
        gp = celerite2.GaussianProcess(k, mean=0.0); gp.compute(t, diag=(err ** 2 + 0.015 ** 2) / s_vec ** 2)
        y = s_vec * P37.draw_gp_sample(gp, len(t), rng)
        lc = dict(lc0, y=y)
        seeds = P37.gls_prewhiten_seeds(lc, CFG["p_min_cool"], CFG["p_max_cool"])
        nl, dz = CFG["nlive_inj"], CFG["dlogz_inj"]
        m2 = P37.fit_gp_model(lc, seeds, "M2", False, nl, dz, rng, maxcall=MAXCALL_INJ)
        m4 = P37.fit_gp_model(lc, seeds, "M4", False, nl, dz, rng, maxcall=MAXCALL_INJ)
        m5 = ALT.fit_m4_celerite_alt(lc, "M4_Mat52", nl, dz, MAXCALL_INJ, rng)
        out = {"cadence": w, "kernel": kern, "rep": rep, "rho_true": rho, "p1_seed": float(seeds["p1"]),
               "lnz_M2": m2["lnz"], "lnz_M4": m4["lnz"], "lnz_M4Mat52": m5["lnz"], "Q50_M2": m2["Q_50"], "Q95_M2": m2["Q_95"],
               "min_ess": float(min(m2["ess"], m4["ess"], m5["ess"])),
               "hit_maxcall": bool(m2["hit_maxcall"] or m4["hit_maxcall"] or m5["hit_maxcall"])}
    elif part == "detrend":
        c, tag, model = spec
        row, lc_p, seeds = R38.locked_lc_and_seeds(c)
        lc = variant_lc(c, tag)
        if lc is None:
            out = {"canon": c, "variant": tag, "model": model, "skipped": True}
        else:
            r = P37.fit_gp_model(lc, seeds, model, False, CFG["nlive_real"], CFG["dlogz_real"], rng, maxcall=CFG["maxcall_real"])
            out = {"canon": c, "target": str(row["target"]), "variant": tag, "model": model, "n_obs": int(lc["n_obs"]),
                   "lnz": r["lnz"], "ess": r["ess"], "hit_maxcall": r["hit_maxcall"],
                   **({"Q_50": r["Q_50"], "Q_95": r["Q_95"], "sigma_50": r["sigma_50"]} if model == "M2" else {})}
    elif part == "driftcov":
        c, q, pdot = spec
        row, lc, seeds = R38.locked_lc_and_seeds(c)
        t, err, b_idx, nb = lc["t"], lc["err"], lc["b_idx"], lc["n_bands"]
        s_true = np.ones(nb); s_true[1:] = 0.78; s_vec = s_true[b_idx]
        p0 = float(seeds["p1"]); sig = float(COOL.loc[c, "sigma_50"]); tm = 0.5 * (t.min() + t.max()); kk = pdot / 365.25
        fdot = -kk / (p0 * p0); dt_ = t - tm
        tau = dt_ + 0.5 * fdot * p0 * dt_ ** 2   # warped time: phase 2*pi*(f0*dt + fdot*dt^2/2), exactly the chirp model of the profile
        o = np.argsort(tau)
        rows = []
        for i in range(N_DRIFT):
            gp = celerite2.GaussianProcess(terms.SHOTerm(sigma=sig, rho=p0, Q=q), mean=0.0)
            gp.compute(tau[o], diag=np.full(len(t), 1e-12))
            f = np.empty(len(t)); f[o] = P37.draw_gp_sample(gp, len(t), rng)
            y = s_vec * f + rng.normal(0.0, np.hypot(err, 0.015))
            mle, lo, hi, ul = dense_pdot(t, y, err, p0)
            rows.append({"rep": i, "mle": mle, "lo": lo, "hi": hi, "ul": ul})
        d = pd.DataFrame(rows)
        out = {"canon": c, "target": str(row["target"]), "Q": q, "pdot_true": pdot, "p0": p0, "sigma": sig, "n": len(d),
               "cover_interval": float(((d.lo <= pdot) & (d.hi >= pdot)).mean()),
               "cover_ul": float((abs(pdot) <= d.ul).mean()),
               "excludes_zero": float(((d.lo > 0) | (d.hi < 0)).mean()),
               "ul_median": float(d.ul.median()), "ul_p95": float(d.ul.quantile(0.95)), "rows": rows}
    out["task"] = tid; out["elapsed_s"] = time.time() - t0
    _save(ck, out)
    print(f"  [DONE] {tid} ({out['elapsed_s']:.0f}s)", flush=True)
    return out


ALT = None


def _init():
    global ALT
    import audit_alt_models_v37 as A
    ALT = A


def _worker(args):
    _init()
    return run_task(*args)


def lpt(ts, k, n):
    bins = [[] for _ in range(n)]; load = [0.0] * n
    for t in sorted(ts, key=lambda x: -x[3]):
        j = int(np.argmin(load)); bins[j].append(t); load[j] += t[3]
    return bins[k]


def assemble():
    def load(part):
        return [json.loads(p.read_text(encoding="utf-8")) for p in sorted((OUT / f"ckpt_{part}").glob("*.json"))]
    res = {}
    a = load("m1hrn")
    if a:
        rn = pd.read_csv(V.ROOT / "results" / "validation_v39_rn" / "rn_real12.csv").set_index("canon")
        d = pd.DataFrame([{k: v for k, v in r.items() if not isinstance(v, list)} for r in a]).set_index("canon")
        d["lnz_M2"] = rn.loc[d.index, "lnz_M2"]; d["M2RN_lnz"] = rn.loc[d.index, "M2RN_lnz"]; d["M1RN_lnz"] = rn.loc[d.index, "M1RN_lnz"]
        d["dlnz_M1HRN_best_osc"] = d.M1HRN_lnz - d[["lnz_M2", "M2RN_lnz"]].max(axis=1)
        d["dlnz_M1HRN_M2RN"] = d.M1HRN_lnz - d.M2RN_lnz
        d["dlnz_M1RN_M2RN"] = d.M1RN_lnz - d.M2RN_lnz
        d["dlnz_bestcohRN_best_osc"] = d[["M1HRN_lnz", "M1RN_lnz"]].max(axis=1) - d[["lnz_M2", "M2RN_lnz"]].max(axis=1)
        d.reset_index().to_csv(OUT / "m1hrn_real10.csv", index=False); res["m1hrn"] = d
    a = load("matnull")
    if a:
        d = pd.DataFrame(a); d["dlnz_M2_M4"] = d.lnz_M2 - d.lnz_M4; d["dlnz_M2_bestnull"] = d.lnz_M2 - d[["lnz_M4", "lnz_M4Mat52"]].max(axis=1)
        d.to_csv(OUT / "matern_nulls.csv", index=False); res["matnull"] = d
    a = load("detrend")
    if a:
        d = pd.DataFrame([r for r in a if not r.get("skipped")])
        w = d.pivot_table(index=["canon", "target", "variant"], columns="model", values="lnz").reset_index()
        q = d[d.model == "M2"][["canon", "variant", "Q_50", "Q_95", "sigma_50"]]
        w = w.merge(q, on=["canon", "variant"]); w["dlnz_M2_M4"] = w.M2 - w.M4
        w["min_ess"] = w.apply(lambda r: d[(d.canon == r.canon) & (d.variant == r.variant)].ess.min(), axis=1)
        w["hit_maxcall"] = w.apply(lambda r: bool(d[(d.canon == r.canon) & (d.variant == r.variant)].hit_maxcall.any()), axis=1)
        w.to_csv(OUT / "detrend_m2_m4.csv", index=False); res["detrend"] = w
    a = load("driftcov")
    if a:
        d = pd.DataFrame([{k: v for k, v in r.items() if k != "rows"} for r in a]); d.to_csv(OUT / "drift_coverage.csv", index=False); res["driftcov"] = d
    for k, v in res.items():
        print(f"== {k}"); print(v.round(3).to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["m1hrn", "matnull", "detrend", "driftcov"])
    ap.add_argument("--shard-idx", type=int, default=0); ap.add_argument("--num-shards", type=int, default=1)
    ap.add_argument("--workers", type=int, default=1); ap.add_argument("--assemble", action="store_true")
    a = ap.parse_args()
    if a.assemble:
        assemble(); return
    mine = lpt(tasks(a.part), a.shard_idx, a.num_shards)
    print(f"[{a.part}] shard {a.shard_idx}/{a.num_shards}: {len(mine)} tasks", flush=True)
    if a.workers <= 1:
        _init()
        for t in mine:
            run_task(a.part, t)
    else:
        with ProcessPoolExecutor(a.workers) as ex:
            for f in as_completed([ex.submit(_worker, (a.part, t)) for t in mine]):
                f.result()


if __name__ == "__main__":
    main()

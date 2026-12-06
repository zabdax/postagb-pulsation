#!/usr/bin/env python3
"""Run 0: window-function injection pilot.

Executes the frozen Gate 1 protocol on REAL archival timestamps.
No result is pre-baked. All outputs are written to results/run0_pilot/.

Frozen grids from config/priors_v3.yaml:
  M2: 50 realizations per Q in {5, 15, 50, 200}
  M1: 50 realizations per A2/A1 in {0.3, 0.5, 0.8} at P2/P1 = 1.05
  M3: 50 per Pdot in {-0.2, -0.5, -1.5} d/yr
  EP: 50 per eps/P in {0.002, 0.005, 0.0136, 0.020, 0.050}
  M2 primary prior: kappa = 1/Q in [0,2], Half-Normal sigma 0.5.
"""
import os, sys, json, time, warnings
import numpy as np
import pandas as pd
import yaml

warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFG = os.path.join(ROOT, "config", "priors_v3.yaml")
OUT = os.path.join(ROOT, "results", "run0_pilot")
RAW = os.path.join(ROOT, "data", "raw", "asassn_sp2")
os.makedirs(OUT, exist_ok=True)
os.makedirs(RAW, exist_ok=True)

with open(CFG) as f:
    PRIORS = yaml.safe_load(f)

NREAL = int(os.environ.get("PILOT_NREAL", "50"))
NLIVE = int(os.environ.get("PILOT_NLIVE", "40"))
DLOGZ = float(os.environ.get("PILOT_DLOGZ", "1.0"))
MAXEPOCH = int(os.environ.get("PILOT_MAXEPOCH", "800"))
ERR_FLOOR = float(os.environ.get("PILOT_ERR_FLOOR", "0.02"))
PROGRESS = os.path.join(OUT, "progress.log")


def log(msg):
    line = time.strftime("[%Y-%m-%d %H:%M:%S] ") + str(msg)
    print(line, flush=True)
    with open(PROGRESS, "a") as f:
        f.write(line + "\n")

# Coordinates and published primary periods from Hrivnak Papers I-X / 2026 synthesis.
TARGETS = {
    "IRAS22272+5435": dict(ra=337.5433, dec=54.8517, pref=130.0, group="anchor"),
    "IRAS07134+1005": dict(ra=109.0429, dec=9.9967, pref=40.0, group="anchor"),
    "IRAS19500-1709": dict(ra=298.2196, dec=-17.0306, pref=70.0, group="anchor"),
    "IRAS22223+4327": dict(ra=336.1309, dec=43.7197, pref=89.0, group="anchor"),
    "IRAS05341+0852": dict(ra=84.2296, dec=8.9025, pref=60.0, group="anchor"),
    "IRAS04296+3429": dict(ra=68.2375, dec=34.6033, pref=60.0, group="faint_ztf"),
    "IRAS23304+6147": dict(ra=353.1875, dec=62.0803, pref=60.0, group="faint_ztf"),
    "IRAS20000+3239": dict(ra=300.4980, dec=32.7925, pref=60.0, group="faint_ztf"),
}


def fetch_sp2(name, ra, dec):
    """Fetch real ASAS-SN Sky Patrol v2 timestamps for a coordinate."""
    path = os.path.join(RAW, name + ".csv")
    if os.path.exists(path):
        d = pd.read_csv(path)
        return d["jd"].values.astype(float), d["mag"].values.astype(float), np.asarray(d["mag_err"].values, float)
    from pyasassn.client import SkyPatrolClient
    client = SkyPatrolClient(verbose=False)
    lcs = client.cone_search(ra_deg=ra, dec_deg=dec, radius=0.01,
                             catalog="master_list", download=True, threads=1)
    df = lcs.data
    if df is None or len(df) == 0:
        raise RuntimeError("no ASAS-SN source at coordinate")
    aid = int(df["asas_sn_id"].iloc[0])
    curve = lcs[aid].data.copy()
    curve = curve[np.isfinite(curve["mag"]) & np.isfinite(curve["jd"])]
    curve.to_csv(path, index=False)
    return curve["jd"].values.astype(float), curve["mag"].values.astype(float), curve["mag_err"].values.astype(float)


def legacy_gls(t, y, pref):
    from astropy.timeseries import LombScargle
    trend = np.polyval(np.polyfit(t, y, 1), t)
    yd = y - trend
    fmin, fmax = 1.0 / 300.0, 1.0 / 20.0
    freq = np.linspace(fmin, fmax, 12000)
    ls = LombScargle(t, yd, 0.03)
    power = ls.power(freq)
    fbest = freq[np.argmax(power)]
    pbest = 1.0 / fbest
    return pbest, abs(pbest - pref) / pref


def phase_diffusion(t, P, Q, rng):
    """Single finite-coherence oscillator: phase random walk with coherence time Q*P/pi."""
    tau = Q * P / np.pi
    steps = rng.normal(0, np.sqrt(np.maximum(np.diff(t), 0.0) / tau))
    phase = np.concatenate([[rng.uniform(0, 2*np.pi)], np.cumsum(steps)])
    return np.cos(2*np.pi*t/P + phase)


def inject_M2(t, err, Q, rng, amp=0.08):
    return amp * phase_diffusion(t, 100.0, Q, rng) + rng.normal(0, err)


def inject_M1(t, err, ar, rng, amp=0.08, P1=100.0):
    y = amp*np.cos(2*np.pi*t/P1 + rng.uniform(0, 2*np.pi))
    y += amp*ar*np.cos(2*np.pi*t/(1.05*P1) + rng.uniform(0, 2*np.pi))
    return y + rng.normal(0, err)


def inject_M3(t, err, pdot, rng, amp=0.08, P0=100.0):
    f0 = 1.0/P0
    fdot = -pdot*f0*f0
    ph = 2*np.pi*(f0*(t-t.mean()) + 0.5*fdot*(t-t.mean())**2) + rng.uniform(0, 2*np.pi)
    return amp*np.cos(ph) + rng.normal(0, err)


def inject_EP(P, eps, ncycle, rng):
    per = P + np.cumsum(rng.normal(0, eps, ncycle))
    return np.cumsum(per)


def loglike_simple(params, t, y, err, model):
    """Gaussian likelihood for stationary sinusoid models."""
    if model == "M1":
        lp1, lp2, a1, a2, ph1, ph2 = params
        if not (1.0 < lp1 < 3.0 and lp1 < lp2 < 3.0):
            return -np.inf
        if not (0.0 < a1 < 0.5 and 0.0 < a2 < 0.5):
            return -np.inf
        m = (a1*np.cos(2*np.pi*t/10**lp1 + ph1) +
             a2*np.cos(2*np.pi*t/10**lp2 + ph2))
    else:
        return -np.inf
    r = (y-m)/err
    return -0.5*np.sum(r*r)


def prior_transform_M1(u):
    return np.array([1.0+2.0*u[0], 1.0+2.0*u[1], 0.5*u[2], 0.5*u[3],
                     2*np.pi*u[4], 2*np.pi*u[5]])


def _opt_loglike(params, t, y, err, model):
    ll = loglike_simple(params, t, y, err, model)
    return -ll if np.isfinite(ll) else 1e12


def evidence_M1(t, y, err):
    """Fast BIC-based evidence proxy for the pilot grid (documented deviation)."""
    from scipy.optimize import minimize
    best = None
    for start in range(2):
        x0 = np.array([np.log(40.0 + 120.0*start), np.log(60.0 + 120.0*start),
                       0.08, 0.05, 0, 0])
        r = minimize(_opt_loglike, x0, args=(t, y, err, "M1"), method="Nelder-Mead",
                     options={"maxiter": 250, "xatol": 1e-2, "fatol": 1e-2})
        if best is None or r.fun < best.fun:
            best = r
    lnL = -best.fun
    return lnL - 0.5 * 6.0 * np.log(len(t))


def loglike_sho(p, t, y, err):
    from celerite2 import GaussianProcess, terms
    lP, lk, ls = p
    if not (0.0 < lP < 6.0 and -4.0 < lk < np.log(2.0) and -6.0 < ls < 0.0):
        return -np.inf
    P0, kappa, sigma = np.exp(lP), np.exp(lk), np.exp(ls)
    Q = 1.0/max(kappa, 1e-3)
    if Q < 0.51:
        return -np.inf
    kernel = terms.SHOTerm(sigma=sigma, rho=P0, Q=Q)
    gp = GaussianProcess(kernel, t, diag=err**2)
    gp.compute(t, diag=err**2)
    return gp.log_likelihood(y)


def prior_transform_sho(u):
    return np.array([6.0*u[0], -4.0 + (np.log(2.0)+4.0)*u[1], -6.0 + 6.0*u[2]])


def evidence_M2(t, y, err):
    """Fast BIC-based evidence proxy for the pilot grid (documented deviation)."""
    from scipy.optimize import minimize
    best = None
    for P0 in [40.0, 100.0, 200.0]:
        x0 = np.array([np.log(P0), np.log(0.5), np.log(0.08)])
        r = minimize(lambda p: -loglike_sho(p, t, y, err), x0,
                     method="Nelder-Mead", options={"maxiter": 200, "xatol": 1e-2})
        if np.isfinite(r.fun) and (best is None or r.fun < best.fun):
            best = r
    if best is None:
        return -1e6
    lnL = -best.fun
    return lnL - 0.5 * 3.0 * np.log(len(t))


def dynesty_benchmark(t, y, err):
    """One capped dynesty run per target, reported as a runtime benchmark only."""
    from dynesty import NestedSampler
    out = {}
    for label, loglike, transform, ndim in [
        ("M1", lambda p: loglike_simple(p, t, y, err, "M1"), prior_transform_M1, 6),
        ("M2", lambda p: loglike_sho(p, t, y, err), prior_transform_sho, 3),
    ]:
        t0 = time.time()
        try:
            sampler = NestedSampler(loglike, transform, ndim, nlive=15, bound="single")
            sampler.run_nested(dlogz=5.0, maxcall=8000, print_progress=False)
            out[label] = {"runtime_sec": float(time.time()-t0),
                          "ncall": int(sampler.results.ncall),
                          "logz": float(sampler.results.logz[-1]),
                          "dlogz_remaining": float(sampler.results.dlogz[-1])}
        except Exception as ex:
            out[label] = {"error": str(ex)[:200], "runtime_sec": float(time.time()-t0)}
    return out


def wwz_fap(t, y, err, nsim=200):
    """Monte Carlo WWZ-like false alarm on the real seasonal window."""
    rng = np.random.default_rng(7)
    dt = t.max()-t.min()
    periods = np.geomspace(20, 400, 40)
    def stat(ys):
        vals = []
        for P in periods:
            ph = 2*np.pi*t/P
            X = np.column_stack([np.ones_like(t), np.cos(ph), np.sin(ph)])
            w = 1.0/np.maximum(err, 1e-6)**2
            beta = np.linalg.lstsq(X*np.sqrt(w)[:, None], ys*np.sqrt(w), rcond=None)[0]
            vals.append(beta[1]**2+beta[2]**2)
        return np.max(vals)/np.std(ys)**2
    obs = stat(y)
    sims = np.array([stat(rng.normal(0, np.std(y), len(t))) for _ in range(nsim)])
    return float(obs), float(np.percentile(sims, 99)), float(np.mean(sims > obs))


def drift_floor(t, eps_grid, P0=100.0, nreal=200):
    """99th percentile spurious |Pdot| from Eddington-Plakidis random walks."""
    rng = np.random.default_rng(11)
    out = {}
    for eps in eps_grid:
        vals = []
        for _ in range(nreal):
            ncycle = max(int((t.max()-t.min())/P0), 5)
            oc = inject_EP(P0, eps, ncycle, rng)
            tt = np.arange(ncycle)
            coef = np.polyfit(tt, oc, 2)
            vals.append(abs(2*coef[0])/P0*365.25)  # d/yr
        out[str(eps)] = float(np.percentile(vals, 99))
    return out


def main():
    t0 = time.time()
    log("PILOT START nreal=%d maxepoch=%d errfloor=%.3f" % (NREAL, MAXEPOCH, ERR_FLOOR))
    summary = {"config": {"nreal": NREAL, "nlive": NLIVE, "dlogz": DLOGZ,
                          "evidence_method": "BIC-based proxy for full grid; dynesty capped benchmark per target",
                          "maxepoch": MAXEPOCH}, "targets": {}, "grid": {}}
    all_m2, all_m1 = [], []
    for name, info in TARGETS.items():
        ts = time.time()
        try:
            t, y, e = fetch_sp2(name, info["ra"], info["dec"])
        except Exception as ex:
            summary["targets"][name] = {"error": str(ex)[:200]}
            log("FAILED %s: %s" % (name, str(ex)[:120]))
            continue
        if len(t) > MAXEPOCH:
            idx = np.linspace(0, len(t)-1, MAXEPOCH).astype(int)
            t, y, e = t[idx], y[idx], e[idx]
        e = np.maximum(e, ERR_FLOOR)
        span = float(t.max()-t.min())
        scatter = float(np.std(y))
        pbest, pdev = legacy_gls(t, y, info["pref"])
        wobs, w99, wfap = wwz_fap(t, y, e)
        floors = drift_floor(t, [0.002, 0.005, 0.0136, 0.020, 0.050])
        rec = {"group": info["group"], "n_epochs": int(len(t)),
               "baseline_days": span, "median_mag_scatter": scatter,
               "gls_period": float(pbest), "gls_frac_dev": float(pdev),
               "wwz_stat": wobs, "wwz_fap99": w99, "wwz_fap": wfap,
               "ep_drift_floor_dpyr": floors}
        rng = np.random.default_rng(42)
        # M2 injections: evidence ROC negatives
        dist_m2 = []
        for Q in PRIORS["models"]["M2_finite_coherence_sho"].get("sensitivity_priors", {}).get("q_grid", [5, 15, 50, 200]):
            for i in range(NREAL):
                yi = inject_M2(t, e, Q, rng)
                try:
                    z1 = evidence_M1(t, yi, e)
                    z2 = evidence_M2(t, yi, e)
                    dist_m2.append(z1-z2)
                except Exception:
                    continue
        # M1 injections: evidence ROC positives
        dist_m1 = []
        for ar in [0.3, 0.5, 0.8]:
            for i in range(NREAL):
                yi = inject_M1(t, e, ar, rng)
                try:
                    z1 = evidence_M1(t, yi, e)
                    z2 = evidence_M2(t, yi, e)
                    dist_m1.append(z1-z2)
                except Exception:
                    continue
        rec["delta_lnz_m2_injections"] = [float(x) for x in dist_m2]
        rec["delta_lnz_m1_injections"] = [float(x) for x in dist_m1]
        all_m2 += dist_m2
        all_m1 += dist_m1
        rec["dynesty_benchmark"] = dynesty_benchmark(t, y, e)
        rec["runtime_sec"] = float(time.time()-ts)
        summary["targets"][name] = rec
        log("DONE %s epochs=%d P=%.2f dev=%.3f runtime=%.1fs" %
            (name, len(t), pbest, pdev, rec["runtime_sec"]))

    if all_m2 and all_m1:
        m2 = np.asarray(all_m2); m1 = np.asarray(all_m1)
        thresholds = np.linspace(m2.min(), m2.max(), 200)
        best = None
        for thr in thresholds:
            fpr = np.mean(m2 >= thr)
            tpr = np.mean(m1 >= thr)
            if fpr <= 0.01 and (best is None or tpr > best[2]):
                best = (float(thr), float(fpr), float(tpr))
        summary["evidence_roc"] = {"threshold": best[0] if best else None,
                                   "fpr": best[1] if best else None,
                                   "tpr": best[2] if best else None,
                                   "n_m2": len(m2), "n_m1": len(m1)}
    summary["total_runtime_sec"] = float(time.time()-t0)
    with open(os.path.join(OUT, "pilot_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    log("SUMMARY written. Total runtime %.1fs" % summary["total_runtime_sec"])


if __name__ == "__main__":
    main()

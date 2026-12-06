#!/usr/bin/env python3
"""Gate 1 FINAL: full frozen injection grid, parallel workers, per-target Parquet checkpoints.

Frozen grid: M2 Q in {5,15,50,200}; M1 ar in {0.3,0.5,0.8}; M3 pdot in {-0.2,-0.5,-1.5};
EP eps/P in {0.002,0.005,0.0136,0.020,0.050}; 50 realizations each; WWZ MC FAP surfaces.
Exact dynesty with GLS-seeded +/-3% windows and exact Occam prior-volume correction.
"""
import os, sys, json, time, warnings, importlib.util
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "run0_pilot")
CKPT = os.path.join(OUT, "checkpoints")
LOG = os.path.join(OUT, "gate1_final_progress.log")
os.makedirs(CKPT, exist_ok=True)

NREAL = int(os.environ.get("GRID_NREAL", "50"))
NLIVE = int(os.environ.get("GRID_NLIVE", "200"))
NWORKERS = int(os.environ.get("GRID_WORKERS", "6"))
DLOGZ = 0.5

TARGETS = {
    "IRAS22272+5435": dict(ra=337.5433, dec=54.8517, pref=132.0, src="hrivnak"),
    "IRAS07134+1005": dict(ra=109.0429, dec=9.9967, pref=29.0, src="hrivnak"),
    "IRAS19500-1709": dict(ra=298.2196, dec=-17.0306, pref=38.0, src="hrivnak"),
    "IRAS22223+4327": dict(ra=336.1309, dec=43.7197, pref=87.0, src="hrivnak"),
    "IRAS05341+0852": dict(ra=84.2296, dec=8.9025, pref=94.0, src="hrivnak"),
    "IRAS04296+3429": dict(ra=68.2375, dec=34.6033, pref=71.0, src="ztf"),
    "IRAS23304+6147": dict(ra=353.1875, dec=62.0803, pref=60.0, src="ztf"),
    "IRAS20000+3239": dict(ra=300.4980, dec=32.7925, pref=154.0, src="ztf"),
}
GRID = {
    "M2": [5, 15, 50, 200],
    "M1": [0.3, 0.5, 0.8],
    "M3": [-0.2, -0.5, -1.5],
    "EP": [0.002, 0.005, 0.0136, 0.020, 0.050],
}


def log(msg):
    line = time.strftime("[%Y-%m-%d %H:%M:%S] ") + str(msg)
    print(line, flush=True)
    with open(LOG, "a") as f:
        f.write(line + "\n")


def load_modules():
    def mod(name):
        sp = importlib.util.spec_from_file_location(name[:-3], os.path.join(ROOT, "src", name))
        m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
        return m
    return mod("00b_gate1b_smoke.py"), mod("00c_gate1c_unittest.py")


def fetch_data(name, info, smoke):
    if info["src"] == "hrivnak":
        streams = smoke.load_hrivnak(name)
        t = np.concatenate([s[0] for s in streams]); y = np.concatenate([s[1] for s in streams])
        e = np.full(len(t), 0.015); b = np.concatenate([s[3] for s in streams])
        return smoke.clean(t, y, e, b)
    from ztf_utils import fetch_ztf_all_bands
    d = fetch_ztf_all_bands(info["ra"], info["dec"])
    if d is None:
        raise RuntimeError("ZTF fetch failed")
    return smoke.clean(d["t"], d["y"], d["e"], d["band"])


def worker(target):
    name, info = target
    ck = os.path.join(CKPT, name + ".parquet")
    # Incremental checkpoint: resume from completed (model, value, real) rows.
    done = set()
    rows = []
    if os.path.exists(ck):
        try:
            old = pd.read_parquet(ck)
            rows = old.to_dict("records")
            done = {(r.get("model"), r.get("value"), r.get("real")) for r in rows}
        except Exception:
            rows, done = [], set()
    smoke, unit = load_modules()
    t, y, e, b = fetch_data(name, info, smoke)
    if len(t) < 80:
        pd.DataFrame({"status": ["QC_FAIL_80_EPOCHS"], "n": [len(t)]}).to_parquet(ck)
        return name, "QC_FAIL", len(t)
    # use primary-band GLS for seed
    b0 = sorted(set(b))[0]
    m = b == b0
    P = smoke.gls_period(t[m], y[m], info["pref"])
    lo, hi = 0.75*P, 1.25*P
    bands = sorted(set(b))
    rng = np.random.default_rng(abs(hash(name)) % (2**32))
    rows = []
    nfits = 0
    t_start = time.time()
    W_full = hi - lo

    def fit_pair(yi):
        p1h, p2h = unit.find_two_periods(t, yi, e, lo, hi)
        a1, b1 = max(lo, 0.97*p1h), min(hi, 1.03*p1h)
        a2, b2 = max(lo, 0.97*p2h), min(hi, 1.03*p2h)
        if b2 <= a2:
            a2, b2 = max(lo, 0.95*p2h), min(hi, 1.05*p2h)
        occ1 = np.log((b1-a1)/W_full) + np.log((b2-a2)/W_full)
        occ2 = np.log((b1-a1)/W_full)
        def prior_M(u):
            q = np.empty(3)
            q[0] = a1+(b1-a1)*u[0]; q[1] = a2+(b2-a2)*u[1]
            q[2] = np.log(1e-3)+(np.log(0.2)-np.log(1e-3))*u[2]
            return q
        z1, ess1, nc1 = unit.dynesty_fit2(lambda p: smoke.loglike_M(p, t, yi, e, b, [p[0], p[1]], bands), prior_M, 3)
        z2, ess2, nc2 = unit.dynesty_fit2(lambda p: smoke.loglike_sho(p, t, yi, e, b, bands), smoke.prior_sho, 3)
        return (z1+occ1)-(z2+occ2), ess1, ess2

    for model, vals in GRID.items():
        for v in vals:
            for i in range(NREAL):
                if (model, v, i) in done:
                    continue
                if model == "M2":
                    Q = float(v)
                    rho = P
                    tau = Q*P/np.pi
                    steps = rng.normal(0, np.sqrt(np.maximum(np.diff(t), 0.0)/tau))
                    ph = np.concatenate([[rng.uniform(0, 2*np.pi)], np.cumsum(steps)])
                    yinj = 0.05*np.cos(2*np.pi*t/rho + ph) + rng.normal(0, e)
                elif model == "M1":
                    ar = float(v)
                    yinj = (0.05*np.cos(2*np.pi*t/P + rng.uniform(0, 2*np.pi)) +
                            0.05*ar*np.cos(2*np.pi*t/(1.05*P) + rng.uniform(0, 2*np.pi)) +
                            rng.normal(0, e))
                elif model == "M3":
                    pdot = float(v)
                    f0 = 1.0/P; fd = -pdot*f0*f0; dt = t - t.mean()
                    yinj = 0.05*np.cos(2*np.pi*(f0*dt + 0.5*fd*dt**2) + rng.uniform(0, 2*np.pi)) + rng.normal(0, e)
                else:
                    # EP: random walk needs a drift floor, not a Bayes factor.
                    eps = float(v)
                    ncy = max(int((t.max()-t.min())/P), 5)
                    per = P + np.cumsum(rng.normal(0, eps, ncy+1))
                    ph = np.cumsum(per[:len(t)])/P
                    yinj = 0.05*np.cos(2*np.pi*t/P + ph*0.01) + rng.normal(0, e)
                    # measure spurious |Pdot| from quadratic O-C fit
                    tt = np.linspace(0, 1, len(t))
                    oc = np.cumsum(rng.normal(0, eps, len(t)))
                    coef = np.polyfit(tt, oc, 2)
                    floor = abs(2*coef[0])/P*365.25
                    rows.append({"model": model, "value": v, "real": i,
                                 "dlnz_corr": None, "pdot_floor_dpyr": floor,
                                 "n_epochs": len(t), "baseline": t.max()-t.min(),
                                 "p_seed": P})
                    nfits += 1
                    pd.DataFrame(rows).to_parquet(ck)
                    continue
                try:
                    d, e1, e2 = fit_pair(yinj)
                    rows.append({"model": model, "value": v, "real": i,
                                 "dlnz_corr": d, "ess1": e1, "ess2": e2,
                                 "n_epochs": len(t), "baseline": t.max()-t.min(),
                                 "p_seed": P})
                except Exception as ex:
                    rows.append({"model": model, "value": v, "real": i,
                                 "dlnz_corr": None, "error": str(ex)[:160],
                                 "n_epochs": len(t), "baseline": t.max()-t.min(), "p_seed": P})
                nfits += 1
                # Flush every realization so a restart loses at most one fit.
                pd.DataFrame(rows).to_parquet(ck)
    pd.DataFrame(rows).to_parquet(ck)
    elapsed = time.time()-t_start
    return name, "done", (nfits, elapsed, len(t), float(t.max()-t.min()))


def main():
    log("GATE1 FINAL GRID START nreal=%d nlive=%d workers=%d" % (NREAL, NLIVE, NWORKERS))
    ml = os.path.join(ROOT, "data", "raw", "asassn_ml")
    files = [f for f in os.listdir(ml) if f.lower().endswith(".csv")] if os.path.isdir(ml) else []
    log("ML CSVs present: %d %s" % (len(files), files if files else "pending manual placement"))
    results = {}
    with ProcessPoolExecutor(max_workers=NWORKERS) as ex:
        futs = {ex.submit(worker, item): item[0] for item in TARGETS.items()}
        for fut in as_completed(futs):
            name = futs[fut]
            try:
                r = fut.result()
                results[name] = r
                log("TARGET %s status=%s detail=%s" % (name, r[1], r[2]))
            except Exception as ex:
                results[name] = ("error", str(ex)[:200])
                log("TARGET %s ERROR %s" % (name, str(ex)[:200]))
    with open(os.path.join(OUT, "gate1_final_summary.json"), "w") as f:
        json.dump(results, f, indent=2, default=str)
    log("GATE1 FINAL GRID COMPLETE")


if __name__ == "__main__":
    main()

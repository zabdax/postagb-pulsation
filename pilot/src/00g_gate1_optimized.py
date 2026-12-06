#!/usr/bin/env python3
"""Gate 1 FINAL optimized: task-level parallelism, bounded epochs, exact dynesty + Occam.

- 6,000 independent tasks (8 targets x 15 grid values x 50 realizations)
- each task writes its own checkpoint Parquet -> restart-safe, zero recomputation
- light curves binned to <=MAXEPOCH epochs preserving baseline and window
- M2/M1/M3 use exact dynesty (GLS-seeded +/-3%, nlive=200, rslice) + exact Occam volume
- EP uses direct random-walk drift floors (no evidence fit)
"""
import os, sys, json, time, warnings, importlib.util
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
OUT = os.path.join(ROOT, "results", "run0_pilot")
CKPT = os.path.join(OUT, "task_checkpoints")
LOG = os.path.join(OUT, "gate1_optimized_progress.log")
os.makedirs(CKPT, exist_ok=True)

NREAL = int(os.environ.get("GRID_NREAL", "50"))
NLIVE = int(os.environ.get("GRID_NLIVE", "200"))
NWORKERS = int(os.environ.get("GRID_WORKERS", "8"))
MAXEPOCH = int(os.environ.get("GRID_MAXEPOCH", "2000"))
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
GRID = {"M2": [5, 15, 50, 200], "M1": [0.3, 0.5, 0.8],
        "M3": [-0.2, -0.5, -1.5],
        "EP": [0.002, 0.005, 0.0136, 0.020, 0.050]}
DATA = {}


def log(msg):
    line = time.strftime("[%Y-%m-%d %H:%M:%S] ") + str(msg)
    print(line, flush=True)
    with open(LOG, "a") as f:
        f.write(line + "\n")


def mod(n):
    sp = importlib.util.spec_from_file_location(n[:-3], os.path.join(ROOT, "src", n))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    return m


def bin_epochs(t, y, e, b, maxn):
    """Bin to <=maxn epochs in time, preserving baseline and band tags."""
    if len(t) <= maxn:
        return t, y, e, b
    edges = np.linspace(t.min(), t.max(), maxn + 1)
    idx = np.clip(np.searchsorted(edges, t, side="right") - 1, 0, maxn - 1)
    tb, yb, eb, bb = [], [], [], []
    for k in range(maxn):
        m = idx == k
        if not m.any():
            continue
        w = 1.0/np.maximum(e[m], 1e-4)**2
        tb.append(np.average(t[m], weights=w))
        yb.append(np.average(y[m], weights=w))
        eb.append(1.0/np.sqrt(np.sum(w)))
        vals, cnt = np.unique(b[m], return_counts=True)
        bb.append(vals[np.argmax(cnt)])
    return np.asarray(tb), np.asarray(yb), np.asarray(eb), np.asarray(bb)


def fetch_all():
    smoke = mod("00b_gate1b_smoke.py")
    from ztf_utils import fetch_ztf_all_bands
    out = {}
    for name, info in TARGETS.items():
        try:
            if info["src"] == "hrivnak":
                st = smoke.load_hrivnak(name)
                t = np.concatenate([s[0] for s in st]); y = np.concatenate([s[1] for s in st])
                e = np.full(len(t), 0.015); b = np.concatenate([s[3] for s in st])
                t, y, e, b = smoke.clean(t, y, e, b)
            else:
                d = fetch_ztf_all_bands(info["ra"], info["dec"])
                t, y, e, b = smoke.clean(d["t"], d["y"], d["e"], d["band"])
            t, y, e, b = bin_epochs(t, y, e, b, MAXEPOCH)
            out[name] = (t, y, e, b)
            log("DATA %s N=%d baseline=%.0fd bands=%s" %
                (name, len(t), t.max()-t.min(), sorted(set(b))))
        except Exception as ex:
            log("DATA FAIL %s %s" % (name, str(ex)[:160]))
    return out


def init_worker(data):
    global DATA
    DATA = data


def task(arg):
    name, model, value, real = arg
    key = "%s__%s__%s__%03d" % (name, model, str(value).replace(".", "p").replace("-", "m"), real)
    ck = os.path.join(CKPT, key + ".parquet")
    if os.path.exists(ck):
        return key, "cached", 0.0
    if name not in DATA:
        return key, "no_data", 0.0
    t, y, e, b = DATA[name]
    if len(t) < 80:
        return key, "qc_fail", 0.0
    smoke = mod("00b_gate1b_smoke.py")
    unit = mod("00c_gate1c_unittest.py")
    t0 = time.time()
    b0 = sorted(set(b))[0]
    m = b == b0
    P = smoke.gls_period(t[m], y[m], TARGETS[name]["pref"])
    lo, hi = 0.75*P, 1.25*P
    bands = sorted(set(b))
    rng = np.random.default_rng(hash((name, model, value, real)) % (2**32))
    row = {"target": name, "model": model, "value": value, "real": real,
           "n_epochs": len(t), "baseline": float(t.max()-t.min()), "p_seed": float(P)}
    if model == "EP":
        eps = float(value)
        n = len(t)
        oc = np.cumsum(rng.normal(0, eps, n))
        coef = np.polyfit(np.linspace(0, 1, n), oc, 2)
        row["pdot_floor_dpyr"] = float(abs(2*coef[0])/P*365.25)
        row["dlnz_corr"] = None
    else:
        if model == "M2":
            Q = float(value); tau = Q*P/np.pi
            steps = rng.normal(0, np.sqrt(np.maximum(np.diff(t), 0.0)/tau))
            ph = np.concatenate([[rng.uniform(0, 2*np.pi)], np.cumsum(steps)])
            yi = 0.05*np.cos(2*np.pi*t/P + ph) + rng.normal(0, e)
        elif model == "M1":
            ar = float(value)
            yi = (0.05*np.cos(2*np.pi*t/P + rng.uniform(0, 2*np.pi)) +
                  0.05*ar*np.cos(2*np.pi*t/(1.05*P) + rng.uniform(0, 2*np.pi)) + rng.normal(0, e))
        else:
            pdot = float(value); f0 = 1.0/P; fd = -pdot*f0*f0; dt = t - t.mean()
            yi = 0.05*np.cos(2*np.pi*(f0*dt + 0.5*fd*dt**2) + rng.uniform(0, 2*np.pi)) + rng.normal(0, e)
        p1h, p2h = unit.find_two_periods(t, yi, e, lo, hi)
        a1, b1 = max(lo, 0.97*p1h), min(hi, 1.03*p1h)
        a2, b2 = max(lo, 0.97*p2h), min(hi, 1.03*p2h)
        if b2 <= a2:
            a2, b2 = max(lo, 0.95*p2h), min(hi, 1.05*p2h)
        W = hi - lo
        occ_m1 = np.log((b1-a1)/W) + np.log((b2-a2)/W)
        occ_m2 = np.log((b1-a1)/W)
        def prior_m(u):
            q = np.empty(3); q[0]=a1+(b1-a1)*u[0]; q[1]=a2+(b2-a2)*u[1]
            q[2]=np.log(1e-3)+(np.log(0.2)-np.log(1e-3))*u[2]; return q
        try:
            z1, ess1, nc1 = unit.dynesty_fit2(lambda p: smoke.loglike_M(p, t, yi, e, b, [p[0], p[1]], bands),
                                              prior_m, 3, dlogz=DLOGZ, nlive=NLIVE, maxcall=150000)
            z2, ess2, nc2 = unit.dynesty_fit2(lambda p: smoke.loglike_sho(p, t, yi, e, b, bands),
                                              smoke.prior_sho, 3, dlogz=DLOGZ, nlive=NLIVE, maxcall=150000)
            row.update({"dlnz_corr": float((z1+occ_m1)-(z2+occ_m2)),
                        "lnz_m1": float(z1+occ_m1), "lnz_m2": float(z2+occ_m2),
                        "ess1": float(ess1), "ess2": float(ess2),
                        "ncall1": nc1, "ncall2": nc2})
        except Exception as ex:
            row.update({"dlnz_corr": None, "error": str(ex)[:160]})
    pd.DataFrame([row]).to_parquet(ck)
    return key, "done", time.time()-t0


def main():
    log("GATE1 OPTIMIZED START nreal=%d nlive=%d workers=%d maxepoch=%d" %
        (NREAL, NLIVE, NWORKERS, MAXEPOCH))
    ml = os.path.join(ROOT, "data", "raw", "asassn_ml")
    files = [f for f in os.listdir(ml) if f.lower().endswith(".csv")] if os.path.isdir(ml) else []
    log("ML CSVs: %d %s" % (len(files), files if files else "pending manual placement"))
    data = fetch_all()
    tasks = [(name, model, value, i)
             for name in data for model, vals in GRID.items()
             for value in vals for i in range(NREAL)]
    existing = len(os.listdir(CKPT))
    todo = [t for t in tasks if not os.path.exists(os.path.join(
        CKPT, "%s__%s__%s__%03d.parquet" % (t[0], t[1], str(t[2]).replace(".", "p").replace("-", "m"), t[3])))]
    log("TASKS total=%d existing=%d todo=%d" % (len(tasks), existing, len(todo)))
    t0 = time.time(); done = 0
    with ProcessPoolExecutor(max_workers=NWORKERS, initializer=init_worker, initargs=(data,)) as ex:
        futs = [ex.submit(task, t) for t in todo]
        for fut in as_completed(futs):
            try:
                key, status, sec = fut.result()
                done += 1
                if status == "done" and done % 100 == 0:
                    log("PROGRESS %d/%d last=%s sec=%.1f elapsed=%.0fs" %
                        (done, len(todo), key, sec, time.time()-t0))
            except Exception as ex:
                log("TASK ERROR %s" % str(ex)[:160])
    log("GATE1 OPTIMIZED COMPLETE done=%d elapsed=%.0fs" % (done, time.time()-t0))


if __name__ == "__main__":
    main()

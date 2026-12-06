#!/usr/bin/env python3
"""Gate 1b smoke test: real photometry, clean likelihood, exact dynesty.

No full grid. Two Hrivnak anchors (VizieR V,Rc) + two faint targets (full ASAS-SN SP2 V,g fallback because IRSA ZTF-LC-API times out).
20 M1 + 20 M2 injections per star. Per-band offsets and linear amplitudes are analytically marginalized; dynesty samples only frequencies, SHO shape and per-band jitter.
"""
import os, sys, json, time, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "run0_pilot")
VIZ = os.path.join(ROOT, "data", "raw", "hrivnak_vizier", "table3.raw")
RAW = os.path.join(ROOT, "data", "raw", "asassn_sp2")
LOG = os.path.join(OUT, "gate1b_progress.log")
os.makedirs(OUT, exist_ok=True)

REF = {"IRAS22272+5435": 135.0, "IRAS07134+1005": 29.0,
       "IRAS19500-1709": 38.0, "IRAS22223+4327": 87.0,
       "IRAS05341+0852": 94.0}
PALL = {"IRAS22272+5435": 132.0, "IRAS22223+4327": 87.0}
SMOKE_ANCHORS = ["IRAS22223+4327", "IRAS22272+5435"]
SMOKE_FAINT = ["IRAS04296+3429", "IRAS20000+3239"]


def log(msg):
    line = time.strftime("[%Y-%m-%d %H:%M:%S] ") + str(msg)
    print(line, flush=True)
    with open(LOG, "a") as f:
        f.write(line + "\n")


def clean(t, y, e, band):
    m = np.isfinite(t) & np.isfinite(y) & np.isfinite(e)
    m &= (e > 0) & (e < 1.0)
    t, y, e, band = t[m], y[m], e[m], np.asarray(band)[m]
    order = np.argsort(t)
    t, y, e, band = t[order], y[order], e[order], band[order]
    keep = np.ones(len(t), bool)
    for i in range(1, len(t)):
        if t[i] - t[i-1] < 1e-4:
            keep[i] = False
    return t[keep], y[keep], e[keep], band[keep]


def load_hrivnak(name):
    import io
    lines = open(VIZ, encoding="utf-8", errors="ignore").read().splitlines()
    idx = next(i for i, l in enumerate(lines) if l.startswith("Name"))
    txt = "\n".join(lines[idx:])
    df = pd.read_csv(io.StringIO(txt), sep="\t")
    df = df.iloc[1:].reset_index(drop=True)   # drop units row
    df.columns = [c.strip() for c in df.columns]
    df = df[df["Name"].astype(str).str.strip() == name.replace("IRAS", "IRAS ")]
    out = []
    for hjd_col, mag_col, band in [("HJDV", "DelV", "V"), ("HJDRc", "DelRc", "Rc")]:
        t = pd.to_numeric(df[hjd_col], errors="coerce").values + 2400000.0
        y = pd.to_numeric(df[mag_col], errors="coerce").values
        e = np.full(len(t), 0.015)
        out.append(clean(t, y, e, np.full(len(t), band)))
    return out


def load_sp2(name):
    f = os.path.join(RAW, name + ".csv")
    d = pd.read_csv(f)
    good = str(d["quality"].iloc[0]) if len(d) else "?"
    return [clean(d["jd"].values.astype(float),
                  d["mag"].values.astype(float),
                  d["mag_err"].values.astype(float),
                  d["phot_filter"].astype(str).values)]


def gls_period(t, y, pref):
    from astropy.timeseries import LombScargle
    tr = np.polyval(np.polyfit(t, y, 1), t)
    yd = y - tr
    hi_p = 1.5*pref if pref else 300.
    lo_p = 0.67*pref if pref else 20.
    freq = np.linspace(1/hi_p, 1/lo_p, 20000)
    p = LombScargle(t, yd, 0.03).power(freq)
    return 1.0/freq[np.argmax(p)]


def design_matrix(t, band, freqs, bands):
    cols = []
    for f in freqs:
        cols.append(np.sin(2*np.pi*t/f))
        cols.append(np.cos(2*np.pi*t/f))
    for b in bands[1:]:
        cols.append((band == b).astype(float))
    return np.column_stack(cols)


def loglike_M(params, t, y, e, band, freqs, bands):
    """Analytic marginalization over linear amplitudes and band offsets."""
    jit = np.exp(params[-1])
    if not (1e-3 <= jit <= 0.2):
        return -np.inf
    ivar = 1.0/(e*e + jit*jit)          # 1-D vector of inverse variances
    X = design_matrix(t, band, freqs, bands)
    S = np.eye(X.shape[1])*100.0
    M = np.linalg.inv(S) + X.T @ (X * ivar[:, None])
    m = X.T @ (y*ivar)
    Sol = np.linalg.solve(M, m)
    yCy = np.sum(y*y*ivar) - m @ Sol
    sign, logdetM = np.linalg.slogdet(M)
    logdetS = np.sum(np.log(np.diag(S)))
    logdetC0 = np.sum(np.log(1.0/ivar))
    return -0.5*(yCy + logdetC0 + logdetM + logdetS + len(y)*np.log(2*np.pi))


def prior_M(u, lo, hi, nbands):
    q = np.empty(len(u))
    q[0] = lo + (hi-lo)*u[0]                      # P1
    q[1] = lo + (hi-lo)*u[1]                      # P2
    q[2] = np.log(1e-3) + (np.log(0.2)-np.log(1e-3))*u[2]  # jitter
    return q


def loglike_sho(params, t, y, e, band, bands):
    from celerite2 import GaussianProcess, terms
    lP, lk, lj = params
    if not (np.log(5.) < lP < np.log(300.)):
        return -np.inf
    if not (-5. < lk < np.log(2.)):
        return -np.inf
    jit = np.exp(lj)
    if not (1e-3 <= jit <= 0.2):
        return -np.inf
    P0, kappa = np.exp(lP), np.exp(lk)
    Q = 1.0/max(kappa, 1e-3)
    if Q < 0.51:
        return -np.inf
    kernel = terms.SHOTerm(sigma=np.std(y), rho=P0, Q=Q)
    diag = e*e + jit*jit
    gp = GaussianProcess(kernel, t, diag=diag)
    gp.compute(t, diag=diag)
    return gp.log_likelihood(y)


def prior_sho(u):
    q = np.empty(3)
    q[0] = np.log(5.) + (np.log(300.)-np.log(5.))*u[0]
    q[1] = -5. + (np.log(2.)+5.)*u[1]
    q[2] = np.log(1e-3) + (np.log(0.2)-np.log(1e-3))*u[2]
    return q


def dynesty_fit(loglike, prior, ndim, dlogz, maxcall=6000):
    from dynesty import NestedSampler
    s = NestedSampler(loglike, prior, ndim, nlive=20, bound="single")
    s.run_nested(dlogz=dlogz, maxcall=maxcall, print_progress=False)
    lnz = float(np.asarray(s.results.logz).flatten()[-1])
    nc = int(np.asarray(s.results.ncall).flatten()[0])
    return lnz, nc


def inject(t, e, model, rng, Pdom):
    if model == "M2":
        Q = float(rng.choice([5., 15., 50., 200.]))
        rho = Pdom
        tau = Q*Pdom/np.pi
        steps = rng.normal(0, np.sqrt(np.maximum(np.diff(t), 0.)/tau))
        ph = np.concatenate([[rng.uniform(0, 2*np.pi)], np.cumsum(steps)])
        y = 0.05*np.cos(2*np.pi*t/rho + ph)
    else:
        ar = float(rng.choice([0.3, 0.5, 0.8]))
        y = 0.05*np.cos(2*np.pi*t/Pdom + rng.uniform(0, 2*np.pi))
        y += 0.05*ar*np.cos(2*np.pi*t/(1.05*Pdom) + rng.uniform(0, 2*np.pi))
    return y + rng.normal(0, e)


def main():
    log("GATE1B SMOKE START")
    summary = {"note": "ZTF IRSA endpoint timed out; faint targets use full ASAS-SN SP2 fallback",
               "targets": {}, "injections": 20, "dlogz_inj": 0.5, "dlogz_real": 0.1}
    for name in SMOKE_ANCHORS + SMOKE_FAINT:
        t0 = time.time()
        streams = load_hrivnak(name) if name in SMOKE_ANCHORS else load_sp2(name)
        t = np.concatenate([s[0] for s in streams])
        y = np.concatenate([s[1] for s in streams])
        e = np.concatenate([s[2] for s in streams])
        band = np.concatenate([s[3] for s in streams])
        t, y, e, band = clean(t, y, e, band)   # global sort + duplicate merge across bands
        if name in SMOKE_ANCHORS:
            vs = streams[0]                      # V-band only, as in Paper IX Table 4
            Pdom = gls_period(vs[0], vs[1], REF[name])
            err = abs(Pdom-REF[name])/REF[name]
            err_all = abs(Pdom-PALL[name])/PALL[name] if name in PALL else None
        else:
            Pdom = gls_period(t, y, 100.)
            err = None
            err_all = None
        lo, hi = 0.75*Pdom, 1.25*Pdom
        bands = sorted(set(band))
        rng = np.random.default_rng(101)
        times, dln = [], []
        for model in ["M2", "M1"]:
            for i in range(20):
                yi = inject(t, e, model, rng, Pdom)
                t1 = time.time()
                try:
                    if model == "M1":
                        ll = lambda p: loglike_M(p, t, yi, e, band, [p[0], p[1]], bands)
                        prior = lambda u: prior_M(u, lo, hi, len(bands))
                        ndim = 3
                    else:
                        ll = lambda p: loglike_sho(p, t, yi, e, band, bands)
                        prior = prior_sho
                        ndim = 3
                    z1, nc1 = dynesty_fit(ll, prior, ndim, 0.5)
                    if model == "M1":
                        z2, nc2 = dynesty_fit(lambda p: loglike_sho(p, t, yi, e, band, bands),
                                              prior_sho, 3, 0.5)
                        d = z1-z2
                        times.append((time.time()-t1)/2)
                    else:
                        z2, nc2 = dynesty_fit(ll, prior, ndim, 0.5)
                        z1, nc1 = dynesty_fit(lambda p: loglike_M(p, t, yi, e, band,
                                              [p[0], p[1]], bands),
                                              lambda u: prior_M(u, lo, hi, len(bands)), 3, 0.5)
                        d = z1-z2
                        times.append((time.time()-t1)/2)
                    dln.append(float(d))
                except Exception as ex:
                    log("FIT FAIL %s %s %s" % (name, model, str(ex)[:120]))
        summary["targets"][name] = {
            "source": "hrivnak_vizier" if name in SMOKE_ANCHORS else "asassn_sp2_full",
            "n_epochs": int(len(t)), "bands": bands, "baseline_days": float(t.max()-t.min()),
            "Pdom": float(Pdom), "reference": REF.get(name),
            "gls_frac_error": float(err) if err is not None else None,
            "gls_frac_error_vs_Pall": float(err_all) if err_all is not None else None,
            "delta_lnz": dln, "mean_runtime_fit_sec": float(np.mean(times)) if times else None,
            "total_sec": float(time.time()-t0)}
        log("DONE %s epochs=%d P=%.2f err=%s fits=%d runtime=%.1f" %
            (name, len(t), Pdom, ("%.3f" % err) if err is not None else "NA", len(dln), time.time()-t0))
    with open(os.path.join(OUT, "gate1b_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    log("GATE1B SMOKE COMPLETE")


if __name__ == "__main__":
    main()

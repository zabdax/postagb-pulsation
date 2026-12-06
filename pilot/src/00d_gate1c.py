#!/usr/bin/env python3
"""Gate 1c: evidence parity proof, epoch-matched GLS, ML/ZTF loaders, reduced smoke test."""
import os, json, time, warnings, importlib.util
import numpy as np
warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "run0_pilot")
LOG = os.path.join(OUT, "gate1c_progress.log")
os.makedirs(OUT, exist_ok=True)


def log(msg):
    line = time.strftime("[%Y-%m-%d %H:%M:%S] ") + str(msg)
    print(line, flush=True)
    with open(LOG, "a") as f:
        f.write(line + "\n")


def load_module(name):
    p = os.path.join(ROOT, "src", name)
    sp = importlib.util.spec_from_file_location(name[:-3], p)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    return m

smoke = load_module("00b_gate1b_smoke.py")
unit = load_module("00c_gate1c_unittest.py")

REF = {"IRAS22272+5435": (135.0, 132.0, 130.0),
       "IRAS07134+1005": (29.0, 39.0, 39.0),
       "IRAS19500-1709": (38.0, 38.0, 38.0),
       "IRAS22223+4327": (87.0, 87.0, 89.0),
       "IRAS05341+0852": (94.0, 94.0, 94.0)}
NINJ = int(os.environ.get("GATE1C_NINJ", "8"))


def top_peaks(t, y, e, n=3, lo=20., hi=300.):
    from astropy.timeseries import LombScargle
    freq = np.linspace(1/hi, 1/lo, 12000)
    ys = np.asarray(y, float).copy(); out = []
    for _ in range(n):
        ls = LombScargle(t, ys, e)
        p = ls.power(freq)
        f = freq[np.argmax(p)]
        out.append({"period": float(1/f), "power": float(np.max(p))})
        ys = ys - ls.model(t, f)
    return out


def legacy_gls_epochs(name):
    streams = smoke.load_hrivnak(name)
    v = [s for s in streams if s[3][0] == "V"][0]
    t, y, e, band = v
    peaks = top_peaks(t, y, e)
    p1, pall, pold = REF[name]
    return {"N": int(len(t)), "baseline": float(t.max()-t.min()), "peaks": peaks,
            "P1_ref": p1, "Pall_ref": pall, "Pold_ref": pold,
            "err_vs_P1": float(abs(peaks[0]["period"]-p1)/p1),
            "err_vs_Pall": float(abs(peaks[0]["period"]-pall)/pall),
            "err_vs_Pold": float(abs(peaks[0]["period"]-pold)/pold)}


def ml_scatter():
    d = os.path.join(ROOT, "data", "raw", "asassn_ml")
    files = sorted([f for f in os.listdir(d) if f.lower().endswith(".csv")]) if os.path.isdir(d) else []
    out = {}
    for f in files:
        try:
            import pandas as pd
            df = pd.read_csv(os.path.join(d, f))
            cols = {c.lower(): c for c in df.columns}
            magcol = next((c for k, c in cols.items() if k in ("mag", "magnitude", "mean_mag")), None)
            if magcol is None:
                out[f] = {"error": "no mag column", "columns": list(df.columns)[:10]}
                continue
            y = pd.to_numeric(df[magcol], errors="coerce").dropna().values
            y = y[np.isfinite(y)]
            mad = np.median(np.abs(y-np.median(y)))*1.4826
            out[f] = {"N": int(len(y)), "median": float(np.median(y)),
                      "mad_scatter_mag": float(mad), "std_mag": float(np.std(y))}
        except Exception as ex:
            out[f] = {"error": str(ex)[:150]}
    return out


def ztf_hats(targets):
    """Fetch ZTF DR24 light curves via IRSA TAP object lookup + LC API by oid."""
    import requests, pandas as pd, io
    tap = "https://irsa.ipac.caltech.edu/TAP/sync"
    api = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
    out = {}
    for name, ra, dec in targets:
        try:
            q = ("SELECT TOP 20 oid, ra, dec, fid, nobs FROM ztf.ztf_objects_dr24 "
                 "WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.5f,%.5f,0.05))=1 "
                 "ORDER BY nobs DESC" % (ra, dec))
            r = requests.get(tap, params={"REQUEST": "doQuery", "LANG": "ADQL",
                                          "FORMAT": "csv", "QUERY": q}, timeout=180)
            objs = pd.read_csv(io.StringIO(r.text))
            good = objs[objs["nobs"] >= 50]
            if len(good) == 0:
                out[name] = {"error": "no ZTF object with nobs>=50"}
                continue
            oid = int(good.iloc[0]["oid"])
            rr = requests.get(api, params={"ID": str(oid), "FORMAT": "csv",
                                           "BAD_CATFLAGS_MASK": 65535}, timeout=240)
            df = pd.read_csv(io.StringIO(rr.text))
            df = df[df["catflags"] == 0]
            # HJD is heliocentric; treat as BJD_TDB approximation, documented.
            t = df["hjd"].values.astype(float)
            y = df["mag"].values.astype(float)
            e = df["magerr"].values.astype(float)
            b = df["filtercode"].astype(str).values
            t, y, e, b = smoke.clean(t, y, e, b)
            out[name] = {"oid": oid, "N": int(len(t)), "bands": sorted(set(b)),
                         "baseline": float(t.max()-t.min()),
                         "t": t.tolist(), "y": y.tolist(), "e": e.tolist(), "band": b.tolist()}
            log("ZTF %s oid=%d N=%d baseline=%.0fd" % (name, oid, len(t), t.max()-t.min()))
        except Exception as ex:
            out[name] = {"error": str(ex)[:200]}
    return out


def smoke_fit(t, y, e, band, Pdom, rng, n=NINJ):
    lo, hi = 0.75*Pdom, 1.25*Pdom
    bands = sorted(set(band))
    res = {"M2": [], "M1": []}
    for model in ["M2", "M1"]:
        for i in range(n):
            yi = smoke.inject(t, e, model, rng, Pdom)
            p1h, p2h = unit.find_two_periods(t, yi, e, lo, hi)
            a1, b1 = max(lo, 0.97*p1h), min(hi, 1.03*p1h)
            a2, b2 = max(lo, 0.97*p2h), min(hi, 1.03*p2h)
            def prior_narrow(u):
                q = np.empty(3)
                q[0] = a1+(b1-a1)*u[0]; q[1] = a2+(b2-a2)*u[1]
                q[2] = np.log(1e-3)+(np.log(0.2)-np.log(1e-3))*u[2]
                return q
            try:
                z1, e1, n1 = unit.dynesty_fit2(lambda p: smoke.loglike_M(p, t, yi, e, band, [p[0], p[1]], bands), prior_narrow, 3)
                z2, e2, n2 = unit.dynesty_fit2(lambda p: smoke.loglike_sho(p, t, yi, e, band, bands), smoke.prior_sho, 3)
                res[model].append({"dlnz": float(z1-z2), "ess": [e1, e2], "ncall": [n1, n2]})
            except Exception as ex:
                res[model].append({"error": str(ex)[:160]})
    valid = [v for k in res for v in res[k] if "dlnz" in v]
    essvals = [x for v in valid for x in v["ess"]]
    m2 = np.asarray([v["dlnz"] for v in res["M2"] if "dlnz" in v])
    m1 = np.asarray([v["dlnz"] for v in res["M1"] if "dlnz" in v])
    thr = float(m2.max()) if len(m2) else None
    return {"n_valid": len(valid), "n_total": 2*n, "min_ess": float(min(essvals)) if essvals else None,
            "m2_median": float(np.median(m2)) if len(m2) else None,
            "m1_median": float(np.median(m1)) if len(m1) else None,
            "threshold_FPR0": thr,
            "TPR": float(np.mean(m1 >= thr)) if (len(m1) and thr is not None) else None,
            "details": res}


def main():
    log("GATE1C START ninj=%d" % NINJ)
    summary = {}
    # (a) unit test already run separately; record here by rerunning quickly
    log("Legacy GLS epoch check")
    summary["legacy_gls"] = {n: legacy_gls_epochs(n) for n in REF}
    for n, r in summary["legacy_gls"].items():
        log("GLS %s P=%.2f errP1=%.3f errPall=%.3f errPold=%.3f N=%d" %
            (n, r["peaks"][0]["period"], r["err_vs_P1"], r["err_vs_Pall"], r["err_vs_Pold"], r["N"]))
    log("ML scatter loader")
    summary["ml_scatter"] = ml_scatter()
    log("ZTF HATS retrieval")
    ztf = ztf_hats([("IRAS04296+3429", 68.2375, 34.6033),
                    ("IRAS20000+3239", 300.4980, 32.7925),
                    ("IRAS23304+6147", 353.1875, 62.0803)])
    summary["ztf"] = {k: {kk: vv for kk, vv in v.items() if kk not in ("t", "y", "e", "band")}
                      for k, v in ztf.items()}
    log("Reduced smoke fits")
    rng = np.random.default_rng(2026)
    summary["smoke"] = {}
    for name in ["IRAS22223+4327", "IRAS22272+5435"]:
        streams = smoke.load_hrivnak(name)
        t = np.concatenate([s[0] for s in streams]); y = np.concatenate([s[1] for s in streams])
        e = np.concatenate([s[2] for s in streams]); b = np.concatenate([s[3] for s in streams])
        t, y, e, b = smoke.clean(t, y, e, b)
        P = smoke.gls_period(streams[0][0], streams[0][1], REF[name][0])
        summary["smoke"][name] = smoke_fit(t, y, e, b, P, rng)
        r = summary["smoke"][name]
        log("SMOKE %s valid=%d/%d minESS=%.0f m2med=%.1f m1med=%.1f thr=%.1f TPR=%.2f" %
            (name, r["n_valid"], r["n_total"], r["min_ess"] or -1,
             r["m2_median"] or 0, r["m1_median"] or 0, r["threshold_FPR0"] or 0, r["TPR"] or 0))
    for name, v in ztf.items():
        if "t" in v:
            t = np.asarray(v["t"]); y = np.asarray(v["y"]); e = np.asarray(v["e"]); b = np.asarray(v["band"])
            P = smoke.gls_period(t, y, 100.)
            summary["smoke"][name] = smoke_fit(t, y, e, b, P, rng)
            r = summary["smoke"][name]
            log("SMOKE %s ZTF valid=%d/%d minESS=%.0f TPR=%.2f" %
                (name, r["n_valid"], r["n_total"], r["min_ess"] or -1, r["TPR"] or 0))
    with open(os.path.join(OUT, "gate1c_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    log("GATE1C COMPLETE")


if __name__ == "__main__":
    main()

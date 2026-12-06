#!/usr/bin/env python3
"""Gate 1c reduced smoke fits (resume after restart)."""
import os, json, time, warnings, importlib.util
import numpy as np
warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "run0_pilot")
LOG = os.path.join(OUT, "gate1c_fits_progress.log")
NINJ = int(os.environ.get("GATE1C_NINJ", "5"))


def log(msg):
    line = time.strftime("[%Y-%m-%d %H:%M:%S] ") + str(msg)
    print(line, flush=True)
    with open(LOG, "a") as f:
        f.write(line + "\n")


def load(name):
    sp = importlib.util.spec_from_file_location(name[:-3], os.path.join(ROOT, "src", name))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    return m

smoke = load("00b_gate1b_smoke.py")
unit = load("00c_gate1c_unittest.py")
gate1c = load("00d_gate1c.py")


def main():
    log("GATE1C FITS START ninj=%d" % NINJ)
    rng = np.random.default_rng(2026)
    summary = {}
    for name in ["IRAS22223+4327", "IRAS22272+5435"]:
        streams = smoke.load_hrivnak(name)
        t = np.concatenate([s[0] for s in streams]); y = np.concatenate([s[1] for s in streams])
        e = np.concatenate([s[2] for s in streams]); b = np.concatenate([s[3] for s in streams])
        t, y, e, b = smoke.clean(t, y, e, b)
        P = smoke.gls_period(streams[0][0], streams[0][1], gate1c.REF[name][0])
        summary[name] = gate1c.smoke_fit(t, y, e, b, P, rng, NINJ)
        r = summary[name]
        log("SMOKE %s valid=%d/%d minESS=%s m2med=%.1f m1med=%.1f thr=%.1f TPR=%s" %
            (name, r["n_valid"], r["n_total"], r["min_ess"], r["m2_median"] or 0,
             r["m1_median"] or 0, r["threshold_FPR0"] or 0, r["TPR"]))
    # ZTF targets: re-fetch via same TAP+API path
    ztf = gate1c.ztf_hats([("IRAS04296+3429", 68.2375, 34.6033),
                           ("IRAS20000+3239", 300.4980, 32.7925)])
    summary["ztf_meta"] = {k: {kk: vv for kk, vv in v.items() if kk not in ("t", "y", "e", "band")}
                           for k, v in ztf.items()}
    for name, v in ztf.items():
        if "t" in v:
            t = np.asarray(v["t"]); y = np.asarray(v["y"]); e = np.asarray(v["e"]); b = np.asarray(v["band"])
            P = smoke.gls_period(t, y, 100.)
            summary[name] = gate1c.smoke_fit(t, y, e, b, P, rng, NINJ)
            r = summary[name]
            log("SMOKE %s ZTF valid=%d/%d minESS=%s TPR=%s" %
                (name, r["n_valid"], r["n_total"], r["min_ess"], r["TPR"]))
    with open(os.path.join(OUT, "gate1c_fits_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    log("GATE1C FITS COMPLETE")


if __name__ == "__main__":
    main()

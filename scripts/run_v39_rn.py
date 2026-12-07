"""v3.9 red-noise-residual audit.

Real: M1_RN and M2_RN for all 12 cool stars on the locked light curves and GLS seed windows,
compared with the locked M1, M2 and M4 evidences.
Calib: exact-cadence injections (IRAS 07134+1005, IRAS 22223+4327; top two bands) of
  coh_rn   coherent doublet (0.08 + 0.04 mag) + Matern-3/2 red noise (0.04 mag)
  sho_q2   SHO Q=2 (0.08 mag)
  sho_q5   SHO Q=5 (0.08 mag)
  sho_rn   SHO Q=2 (0.08 mag) + Matern-3/2 red noise (0.04 mag)
each fit with M1, M1_RN, M2, M2_RN (windows centered on the injected periods, as in v3.7/v3.8).

  python scripts/run_v39_rn.py --part real|calib --shard-idx K --num-shards N --workers 4
  python scripts/run_v39_rn.py --assemble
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
import v39_rn_models as R  # noqa: E402

P37, CFG, COOL = R.P37, R.CFG, R38.COOL
OUT = R.V.ROOT / "results" / "validation_v39_rn"
CK_REAL, CK_CAL = OUT / "ckpt_real", OUT / "ckpt_calib"
MAXCALL_INJ = 1_000_000
CADENCES = ("IRAS07134+1005", "IRAS22223+4327")
KINDS = ("coh_rn", "sho_q2", "sho_q5", "sho_rn")
N_REP, BLOCK = 10, 2


def _save(p, o):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(o, indent=2, default=R38._json_default), encoding="utf-8")


def real_tasks():
    out = []
    for i, c in enumerate(COOL.index):
        cost = float(COOL.loc[c, "n_obs"]) * (1 + int(COOL.loc[c, "n_bands"]))
        out.append((f"M1RN__{c}", "M1RN", c, CFG["seed"] + 13000 + i * 11, cost))
        out.append((f"M2RN__{c}", "M2RN", c, CFG["seed"] + 13500 + i * 11, cost * 1.3))
    return out


def run_real(task):
    tid, kind, canon, seed, _ = task
    ck = CK_REAL / f"{tid}.json"
    if ck.exists():
        return json.loads(ck.read_text(encoding="utf-8"))
    t0 = time.time()
    row, lc, seeds = R38.locked_lc_and_seeds(canon)
    rng = np.random.default_rng(seed)
    fit = R.fit_m1rn if kind == "M1RN" else R.fit_m2rn
    r = fit(lc, seeds, CFG["nlive_real"], CFG["dlogz_real"], CFG["maxcall_real"], rng)
    out = {"task": tid, "kind": kind, "canon": canon, "target": str(row["target"]),
           "p1_seed": float(seeds["p1"]), "p2_seed": float(seeds["p2"]), "elapsed_s": time.time() - t0}
    out.update({f"{kind}_{k}": v for k, v in r.items()})
    _save(ck, out)
    print(f"  [DONE] {tid} ({out['elapsed_s']:.0f}s)", flush=True)
    return out


def calib_tasks():
    out = []
    for ci, w in enumerate(CADENCES):
        for ki, k in enumerate(KINDS):
            for b in range(N_REP // BLOCK):
                out.append((f"{w}__{k}__{b}", w, k, b * BLOCK, CFG["seed"] + 14000 + ci * 1000 + ki * 100 + b * 7))
    return out


def run_calib(task):
    tid, w, kind, off, seed = task
    ck = CK_CAL / f"{tid}.json"
    if ck.exists():
        return json.loads(ck.read_text(encoding="utf-8"))
    t0 = time.time()
    lc0 = R38.window_lc(w)
    rng = np.random.default_rng(seed)
    t, err, b_idx, nb = lc0["t"], lc0["err"], lc0["b_idx"], lc0["n_bands"]
    s_true = np.ones(nb)
    s_true[1:] = 0.78
    s_vec = s_true[b_idx]
    dt = t - 0.5 * (t.min() + t.max())
    diag = (err ** 2 + 0.015 ** 2) / s_vec ** 2
    p1, p2 = 85.0, 89.25
    seeds = {"p1": p1, "p2": p2, "amp1": 0.08, "amp2": 0.04, "ratio": p2 / p1}
    nl, dz = CFG["nlive_inj"], CFG["dlogz_inj"]
    rows = []
    for i in range(off, off + BLOCK):
        rho_rn = float(math.exp(rng.uniform(math.log(30.0), math.log(300.0))))
        if kind == "coh_rn":
            k = terms.Matern32Term(sigma=0.04, rho=rho_rn)
            ph1, ph2 = rng.uniform(0, 2 * np.pi, 2)
            det = 0.08 * np.cos(2 * np.pi * dt / p1 + ph1) + 0.04 * np.cos(2 * np.pi * dt / p2 + ph2)
        else:
            q = 5.0 if kind == "sho_q5" else 2.0
            k = terms.SHOTerm(sigma=0.08, rho=p1, Q=q)
            if kind == "sho_rn":
                k = k + terms.Matern32Term(sigma=0.04, rho=rho_rn)
            det = 0.0
        gp = celerite2.GaussianProcess(k, mean=0.0)
        gp.compute(t, diag=diag)
        y = s_vec * (det + P37.draw_gp_sample(gp, len(t), rng))
        lc = dict(lc0, y=y)
        res = {
            "M1": P37.fit_linear_or_chirp_model(lc, seeds, "M1", nl, dz, rng, maxcall=MAXCALL_INJ),
            "M1RN": R.fit_m1rn(lc, seeds, nl, dz, MAXCALL_INJ, rng),
            "M2": P37.fit_gp_model(lc, seeds, "M2", False, nl, dz, rng, maxcall=MAXCALL_INJ),
            "M2RN": R.fit_m2rn(lc, seeds, nl, dz, MAXCALL_INJ, rng),
        }
        row = {"cadence": w, "kind": kind, "rep": i, "rho_rn_true": rho_rn if kind in ("coh_rn", "sho_rn") else np.nan,
               "min_ess": float(min(v["ess"] for v in res.values())),
               "hit_maxcall": bool(any(v["hit_maxcall"] for v in res.values())),
               "Q50_M2": res["M2"]["Q_50"], "Q50_M2RN": res["M2RN"]["Q_50"]}
        row.update({f"lnz_{m}": float(v["lnz"]) for m, v in res.items()})
        rows.append(row)
    obj = {"elapsed_s": time.time() - t0, "rows": rows}
    _save(ck, obj)
    print(f"  [DONE] {tid} ({obj['elapsed_s']:.0f}s)", flush=True)
    return obj


def assemble():
    real = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(CK_REAL.glob("*.json"))]
    by = {}
    for r in real:
        by.setdefault(r["canon"], {"canon": r["canon"], "target": r["target"]}).update(
            {k: v for k, v in r.items() if k.startswith(("M1RN_", "M2RN_"))})
    df = pd.DataFrame(list(by.values())).set_index("canon")
    for c in ("lnz_M1", "lnz_M2", "lnz_M4"):
        df[c] = COOL.loc[df.index, c]
    df["dlnz_M1RN_M2"] = df["M1RN_lnz"] - df["lnz_M2"]
    df["dlnz_M1RN_M2RN"] = df["M1RN_lnz"] - df["M2RN_lnz"]
    df["dlnz_M1RN_M1"] = df["M1RN_lnz"] - df["lnz_M1"]
    df["dlnz_M2RN_M2"] = df["M2RN_lnz"] - df["lnz_M2"]
    df["dlnz_M2RN_M4"] = df["M2RN_lnz"] - df["lnz_M4"]
    df["best_coherent_vs_best_osc"] = df["M1RN_lnz"] - df[["lnz_M2", "M2RN_lnz"]].max(axis=1)
    df.sort_values("dlnz_M1RN_M2").to_csv(OUT / "rn_real12.csv")
    rows = [r for p in sorted(CK_CAL.glob("*.json")) for r in json.loads(p.read_text(encoding="utf-8"))["rows"]]
    if rows:
        c = pd.DataFrame(rows)
        c["coh_vs_osc"] = c["lnz_M1RN"] - c[["lnz_M2", "lnz_M2RN"]].max(axis=1)
        c["M1_vs_M2"] = c["lnz_M1"] - c["lnz_M2"]
        c.to_csv(OUT / "rn_calib.csv", index=False)
        s = c.groupby("kind").agg(n=("coh_vs_osc", "size"),
                                  coh_pref=("coh_vs_osc", lambda x: int((x >= 5).sum())),
                                  osc_pref=("coh_vs_osc", lambda x: int((x <= -5).sum())),
                                  med_coh_vs_osc=("coh_vs_osc", "median"),
                                  M1_false_osc=("M1_vs_M2", lambda x: int((x <= -5).sum())),
                                  med_M1_vs_M2=("M1_vs_M2", "median"),
                                  min_ess=("min_ess", "min"), n_maxcall=("hit_maxcall", "sum"))
        s.to_csv(OUT / "rn_calib_summary.csv")
        print(s.to_string())
    print(df[["target", "dlnz_M1RN_M2", "dlnz_M1RN_M2RN", "dlnz_M2RN_M2", "dlnz_M2RN_M4"]].round(1).to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["real", "calib"])
    ap.add_argument("--shard-idx", type=int, default=0)
    ap.add_argument("--num-shards", type=int, default=1)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--assemble", action="store_true")
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    if a.assemble:
        return assemble()
    if a.part == "real":
        tasks, fn = R38.lpt_shard(real_tasks(), lambda x: x[4], a.shard_idx, a.num_shards), run_real
    else:
        cw = {"IRAS07134+1005": 1.0, "IRAS22223+4327": 2.0}
        tasks, fn = R38.lpt_shard(calib_tasks(), lambda x: cw[x[1]], a.shard_idx, a.num_shards), run_calib
    if a.only:
        tasks = [x for x in (real_tasks() if a.part == "real" else calib_tasks()) if x[0] in a.only]
    print(f"[v39 {a.part}] shard {a.shard_idx}/{a.num_shards}: {[x[0] for x in tasks]}", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for f in as_completed([ex.submit(fn, x) for x in tasks]):
            f.result()
    print(f"[v39 {a.part} shard {a.shard_idx} DONE] {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Recompute all verified numerical values and summary CSV tables from frozen
pipeline and validation outputs only (no model refits, no manuscript dependencies).

Inputs (read-only):
  results/v37/                     locked v3.7 deliverable (Actions run 47267449760)
  results/validation_v37_stress/   v3.7 stress audit       (Actions run 47367107582)
  results/validation_v38_final/    v3.8 final audit        (Actions run V38_RUN)

Outputs (written to results/summary_tables/):
  table1_sample.csv .. table4_tess.csv
  tableA1_period_window.csv .. tableA3_alt_models.csv
  classification_v38.csv
  summary_values_v38.json
  README.md
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta, chi2, norm

ROOT = Path(__file__).resolve().parents[1]
DELIV = ROOT / "results" / "v37"
STRESS = ROOT / "results" / "validation_v37_stress"
V38 = ROOT / "results" / "validation_v38_final"
OUT = ROOT / "results" / "summary_tables"
V39 = ROOT / "results" / "validation_v39_rn"
SPEC_TEFF = ROOT / "data" / "literature" / "spec_teff_hrivnak2022.csv"
# The frozen v3.7 catalog mangled BPS CS 22946-0005 (RA 01:16:52.9, Dec -22:12:09) into an
# invalid IRAS designation; the summary tables report the correct name.
DESIGNATION_FIX = {"IRAS 2946-0005": "BPS CS 22946-0005"}

V37_RUN = "47267449760"
STRESS_RUN = "47367107582"
V38_RUN = (
    (V38 / "ACTIONS_RUN_ID").read_text(encoding="utf-8").strip()
    if (V38 / "ACTIONS_RUN_ID").exists()
    else "unknown"
)
V39_RUN = (
    (V39 / "ACTIONS_RUN_ID").read_text(encoding="utf-8").strip()
    if (V39 / "ACTIONS_RUN_ID").exists()
    else "unknown"
)

DECISIVE = 5.0
OSC6 = [
    "AFGL2688",
    "IRAS04296+3429",
    "IRAS19500-1709",
    "IRAS22223+4327",
    "IRAS22272+5435",
    "IRAS23304+6147",
]
TIER_ORDER = [
    "osc_robust",
    "osc_kernel_sensitive",
    "osc_ambiguous",
    "inconclusive_M1H",
    "coherent_M1H",
    "border",
    "aperiodic",
]

DIGITS = dict(
    zip(
        "0123456789",
        ["Zero", "One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine"],
    )
)

# LF line endings and 12 significant figures keep CSVs byte-identical across platforms/pandas.
CSV_OPTS = {"index": False, "lineterminator": "\n", "float_format": "%.12g"}


def canon_key(s: str) -> str:
    v = re.sub(r"[\s_]+", "", str(s).strip()).upper()
    if v and v[0].isdigit() and ("+" in v or "-" in v):
        v = "IRAS" + v
    return v


def star_key(canon: str) -> str:
    m = re.match(r"([A-Z]+)(Z?)(\d+)", canon)
    prefix, z, digits = m.group(1), m.group(2), m.group(3)
    if prefix.endswith("Z") and not z:
        prefix, z = prefix[:-1], "Z"
    return prefix.capitalize() + z + "".join(DIGITS[c] for c in digits[:5])


def pretty(name: str) -> str:
    s = str(name).strip().replace("_", " ")
    s = re.sub(r"^IRAS([0-9Z])", r"IRAS \1", s, flags=re.I)
    s = re.sub(r"^AFGL([0-9])", r"AFGL \1", s, flags=re.I)
    return s


def cp(k: int, n: int) -> tuple[float, float]:
    """Exact two-sided 95% Clopper-Pearson interval."""
    lo = 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k))
    return lo, hi


def cp_one_sided_upper(k: int, n: int) -> float:
    return 1.0 if k == n else float(beta.ppf(0.95, k + 1, n - k))


def cp_one_sided_lower(k: int, n: int) -> float:
    return 0.0 if k == 0 else float(beta.ppf(0.05, k, n - k + 1))


def pct(x: float, n: int = 1) -> str:
    return f"{100.0 * x:.{n}f}"


def fmt(x: float, n: int, sign: bool = False) -> str:
    return f"{float(x):{'+' if sign else ''}.{n}f}"


def load_v37() -> dict:
    r = DELIV / "results"
    c = DELIV / "prepared"
    full = json.loads((r / "cool_sample_full.json").read_text(encoding="utf-8"))
    lcs = {p.stem: pd.read_parquet(p) for p in sorted((c / "cool_lcs").glob("*.parquet"))}
    return {
        "cool": pd.read_csv(r / "cool_sample_results.csv"),
        "full": pd.DataFrame(full),
        "lcs": lcs,
        "inj": pd.read_csv(r / "injection_calibration.csv"),
        "rob": pd.read_csv(r / "robustness_summary.csv"),
        "ep": pd.read_csv(r / "ep_floors_summary.csv"),
        "tess": pd.read_csv(r / "tess_hot_census.csv"),
        "cat": pd.read_csv(c / "master_catalog_enriched.csv"),
    }


def load_stress() -> dict:
    return {
        "pdot": pd.read_csv(STRESS / "profile_pdot_constant_check.csv"),
        "win": pd.read_csv(STRESS / "period_window_audit.csv"),
        "calib": pd.read_csv(STRESS / "expanded_calibration.csv"),
        "calsum": pd.read_csv(STRESS / "expanded_calibration_summary.csv"),
        "alt": pd.read_csv(STRESS / "alt_models_osc6.csv"),
        "corr": pd.read_csv(STRESS / "correlations_v37.csv"),
        "eq1": json.loads((STRESS / "audit1_eq1_errors.json").read_text(encoding="utf-8")),
        "eq2": json.loads((STRESS / "audit1_eq2_errors.json").read_text(encoding="utf-8")),
    }


def load_v38() -> dict:
    return {
        "m1h": pd.read_csv(V38 / "m1h_all12.csv"),
        "two": pd.read_csv(V38 / "m4_2ou_osc6.csv"),
        "ung": pd.read_csv(V38 / "unguided_all12.csv"),
        "cal": pd.read_csv(V38 / "expanded_calib_v38.csv"),
        "calsum": pd.read_csv(V38 / "expanded_calib_v38_summary.csv"),
        "dense": json.loads((V38 / "pytest_v38_dense_errors.json").read_text(encoding="utf-8")),
        "clean": json.loads((V38 / "cleanroom_refit_AFGL2688.json").read_text(encoding="utf-8")),
    }


def audit_locked_input_completeness(d: dict) -> bool:
    cool_names = set(d["cool"]["canon"].astype(str))
    full_names = set(d["full"]["canon"].astype(str))
    lcs_names = set(d["lcs"])
    return len(d["full"]) == len(d["cool"]) == 12 and full_names == cool_names and lcs_names == cool_names


def apply_dense_pdot(d: dict, s: dict) -> dict:
    cool = d["cool"].copy()
    dense = s["pdot"].set_index("canon")
    cool["pdot_ul95_grid121"] = cool["pdot_ul95_dpyr"]
    grid = cool["canon"].map(dense["grid_ul95_v37"])
    assert np.allclose(grid, cool["pdot_ul95_grid121"], atol=1e-12, rtol=0)
    cool["pdot_ul95_dpyr"] = cool["canon"].map(dense["dense_ul95_exact"]).astype(float)
    cool["pdot_lo95_dense"] = cool["canon"].map(dense["dense_lo_v37"]).astype(float)
    cool["pdot_hi95_dense"] = cool["canon"].map(dense["dense_hi_v37"]).astype(float)
    cool["pdot_mle_dpyr"] = cool["canon"].map(dense["pdot_mle_dpyr"]).astype(float)
    assert cool["pdot_ul95_dpyr"].notna().all()
    out = dict(d)
    out["cool"] = cool
    return out


def compute_core_values(d: dict) -> dict:
    """Compute the 87 core v3.7 summary quantities (parsed by scripts/make_numbers_ledger.py)."""
    c, inj, rob, ep, tess, cat = (d[k] for k in ("cool", "inj", "rob", "ep", "tess", "cat"))
    m2 = c["oscillatory_vs_M4"].astype(bool).to_numpy()
    res = c["resolved_Q"].astype(bool).to_numpy()
    m2inj = inj[inj.truth == "M2"]
    crit = max(5.0, float(np.percentile(m2inj.dlnz, 99.0)))
    base = rob[rob.variant == "linear"].set_index("target").dlnz_M1_M2
    flips = sum(
        1
        for _, r in rob.iterrows()
        if r.variant != "linear" and np.sign(r.dlnz_M1_M2) != np.sign(base.get(r.target, np.nan))
    )
    non_m4 = (c["sed_class"] == "shell") & (c["canon"] != "IRAS20000+3239")
    ep_by_canon = ep.copy()
    ep_by_canon["canon"] = ep_by_canon["target"].map(canon_key)
    ep_mid = ep_by_canon.loc[ep_by_canon.canon.isin(c.loc[non_m4, "canon"]), "ep_0.0136"]
    bd = tess[tess.target.str.contains("2491")].iloc[0]

    vals = {
        "NCatalogTotal": len(cat),
        "NKluskaDisc": int((cat.sed_class == "disc").sum()),
        "NCoolTargets": len(c),
        "NCoolShell": int((c.sed_class == "shell").sum()),
        "NCoolRUWEExclude": int((c.ruwe_tier == "Exclude_L").sum()),
        "NCoolRUWEClean": int((c.ruwe_tier != "Exclude_L").sum()),
        "NCloseDoublets": int(((c.p2_over_p1 >= 0.86) & (c.p2_over_p1 <= 1.16)).sum()),
        "NResolvedQ": int(res.sum()),
        "NOscillatoryVsRedNoise": int(m2.sum()),
        "NOscillatoryResolved": int((m2 & res).sum()),
        "NRedNoiseTotal": int((~m2).sum()),
        "NRedNoiseBorder": int(((~m2) & (c.dlnz_M2_M4.abs() < 3)).sum()),
        "NRedNoiseStrong": int(((~m2) & (c.dlnz_M2_M4 <= -5)).sum()),
        "NSHOBeatsAM": int((c.dlnz_M1AM_M2 <= -5).sum()),
        "MinESS": int(round(c.min_ess.min())),
        "MaxESS": int(round(c.min_ess.max())),
        "NHitMaxcall": int(c.any_hit_maxcall.sum()),
        "SigmaMin": f"{c.sigma_50.min():.3f}",
        "SigmaMax": f"{c.sigma_50.max():.3f}",
        "OscSigmaMin": f"{c.loc[m2, 'sigma_50'].min():.3f}",
        "OscSigmaMax": f"{c.loc[m2, 'sigma_50'].max():.3f}",
        "OscQMin": f"{c.loc[m2 & res, 'Q_50'].min():.2f}",
        "OscQMax": f"{c.loc[m2 & res, 'Q_50'].max():.2f}",
        "OscDlnZMFMin": f"{c.loc[m2, 'dlnz_M2_M4'].min():.1f}",
        "OscDlnZMFMax": f"{c.loc[m2, 'dlnz_M2_M4'].max():.1f}",
        "OscDlnZOneTwoMin": f"{abs(c.loc[m2, 'dlnz_M1_M2']).min():.1f}",
        "OscDlnZOneTwoMax": f"{abs(c.loc[m2, 'dlnz_M1_M2']).max():.1f}",
        "OscDlnZAMMin": f"{abs(c.loc[m2, 'dlnz_M1AM_M2']).min():.1f}",
        "OscDlnZAMMax": f"{abs(c.loc[m2, 'dlnz_M1AM_M2']).max():.1f}",
        "BandScaleMin": f"{c.s_rc_50.min():.2f}",
        "BandScaleMax": f"{c.s_rc_50.max():.2f}",
        "BandScaleMed": f"{c.s_rc_50.median():.2f}",
        "NRobVariants": len(rob),
        "NRobFlips": flips,
        "RobClipMedPct": f"{abs(np.median(rob.loc[rob.variant == 'clip3sig', 'delta_sigma_pct'])):.1f}",
        "RobSplineMedPct": f"{abs(np.median(rob.loc[rob.variant == 'spline500', 'delta_sigma_pct'])):.1f}",
        "RobVOnlyMedPct": f"{abs(np.median(rob.loc[rob.variant == 'v_only', 'delta_sigma_pct'])):.1f}",
        "RobSingleBandMedPct": f"{abs(np.median(rob.loc[rob.variant == 'single_band', 'delta_sigma_pct'])):.1f}",
        "NInjPairs": len(inj),
        "NInjFits": 2 * len(inj),
        "NInjMOne": int((inj.truth == "M1").sum()),
        "NInjMAM": int((inj.truth == "M1_AM").sum()),
        "NInjMTwo": int((inj.truth == "M2").sum()),
        "NInjMThree": int((inj.truth == "M3").sum()),
        "CalibDeltaLnZCrit": f"{crit:.1f}",
        "CalibMTwoPNN": f"{np.percentile(m2inj.dlnz, 99):.1f}",
        "CalibMOneMin": f"{inj.loc[inj.truth == 'M1', 'dlnz'].min():.1f}",
        "CalibMOneMed": f"{inj.loc[inj.truth == 'M1', 'dlnz'].median():.1f}",
        "CalibMOneMax": f"{inj.loc[inj.truth == 'M1', 'dlnz'].max():.1f}",
        "CalibMTwoMin": f"{m2inj.dlnz.min():.1f}",
        "CalibMTwoMed": f"{m2inj.dlnz.median():.1f}",
        "CalibMTwoMax": f"{m2inj.dlnz.max():.1f}",
        "CalibMAMMin": f"{inj.loc[inj.truth == 'M1_AM', 'dlnz'].min():.1f}",
        "CalibMAMMed": f"{inj.loc[inj.truth == 'M1_AM', 'dlnz'].median():.1f}",
        "CalibMAMMax": f"{inj.loc[inj.truth == 'M1_AM', 'dlnz'].max():.1f}",
        "CalibMTPR": f"{100 * np.mean(inj.loc[inj.truth == 'M1', 'dlnz'] >= crit):.1f}",
        "CalibMFPR": f"{100 * np.mean(m2inj.dlnz >= crit):.1f}",
        "CalibQResMed": f"{m2inj.Q_res.median():.2f}",
        "CalibQTwoResPct": f"{100 * np.mean((inj[inj.Q_true == 2].Q_95 <= inj[inj.Q_true == 2].Q_res)):.1f}",
        "CalibQTwoMed": f"{inj.loc[inj.Q_true == 2, 'Q_50'].median():.2f}",
        "CalibQFiveResPct": f"{100 * np.mean((inj[inj.Q_true == 5].Q_95 <= inj[inj.Q_true == 5].Q_res)):.1f}",
        "CalibQFiveMed": f"{inj.loc[inj.Q_true == 5, 'Q_50'].median():.2f}",
        "CalibMThreeMin": f"{inj.loc[inj.truth == 'M3', 'dlnz'].min():.1f}",
        "CalibMThreeMax": f"{inj.loc[inj.truth == 'M3', 'dlnz'].max():.1f}",
        "NHThreeDriftDetections": int(c.h3_drift_pass.sum()),
        "NDriftBelowTP": int((c.pdot_ul95_dpyr < 0.6).sum()),
        "DriftULMin": f"{c.pdot_ul95_dpyr.min():.3f}",
        "DriftULSecond": f"{sorted(c.pdot_ul95_dpyr)[1]:.3f}",
        "EPFloorMidMin": f"{ep_mid.min():.3f}",
        "EPFloorMidMax": f"{ep_mid.max():.3f}",
        "NHotTESS": len(tess),
        "NHotSectorsTot": int(tess.n_sectors.sum()),
        "NHotDetections": int(tess.detections.sum()),
        "NHotNulls": int((tess.detections == 0).sum()),
        "NHotSPOC": int(tess.crowdsap_status.str.startswith("SPOC").sum()),
        "NHotQLP": int(tess.crowdsap_status.str.startswith("QLP").sum()),
        "NHotSubTenMmag": int((tess.amp_ul_999_mmag < 10).sum()),
        "HotTeffMin": f"{int(round(tess.teff.min()))}",
        "HotTeffMax": f"{int(round(tess.teff.max()))}",
        "HotBaseMin": f"{tess.baseline_d.min():.1f}",
        "HotBaseMax": f"{tess.baseline_d.max():.1f}",
        "HotULMinMmag": f"{tess.amp_ul_999_mmag.min():.2f}",
        "HotULMaxMmag": f"{tess.amp_ul_999_mmag.max():.2f}",
        "HotMedianULMmag": f"{tess.amp_ul_999_mmag.median():.2f}",
        "BDCandPeriod": f"{bd.peak_period_d:.3f}",
        "BDCandAmpMmag": f"{bd.peak_amp_mmag:.2f}",
        "BDCandULMmag": f"{bd.amp_ul_999_mmag:.2f}",
    }
    return vals


CALIB_KEYS = {
    "low_amp_A003_M1": "LowAmp",
    "ratio_102_M1": "TightDoublet",
    "ratio_112_M1": "WideDoublet",
    "outliers_unclipped": "OutUnclip",
    "outliers_clip3sig": "OutClip",
    "harmonic_cubic_linear": "HarmLin",
    "harmonic_cubic_spline500": "HarmSpl",
}


def compute_stress_values(d: dict, s: dict) -> dict:
    cool, inj = d["cool"], d["inj"]
    vals = {}
    m2inj = inj[inj.truth == "M2"]
    crit = max(5.0, float(np.percentile(m2inj.dlnz, 99.0)))
    m1 = inj[inj.truth == "M1"]
    m3 = inj[inj.truth == "M3"]
    k_fp, n_fp = int((m2inj.dlnz >= crit).sum()), len(m2inj)
    k_tp, n_tp = int((m1.dlnz >= crit).sum()), len(m1)
    k_m3, n_m3 = int((m3.dlnz >= crit).sum()), len(m3)
    lo, hi = cp(k_fp, n_fp)
    vals.update(
        CalibFPRk=k_fp,
        CalibFPRn=n_fp,
        CalibFPRLo=pct(lo),
        CalibFPRHi=pct(hi),
        CalibFPRHiOneSided=pct(cp_one_sided_upper(k_fp, n_fp)),
    )
    lo, hi = cp(k_tp, n_tp)
    vals.update(
        CalibTPRk=k_tp,
        CalibTPRn=n_tp,
        CalibTPRLo=pct(lo),
        CalibTPRHi=pct(hi),
        CalibTPRLoOneSided=pct(cp_one_sided_lower(k_tp, n_tp)),
    )
    lo, hi = cp(k_m3, n_m3)
    vals.update(CalibMThreek=k_m3, CalibMThreen=n_m3, CalibMThreeLo=pct(lo), CalibMThreeHi=pct(hi))

    vals["LikeEqOneMaxErr"] = float(max(s["eq1"].values()))
    vals["LikeEqTwoMaxErr"] = float(max(v for grp in s["eq2"].values() for v in grp.values()))

    thr = 0.5 * float(chi2.ppf(0.95, 1))
    thr1 = 0.5 * float(norm.ppf(0.95)) ** 2
    vals.update(
        DriftDeltaNLL=fmt(thr, 4),
        DriftDeltaNLLOneSided=fmt(thr1, 4),
        DriftNDense=2001,
        DriftNCoarse=121,
        DriftDenseStep=fmt(4.0 / 2000, 3),
        NDriftBelowTPGrid=int((cool.pdot_ul95_grid121 < 0.6).sum()),
    )
    for _, r in cool.iterrows():
        nm = star_key(r.canon)
        vals[f"PdotUL{nm}"] = fmt(r.pdot_ul95_dpyr, 3)
        vals[f"PdotGrid{nm}"] = fmt(r.pdot_ul95_grid121, 3)
        vals[f"PdotMLE{nm}"] = fmt(abs(r.pdot_mle_dpyr), 3)

    cs = s["calsum"][s["calsum"].window == "POOLED"].set_index("subregime")
    for sub, key in CALIB_KEYS.items():
        r = cs.loc[sub]
        k, n = int(r.k), int(r.n)
        lo, hi = cp(k, n)
        vals.update({f"Stress{key}K": k, f"Stress{key}N": n, f"Stress{key}Pct": pct(k / n),
                     f"Stress{key}Lo": pct(lo), f"Stress{key}Hi": pct(hi)})

    alt = s["alt"]
    mat = alt.set_index("canon").dlnz_M2_M4_Mat52
    vals.update(
        AltThreeModeLeast=fmt(alt.dlnz_M1_3mode_M2.max(), 1),
        AltThreeModeMost=fmt(alt.dlnz_M1_3mode_M2.min(), 1),
        AltOUMin=fmt(alt.dlnz_M2_M4_OU.min(), 1),
        AltOUMax=fmt(alt.dlnz_M2_M4_OU.max(), 1),
        AltMatRobustN=int((mat >= DECISIVE).sum()),
        AltMatIrasTTST=fmt(mat["IRAS22272+5435"], 2),
        AltMatAfgl=fmt(mat["AFGL2688"], 2),
        AltMinESS=int(round(alt.min_ess.min())),
    )

    cr = s["corr"].set_index(["subset", "y_var", "x_var"])
    vals["KenSigAllTau"] = fmt(cr.loc[("all_12_cool", "sigma_50", "P_1"), "kendall_tau"], 3, True)
    vals["KenSigOscP"] = fmt(cr.loc[("oscillatory_6", "sigma_50", "P_1"), "kendall_p"], 3)
    vals["KenNTests"] = len(s["corr"])
    return vals


def classify(cool: pd.DataFrame, v: dict, s: dict) -> pd.DataFrame:
    c = cool.set_index("canon")
    m1h = v["m1h"].set_index("canon")
    two = v["two"].set_index("canon")
    alt = s["alt"].set_index("canon")
    ung = v["ung"].set_index("canon")
    rows = {}
    for canon, r in c.iterrows():
        d_h = float(m1h.loc[canon, "dlnz_M1H_M2"])
        d4 = float(r.dlnz_M2_M4)
        nulls = {"M4": d4}
        if canon in two.index:
            nulls.update(
                OU=float(alt.loc[canon, "dlnz_M2_M4_OU"]),
                Mat52=float(alt.loc[canon, "dlnz_M2_M4_Mat52"]),
                TwoOU=float(two.loc[canon, "dlnz_M2_M4_2OU"]),
            )
        min_null = min(nulls.values())
        if d_h >= DECISIVE:
            tier = "coherent_M1H"
        elif d_h > -DECISIVE:
            tier = "inconclusive_M1H"
        elif d4 >= DECISIVE and min_null >= DECISIVE:
            tier = "osc_robust"
        elif d4 >= DECISIVE and nulls.get("OU", d4) >= DECISIVE and min_null > 0:
            tier = "osc_kernel_sensitive"
        elif d4 >= DECISIVE:
            tier = "osc_ambiguous"
        elif d4 <= -DECISIVE:
            tier = "aperiodic"
        else:
            tier = "border"
        u = ung.loc[canon]
        rows[canon] = {
            "tier": tier,
            "dlnz_M1H_M2": d_h,
            "min_red_noise": min_null,
            "n_red_noise_nulls": len(nulls),
            "Q_resolved_all": bool(r.resolved_Q) and bool(u.resolved_Q_unguided),
            "unguided_shift": bool(abs(u.P1_shift_pct) > 5.0),
            "unguided_osc": bool(u.osc_unguided),
        }
    return pd.DataFrame.from_dict(rows, orient="index")


def compute_v38_values(cool: pd.DataFrame, s: dict, v: dict, cls: pd.DataFrame) -> dict:
    m1h, two, ung, e = v["m1h"], v["two"], v["ung"], v["cal"]
    dn = v["dense"]
    d = m1h.dlnz_M1H_M2
    t = two.set_index("canon")
    nulls = e[e.kind.str.startswith("null")]
    e37 = s["calib"]
    n37 = e37[e37.subregime.str.startswith("aperiodic") & (e37.window == "IRAS 07134+1005")]
    k_null = int((nulls.dlnz_M2_M4 >= DECISIVE).sum())
    k_null_all = k_null + int((n37.dlnz_M2_M4 >= DECISIVE).sum())
    cl = v["clean"]
    ch = cl["checks"]

    vals = {
        "LikeMOneHMaxErr": float(max(dn["M1H_trend_scaled=False"], dn["M1H_trend_scaled=True"])),
        "LikeTwoOUMaxErr": float(dn["M4_2OU"]),
        "LikeOUMaxErr": float(dn["M4_OU"]),
        "LikeMatFiveMaxErr": float(dn["M4_Mat52_celerite_vs_dense"]),
        "MOneHDlnZMin": fmt(d.min(), 1),
        "MOneHDlnZMax": fmt(d.max(), 1),
        "MOneHGainMin": fmt(m1h.dlnz_M1H_M1.min(), 1),
        "MOneHLossMax": fmt(abs(m1h.dlnz_M1H_M1.min()), 1),
        "MOneHGainMax": fmt(m1h.dlnz_M1H_M1.max(), 1),
        "MOneHMinESS": int(round(m1h.ess.min())),
        "MOneHNHit": int(m1h.hit_maxcall.sum()),
        "TwoOUMin": fmt(t.dlnz_M2_M4_2OU.min(), 2),
        "TwoOUMax": fmt(t.dlnz_M2_M4_2OU.max(), 2),
        "TwoOUMinESS": int(round(t.ess.min())),
        "TwoOUNHit": int(t.hit_maxcall.sum()),
        "NTierOscRobust": int((cls.tier == "osc_robust").sum()),
        "NTierOscKernelSensitive": int((cls.tier == "osc_kernel_sensitive").sum()),
        "NTierBorder": int((cls.tier == "border").sum()),
        "NTierAperiodic": int((cls.tier == "aperiodic").sum()),
        "UngMinESS": int(round(ung.ess.min())),
        "UngNHit": int(ung.hit_maxcall.sum()),
        "VNCalibReal": len(e),
        "VNCalibLC": len(e) - int((e.subregime == "harmonic_cubic_spline500").sum()),
        "VNCalibFits": int(e[["lnz_M1", "lnz_M1H", "lnz_M2", "lnz_M4"]].notna().to_numpy().sum()),
        "VCalibMinESS": int(round(e.min_ess.min())),
        "VNCalibHit": int(e.hit_maxcall.sum()),
        "VNullK": k_null,
        "VNullN": len(nulls),
        "VNullAllK": k_null_all,
        "VNullAllN": len(nulls) + len(n37),
        "CleanRoomPass": bool(cl["PASS"]),
        "CleanRoomDlnZShift": fmt(abs(ch["dlnz_M2_M4"]["refit"] - ch["dlnz_M2_M4"]["archived"]), 2),
    }
    e1p = V38 / "e1_gls_seed_accuracy.csv"
    if e1p.exists():
        e1 = pd.read_csv(e1p)
        dbl = e1[~e1.regime.str.startswith("M2")]
        vals.update(
            EOneNSeed=len(e1),
            EOneDblN=len(dbl),
            EOneDblPOneK=int(dbl.p1_within_3pct.sum()),
            EOneDblPTwoK=int(dbl.p2_within_3pct.astype(bool).sum()),
        )
    return vals


def export_summary_tables(d: dict, s: dict, v: dict, cls: pd.DataFrame) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    c, ep, tess = d["cool"], d["ep"], d["tess"]

    spec = pd.read_csv(SPEC_TEFF).set_index("target")["teff_spec_k"]
    t1 = c.sort_values("canon").rename(columns={"teff": "teff_cat"})
    t1["teff_spec_hrivnak2022"] = t1["target"].map(spec).astype("Int64")
    t1 = t1[
        ["target", "bands", "n_obs", "baseline_yr", "baseline_cycles", "p1",
         "p2_over_p1", "teff_cat", "teff_spec_hrivnak2022", "lum", "ruwe", "sed_class",
         "tier_h2_clean"]
    ]
    t1.to_csv(OUT / "table1_sample.csv", **CSV_OPTS)

    c2 = c.copy()
    m1h = v["m1h"].set_index("canon")
    c2["dlnz_M1H_M2"] = c2.canon.map(m1h.dlnz_M1H_M2)
    c2["tier"] = c2.canon.map(cls.tier)
    c2["tier_ord"] = c2.tier.map({t: i for i, t in enumerate(TIER_ORDER)})
    c2 = c2.sort_values(["tier_ord", "dlnz_M2_M4"], ascending=[True, False])
    t2 = c2[
        ["target", "dlnz_M1_M2", "dlnz_M1AM_M2", "dlnz_M1H_M2", "dlnz_M2_M4",
         "Q_50", "Q_025", "Q_95", "Q_res", "resolved_Q",
         "sigma_50", "sigma_025", "sigma_975", "s_rc_50", "min_ess", "tier"]
    ]
    t2.to_csv(OUT / "table2_ladder.csv", **CSV_OPTS)

    ep_by = ep.copy()
    ep_by["canon"] = ep_by.target.map(canon_key)
    t3 = c.sort_values("canon").merge(
        ep_by[["canon", "ep_0.0020", "ep_0.0050", "ep_0.0136", "ep_0.0200"]],
        on="canon",
        how="left",
    )
    t3 = t3[
        ["target", "p1", "baseline_yr", "dlnz_M3_M2", "pdot_mle_dpyr", "pdot_lo95_dense",
         "pdot_hi95_dense", "pdot_ul95_dpyr", "pdot_ul95_grid121", "lk_slope_dpyr", "lk_snr",
         "ep_0.0020", "ep_0.0050", "ep_0.0136", "ep_0.0200"]
    ].rename(
        columns={
            "pdot_ul95_dpyr": "pdot_ul95_dense2001_dpyr",
            "pdot_ul95_grid121": "pdot_ul95_grid121_locked_dpyr",
        }
    )
    t3.to_csv(OUT / "table3_drift_ep.csv", **CSV_OPTS)

    tess = tess.assign(target=tess["target"].replace(DESIGNATION_FIX))
    t4 = tess.sort_values("target")[
        ["target", "teff", "n_sectors", "n_cadences", "baseline_d",
         "crowdsap_status", "peak_period_d", "peak_power", "thresh_999",
         "amp_ul_999_mmag", "n_sectors_confirm", "detections"]
    ]
    t4.to_csv(OUT / "table4_tess.csv", **CSV_OPTS)

    # v3.9 red-noise-residual comparators (paper Table A4), in descending Delta lnZ(M2 - M4) order.
    rn = pd.read_csv(V39 / "rn_real12.csv").set_index("canon")
    rn["coh_minus_osc"] = rn["M1RN_lnz"] - rn[["lnz_M2", "M2RN_lnz"]].max(axis=1)
    rn["dlnz_M1_M2"] = c.set_index("canon").loc[rn.index, "dlnz_M1_M2"]
    rn["_ord"] = c.set_index("canon").loc[rn.index, "dlnz_M2_M4"]
    rn["min_ess"] = rn[["M1RN_ess", "M2RN_ess"]].min(axis=1)
    tA4 = rn.sort_values("_ord", ascending=False)[
        ["target", "dlnz_M1_M2", "dlnz_M1RN_M2", "dlnz_M1RN_M2RN", "coh_minus_osc",
         "dlnz_M2RN_M2", "dlnz_M2RN_M4", "M2RN_Q_50", "M2RN_Q_025", "M2RN_Q_95", "min_ess"]
    ]
    tA4.to_csv(OUT / "tableA4_rn.csv", **CSV_OPTS)

    u = v["ung"].copy()
    u["ord"] = -u.canon.map(c.set_index("canon").dlnz_M2_M4)
    u = u.sort_values("ord")
    a1 = pd.DataFrame([{k: r[k] for k in r.index if k != "ord"} for _, r in u.iterrows()])
    a1.to_csv(OUT / "tableA1_period_window.csv", **CSV_OPTS)

    # Table A2 summary rows (v3.7 stress grid + v3.8 uncapped grid + retained v3.7 IRAS07134 nulls)
    cs = s["calsum"][s["calsum"].window == "POOLED"].set_index("subregime")
    e37, e38 = s["calib"], v["cal"]
    v37_rows = [
        ("low_amp_A003_M1", "fM2"),
        ("low_amp_A003_M2_Q2", "osc"),
        ("low_amp_A003_M2_Q5", "osc"),
        ("ratio_102_M1", "fM2"),
        ("ratio_102_M2_Q2", "osc"),
        ("ratio_112_M1", "fM2"),
        ("ratio_112_M2_Q2", "osc"),
        ("outliers_unclipped", "fM2"),
        ("outliers_clip3sig", "fM2"),
    ]
    a2 = []
    for sub, sec in v37_rows:
        r = cs.loc[sub]
        sk = int(r.false_M2_k) if sec == "fM2" else int(r.osc_M2_vs_M4_k)
        a2.append({
            "block": "v37", "subregime": sub, "cadences": "IRAS07134+1005,IRAS04296+3429",
            "k": int(r.k), "n": int(r.n), "secondary_k": sk,
            "min_ess": r.min_ess, "n_hit_maxcall": int(r.n_hit_maxcall),
        })
    for sub in ("aperiodic_RealTerm_OU", "aperiodic_SHO_Q035"):
        g = pd.concat([
            e38[e38.subregime == sub][["dlnz_M2_M4", "Q_50", "min_ess", "hit_maxcall"]],
            e37[(e37.subregime == sub) & (e37.window == "IRAS 07134+1005")][["dlnz_M2_M4", "Q_50", "min_ess", "hit_maxcall"]],
        ])
        a2.append({
            "block": "v38+v37(07134)", "subregime": sub,
            "cadences": "IRAS07134+1005(v37),IRAS04296+3429,AFGL2688,IRAS22223+4327",
            "k": int((g.dlnz_M2_M4 >= DECISIVE).sum()), "n": len(g),
            "secondary_k": int((g.dlnz_M2_M4 <= -DECISIVE).sum()),
            "min_ess": g.min_ess.min(), "n_hit_maxcall": int(g.hit_maxcall.sum()),
        })
    for sub, cad in (
        ("harmonic_cubic_linear", "all4"),
        ("harmonic_cubic_spline500", "all4"),
        ("low_amp_A003_M1", "AFGL2688,IRAS22223+4327"),
        ("std_A008_M1", "AFGL2688,IRAS22223+4327"),
    ):
        g = e38[e38.subregime == sub]
        for suffix, col in (("M1H", "dlnz_M1H_M2"), ("M1", "dlnz_M1_M2")):
            a2.append({
                "block": "v38", "subregime": f"{sub}_{suffix}", "cadences": cad,
                "k": int((g[col] >= DECISIVE).sum()), "n": len(g),
                "secondary_k": int((g[col] <= -DECISIVE).sum()),
                "min_ess": g.min_ess.min(), "n_hit_maxcall": int(g.hit_maxcall.sum()),
            })
    for sub in ("low_amp_A003_M2_Q2", "std_A008_M2_Q2", "std_A008_M2_Q5"):
        g = e38[e38.subregime == sub]
        a2.append({
            "block": "v38", "subregime": sub, "cadences": "AFGL2688,IRAS22223+4327",
            "k": int((g.dlnz_M1H_M2 >= DECISIVE).sum()), "n": len(g),
            "secondary_k": int((g.dlnz_M2_M4 >= DECISIVE).sum()),
            "min_ess": g.min_ess.min(), "n_hit_maxcall": int(g.hit_maxcall.sum()),
        })
    pd.DataFrame(a2).to_csv(OUT / "tableA2_stress_grid.csv", **CSV_OPTS)

    alt = s["alt"].set_index("canon")
    two = v["two"].set_index("canon")
    a3 = []
    for canon in alt.sort_values("dlnz_M2_M4_locked", ascending=False).index:
        r, t = alt.loc[canon], two.loc[canon]
        a3.append({
            "target": r.target, "n_obs": r.n_obs, "p3_seed": r.p3_seed,
            "dlnz_M1_3mode_M2": r.dlnz_M1_3mode_M2, "dlnz_M1H_M2": t.dlnz_M1H_M2,
            "dlnz_M2_M4_locked": r.dlnz_M2_M4_locked, "dlnz_M2_M4_OU": r.dlnz_M2_M4_OU,
            "dlnz_M2_M4_Mat52": r.dlnz_M2_M4_Mat52, "dlnz_M2_M4_2OU": t.dlnz_M2_M4_2OU,
            "rho1_50_2OU_d": t.rho1_50, "rho2_50_2OU_d": t.rho2_50,
            "min_dlnz_all_red_noise": t.min_dlnz_all_red_noise,
            "min_ess": min(r.min_ess, t.ess), "hit_maxcall": bool(r.hit_maxcall or t.hit_maxcall),
        })
    pd.DataFrame(a3).to_csv(OUT / "tableA3_alt_models.csv", **CSV_OPTS)

    cls.to_csv(OUT / "classification_v38.csv", **{**CSV_OPTS, "index": True})

    readme = f"""# Verified Summary Tables (v3.9)

Regenerate with `python scripts/compute_verified_values.py` (no model refits).

| File | Generating script | Source data |
|---|---|---|
| `table1_sample.csv` | `scripts/compute_verified_values.py` | `results/v37/results/cool_sample_results.csv`, `data/literature/spec_teff_hrivnak2022.csv` |
| `table2_ladder.csv` | same | `results/v37/results/cool_sample_results.csv`, `results/validation_v38_final/m1h_all12.csv`, `m4_2ou_osc6.csv` |
| `table3_drift_ep.csv` | same | `results/v37/results/cool_sample_results.csv`, `ep_floors_summary.csv`, `results/validation_v37_stress/profile_pdot_constant_check.csv` |
| `table4_tess.csv` | same | `results/v37/results/tess_hot_census.csv` (designation `IRAS 2946-0005` corrected to `BPS CS 22946-0005`) |
| `tableA1_period_window.csv` | same | `results/validation_v38_final/unguided_all12.csv` |
| `tableA2_stress_grid.csv` | same | `results/validation_v37_stress/expanded_calibration*.csv`, `results/validation_v38_final/expanded_calib_v38.csv` |
| `tableA3_alt_models.csv` | same | `results/validation_v37_stress/alt_models_osc6.csv`, `results/validation_v38_final/m4_2ou_osc6.csv` |
| `tableA4_rn.csv` | same | `results/validation_v39_rn/rn_real12.csv` (v3.9 red-noise comparators) |
| `classification_v38.csv` | same | Derived data-driven tiers across all 12 cool stars |
| `summary_values_v38.json` | same | Core v3.7, v3.7 stress, and v3.8 verification summary values |

Provenance:
- Locked v3.7 pipeline outputs: Actions run `{V37_RUN}` (`pipeline/kaggle_q1_postagb_pipeline_v37.py`).
- Stress audit (Audits 2-4): Actions run `{STRESS_RUN}` (`scripts/audit_*.py`).
- Audit 1 dense profile grid: `tests/test_likelihood_math_v37.py::test_profile_pdot_ul95_constant_and_table3_impact`.
- v3.8 extensions: Actions run `{V38_RUN}` (`scripts/run_v38_final.py`, `scripts/v38_models.py`).
- v3.9 red-noise comparators: Actions run `{V39_RUN}` (`scripts/run_v39_rn.py`, `scripts/v39_rn_models.py`).
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8", newline="\n")


def compute_all() -> dict:
    d, s, v = load_v37(), load_stress(), load_v38()
    assert audit_locked_input_completeness(d), "Locked v3.7 input completeness check failed"
    dd = apply_dense_pdot(d, s)
    cls = classify(dd["cool"], v, s)
    core = compute_core_values(dd)
    stress = compute_stress_values(dd, s)
    v38 = compute_v38_values(dd["cool"], s, v, cls)
    return {
        "dd": dd, "s": s, "v": v, "cls": cls,
        "ledger": {"core_v37": {k: str(val) for k, val in core.items()},
                   "stress_v37": {k: str(val) for k, val in stress.items()},
                   "validation_v38": {k: str(val) for k, val in v38.items()}},
    }


def main() -> int:
    bundle = compute_all()
    export_summary_tables(bundle["dd"], bundle["s"], bundle["v"], bundle["cls"])
    (OUT / "summary_values_v38.json").write_text(
        json.dumps(bundle["ledger"], indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print("tiers:", bundle["cls"].tier.value_counts().to_dict())
    print(f"core_v37 values: {len(bundle['ledger']['core_v37'])}")
    print(f"wrote {OUT.relative_to(ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    if "--no-compile" in sys.argv:
        sys.argv.remove("--no-compile")
    sys.exit(main())

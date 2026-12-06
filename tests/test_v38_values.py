"""v3.8 summary-table parity: recompute Table 2, Tables A1-A3, classification_v38.csv,
and the v3.8 summary values directly from the frozen CSVs (results/v37,
results/validation_v37_stress, results/validation_v38_final) and verify every cell
against results/summary_tables/.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "results" / "summary_tables"
V37 = ROOT / "results" / "v37" / "results"
STRESS = ROOT / "results" / "validation_v37_stress"
V38 = ROOT / "results" / "validation_v38_final"
DEC = 5.0


def _canon(target: str) -> str:
    return re.sub(r"[\s_]+", "", str(target).strip()).upper()


@pytest.fixture(scope="module")
def data():
    return dict(
        cool=pd.read_csv(V37 / "cool_sample_results.csv").set_index("canon"),
        alt=pd.read_csv(STRESS / "alt_models_osc6.csv").set_index("canon"),
        calib37=pd.read_csv(STRESS / "expanded_calibration.csv"),
        m1h=pd.read_csv(V38 / "m1h_all12.csv").set_index("canon"),
        two=pd.read_csv(V38 / "m4_2ou_osc6.csv").set_index("canon"),
        ung=pd.read_csv(V38 / "unguided_all12.csv").set_index("canon"),
        cal=pd.read_csv(V38 / "expanded_calib_v38.csv"),
    )


def expected_tiers(d):
    out = {}
    for canon, r in d["cool"].iterrows():
        dh, d4 = d["m1h"].loc[canon, "dlnz_M1H_M2"], r["dlnz_M2_M4"]
        nulls = [d4]
        ou = d4
        if canon in d["two"].index:
            ou = d["alt"].loc[canon, "dlnz_M2_M4_OU"]
            nulls += [ou, d["alt"].loc[canon, "dlnz_M2_M4_Mat52"], d["two"].loc[canon, "dlnz_M2_M4_2OU"]]
        if dh >= DEC:
            t = "coherent_M1H"
        elif dh > -DEC:
            t = "inconclusive_M1H"
        elif d4 >= DEC and min(nulls) >= DEC:
            t = "osc_robust"
        elif d4 >= DEC and ou >= DEC and min(nulls) > 0:
            t = "osc_kernel_sensitive"
        elif d4 >= DEC:
            t = "osc_ambiguous"
        elif d4 <= -DEC:
            t = "aperiodic"
        else:
            t = "border"
        out[canon] = t
    return out


def test_table2_v38_csv(data):
    cool, m1h = data["cool"], data["m1h"]
    tiers = expected_tiers(data)
    t2 = pd.read_csv(SUMMARY / "table2_ladder.csv")
    t2["canon"] = t2["target"].map(_canon)
    t2 = t2.set_index("canon")
    assert len(t2) == len(cool) == 12
    for canon, r in cool.iterrows():
        row = t2.loc[canon]
        assert np.isclose(row["dlnz_M1_M2"], r["dlnz_M1_M2"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["dlnz_M1AM_M2"], r["dlnz_M1AM_M2"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["dlnz_M1H_M2"], m1h.loc[canon, "dlnz_M1H_M2"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["dlnz_M2_M4"], r["dlnz_M2_M4"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["Q_50"], r["Q_50"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["Q_res"], r["Q_res"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["min_ess"], min(r["min_ess"], m1h.loc[canon, "ess"]), rtol=1e-11, atol=1e-12)
        assert row["tier"] == tiers[canon], canon
    assert int(m1h["hit_maxcall"].sum()) == 0


def test_table_a1_v38_csv(data):
    ung = data["ung"]
    a1 = pd.read_csv(SUMMARY / "tableA1_period_window.csv").set_index("canon")
    assert len(a1) == len(ung) == 12
    for canon, r in ung.iterrows():
        row = a1.loc[canon]
        assert np.isclose(row["p1_locked"], r["p1_locked"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["P1_50"], r["P1_50"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["dlnz_M2_M4_unguided"], r["dlnz_M2_M4_unguided"], rtol=1e-11, atol=1e-12)
        assert bool(row["resolved_Q_unguided"]) == bool(r["resolved_Q_unguided"])
        assert bool(row["osc_unguided"]) == bool(r["osc_unguided"])
    assert int(ung["hit_maxcall"].sum()) == 0


def test_table_a2_v38_csv(data):
    e, e37 = data["cal"], data["calib37"]
    a2 = pd.read_csv(SUMMARY / "tableA2_stress_grid.csv")
    v38_rows = a2[a2["block"].str.startswith("v38")].set_index("subregime")
    for sub in ("harmonic_cubic_linear", "harmonic_cubic_spline500", "low_amp_A003_M1", "std_A008_M1"):
        g = e[e["subregime"] == sub]
        for suffix, col in (("M1H", "dlnz_M1H_M2"), ("M1", "dlnz_M1_M2")):
            row = v38_rows.loc[f"{sub}_{suffix}"]
            assert int(row["k"]) == int((g[col] >= DEC).sum())
            assert int(row["n"]) == len(g)
            assert int(row["secondary_k"]) == int((g[col] <= -DEC).sum())
            assert int(row["n_hit_maxcall"]) == int(g["hit_maxcall"].sum())
    for sub in ("aperiodic_RealTerm_OU", "aperiodic_SHO_Q035"):
        g = pd.concat([e[e["subregime"] == sub], e37[(e37["subregime"] == sub) & (e37["window"] == "IRAS 07134+1005")]])
        row = v38_rows.loc[sub]
        assert int(row["k"]) == int((g["dlnz_M2_M4"] >= DEC).sum())
        assert int(row["n"]) == len(g)
        assert int(row["n_hit_maxcall"]) == int(g["hit_maxcall"].sum()) == 0
    assert int(e["hit_maxcall"].sum()) == 0
    assert e["max_ncall"].max() < 1_000_000


def test_table_a3_v38_csv(data):
    alt, two = data["alt"], data["two"]
    a3 = pd.read_csv(SUMMARY / "tableA3_alt_models.csv")
    a3["canon"] = a3["target"].map(_canon)
    a3 = a3.set_index("canon")
    assert len(a3) == 6
    for canon, t in two.iterrows():
        row = a3.loc[canon]
        assert np.isclose(row["dlnz_M1H_M2"], t["dlnz_M1H_M2"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["dlnz_M2_M4_OU"], alt.loc[canon, "dlnz_M2_M4_OU"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["dlnz_M2_M4_Mat52"], alt.loc[canon, "dlnz_M2_M4_Mat52"], rtol=1e-11, atol=1e-12)
        assert np.isclose(row["dlnz_M2_M4_2OU"], t["dlnz_M2_M4_2OU"], rtol=1e-11, atol=1e-12)
        mins = min(
            alt.loc[canon, "dlnz_M2_M4_locked"],
            alt.loc[canon, "dlnz_M2_M4_OU"],
            alt.loc[canon, "dlnz_M2_M4_Mat52"],
            t["dlnz_M2_M4_2OU"],
        )
        assert np.isclose(mins, t["min_dlnz_all_red_noise"])
    assert int(two["hit_maxcall"].sum()) == 0


def test_classification_and_summary_values_v38(data):
    tiers = pd.Series(expected_tiers(data))
    cls = pd.read_csv(SUMMARY / "classification_v38.csv", index_col=0)
    assert cls["tier"].to_dict() == tiers.to_dict()
    val = json.loads((SUMMARY / "summary_values_v38.json").read_text(encoding="utf-8"))["validation_v38"]
    assert val["NTierOscRobust"] == str(int((tiers == "osc_robust").sum()))
    assert val["NTierOscKernelSensitive"] == str(int((tiers == "osc_kernel_sensitive").sum()))
    assert val["NTierBorder"] == str(int((tiers == "border").sum()))
    assert val["NTierAperiodic"] == str(int((tiers == "aperiodic").sum()))
    assert val["VNullK"] == str(int((data["cal"][data["cal"]["kind"].str.startswith("null")]["dlnz_M2_M4"] >= DEC).sum()))

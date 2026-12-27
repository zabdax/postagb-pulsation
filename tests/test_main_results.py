"""The headline numbers of the current analysis, recomputed from the stored fits."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
SPARSE = {"IRAS05113+1347", "IRAS05341+0852"}
NOT_SHELL = {"IRAS20000+3239", "IRAS21289+5815", "IRAS01259+6823", "IRAS06530-0213", "IRAS18075-0924", "IRAS19207+2023", "IRAS19589+4020"}


def simulations():
    out = []
    for f in (R / "results/revision_r5/calib").glob("*.json"):
        d = json.loads(f.read_text())
        assert not any(d[m]["hit"] for m in ("c3", "o", "o3"))
        out.append((d["star"], d["kind"], d["c3"]["lnz"] - max(d["o"]["lnz"], d["o3"]["lnz"])))
    return pd.DataFrame(out, columns=["star", "kind", "D"])


def test_simulations():
    s = simulations()
    beating, osc = s[s.kind == "coh"], s[s.kind == "osc"]
    sparse = beating.star.isin(SPARSE)
    assert (len(beating), len(osc)) == (300, 150)
    assert (beating.D[~sparse] <= -5).sum() == 3
    assert (beating.D[sparse] <= -5).sum() == 13
    assert (osc.D <= -5).all()


def test_seven_of_ten_shells():
    m = pd.read_csv(R / "results/summary_main/main_results.csv").set_index("star")
    m = m.drop(index=list(NOT_SHELL))
    assert len(m) == 10
    clear = (m.beating_minus_oscillator <= -5) & (m.beating_minus_oscillator_any_noise <= -5) & ~m.index.isin(SPARSE)
    s = simulations()
    lowest = s[s.kind == "coh"].groupby("star").D.min()          # no simulated beating star may be as extreme as the real one
    clear &= m.beating_minus_oscillator < lowest.reindex(m.index)
    assert clear.sum() == 7 and not clear["IRASZ02229+6208"]


def test_independent_program_agrees():
    d = pd.read_csv(R / "results/summary_main/independent_check.csv")
    assert len(d) == 10
    assert np.abs(d.D_main - d.D_independent).max() < 3
    assert np.abs(d.ON_main - d.ON_independent).max() < 1.5
    assert np.abs(d.Q_independent / d.Q_main - 1).max() < 0.1


def test_population_figure_uses_the_quoted_run():
    q = json.loads((R / "results/revision_r2/population_current.json").read_text())["baseline"]["median_Q"][2]
    g = np.load(R / "results/revision_r2/population_current_grid.npz")
    w = g["pms"].sum(1)
    median = np.exp(np.interp(0.5, w.cumsum() / w.sum(), g["MU"]))
    assert round(q, 1) == 2.7 and abs(median / q - 1) < 0.03

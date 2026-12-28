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


def best_coherent_minus_oscillator(star):
    def top(folder, models):
        fits = [json.loads(f.read_text()) for m in models for f in (R / "results" / folder).glob(f"{star}_{m}_*.json")]
        assert fits and not any(d["hit"] for d in fits)
        return max(d["lnz"] for d in fits)
    coherent = max(top("revision_r5/real", ("c3", "c5")), top("revision_r8/rich", ("CA", "CH", "C3")), top("revision_r10", ("s3", "s5", "s33", "s35", "c33", "c35")),
                   top("revision_r11", ("CA_5", "CA_35", "CH_5", "CH_35", "C3_5", "C3_35")))
    return coherent - max(top("revision_r5/real", ("o", "o3", "o5")), top("revision_r10", ("o33", "o35")))


def test_every_coherent_model():
    six = ["AFGL2688", "IRAS04296+3429", "IRAS07134+1005", "IRAS19500-1709", "IRAS22272+5435", "IRAS23304+6147"]
    assert round(max(best_coherent_minus_oscillator(s) for s in six), 1) == -8.7
    assert round(best_coherent_minus_oscillator("IRAS22223+4327"), 1) == -6.2


def test_two_noise_simulations():
    d = [json.loads(f.read_text())["D_all"] for f in (R / "results/revision_r10/sim22223").glob("*.json")]
    assert len(d) == 40 and sum(x <= -5 for x in d) == 1

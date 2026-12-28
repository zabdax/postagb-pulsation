#!/usr/bin/env python3
"""External-review revision: macros, tables, and figures from results/revision_r5 (rules: review/PLAN.md).

Writes paper/macros_r5.tex, paper/tables/tab_r5_{main,nospline,drift,stress}.tex and paper/figures/fig_r5_*.pdf.
"""
import json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import beta
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = Path(__file__).resolve().parents[1]; D = R / "results/revision_r5"; FIG = R / "paper/figures"; TAB = R / "paper/tables"; FIG.mkdir(parents=True, exist_ok=True); TAB.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
J = lambda p: json.loads(Path(p).read_text())
COOL = pd.read_csv(R / "results/v37/results/cool_sample_results.csv").set_index("canon")
V10 = ["IRAS04296+3429", "IRAS22223+4327", "IRAS23304+6147", "IRAS19500-1709", "AFGL2688", "IRAS22272+5435", "IRAS07134+1005", "IRASZ02229+6208", "IRAS05113+1347", "IRAS05341+0852"]
S12 = V10 + ["IRAS20000+3239", "IRAS21289+5815"]; FIVE = ["IRAS01259+6823", "IRAS06530-0213", "IRAS18075-0924", "IRAS19207+2023", "IRAS19589+4020"]
WORD = dict(zip("0123456789", "Zero One Two Three Four Five Six Seven Eight Nine".split()))
key = lambda c: "".join(WORD.get(ch, ch if ch.isalpha() else "") for ch in re.split(r"[+-]", c)[0]).replace("IRAS", "").replace("AFGL", "Afgl")
nm = lambda c: c.replace("IRAS", "IRAS ").replace("AFGL", "AFGL "); tx = lambda c: nm(c).replace("-", "$-$"); pl = lambda c: nm(c).replace("-", "\u2212")
sg = lambda x, d=1: f"{x:+.{d}f}".replace("-", "$-$"); num = lambda x: f"{x:.0f}" if x >= 20 else f"{x:.1f}"
M = {}
hi1 = lambda k, n: 100 * beta.ppf(.95, k + 1, n - k) if k < n else 100.
lo1 = lambda k, n: 100 * beta.ppf(.05, k, n - k + 1) if k else 0.

# ---------------------------------------------------------------- A. real stars, periods free
Z, F1, spread = {}, {}, {}
for s in S12 + FIVE:
    z = {}
    for m in ("c3", "c5", "o", "o3", "o5", "3", "5"):
        r = [J(f) for f in sorted((D / "real").glob(f"{s}_{m}_*.json"))]; assert r and not any(x["hit"] for x in r), (s, m)
        z[m] = max(x["lnz"] for x in r); F1[s, m] = max(r, key=lambda x: x["lnz"])
        if m in ("c3", "c5"): spread[s, m] = abs(r[0]["lnz"] - r[1]["lnz"])
    Z[s] = z
Dh = {s: z["c3"] - max(z["o"], z["o3"]) for s, z in Z.items()}; Db = {s: max(z["c3"], z["c5"]) - max(z["o"], z["o3"], z["o5"]) for s, z in Z.items()}
NOISE = ("3", "5", "u", "uu", "33", "35")   # Matern-3/2, Matern-5/2, OU, two OU, two Matern-3/2, Matern-3/2 + Matern-5/2
def best(s, m): r = [J(f) for f in (D / "real").glob(f"{s}_{m}_*.json")]; assert r and not any(x["hit"] for x in r), (s, m); return max(x["lnz"] for x in r)
nul = {s: {m: best(s, m) for m in NOISE} for s in S12}
OS = {s: max(Z[s][m] for m in ("o", "o3", "o5")) for s in S12}; NS_ = {s: max(nul[s].values()) for s in S12}
on = {s: OS[s] - NS_[s] for s in S12}                       # best oscillator model minus best noise model
o4 = {s: Z[s]["o"] - Z[s]["3"] for s in S12}; omin = {s: Z[s]["o"] - NS_[s] for s in S12}   # the oscillator alone
klass = lambda x: "Oscillator" if x >= 5 else "Noise" if x <= -5 else "Undecided"
old = lambda a, b: ("Osc. (R)" if b >= 5 else "Osc. (K)") if a >= 5 else "Noise" if a <= -5 else "Undecided"
cls = {s: klass(on[s]) for s in S12}; cold = {s: old(o4[s], omin[s]) for s in S12}; print("classes", cls, "\nold rule", cold)
Q = {s: F1[s, "o3"]["Q"] for s in S12}; QA = {s: F1[s, "o"]["Q"] for s in S12}; P = {s: F1[s, "o3"]["pct"][1] for s in S12}
T = {s: float(COOL.baseline_d[s]) for s in S12}; NC = {s: T[s] / P[s][2] for s in S12}; QR = {s: NC[s] / 6.4 for s in S12}; res = {s: Q[s][4] <= QR[s] for s in S12}
order = sorted(V10, key=lambda s: (["Oscillator", "Undecided", "Noise"].index(cls[s]), -on[s])) + S12[10:]
rows = []; prev = None
for s in order:
    g = cls[s] if s in V10 else "survey"; rule = "\\hline\n" if prev and g != prev else ""; prev = g
    ok = s in V10; dash = "\\nodata"
    rows.append(rule + f"{tx(s)} & " + (f"{num(P[s][2])} [{num(P[s][0])}, {num(P[s][4])}] & {NC[s]:.0f}" if ok else f"{dash} & {dash}") + f" & {sg(Dh[s])} & {sg(on[s])} & {sg(o4[s])} & " + (f"{Q[s][2]:.2f} [{Q[s][0]:.2f}, {Q[s][4]:.2f}]{'' if res[s] else '$^{{\\rm a}}$'} & {QR[s]:.1f} & {QA[s][2]:.2f}" if ok else f"{dash} & {dash} & {dash}") + f" & {cls[s]} \\\\")
H = ["Target", "$P$ [95\\%]", "$N_{\\rm cyc}$", "Coherent${-}$osc.", "Osc.${-}$noise", "$M_2-M_4$", "$Q$ [$Q_{025}, Q_{95}$]", "$Q_{\\rm res}$", "$Q$ ($M_2$)", "Class"]
H2 = ["", "(d)", "", "(RN allowed)", "(best of each)", "", "", "", "", ""]
hd = lambda h: " & ".join(f"\\colhead{{{x}}}" for x in h)
NOTE = "All fits leave the periods free over 15--250~d. Differences are in $\\ln Z$. ``Coherent${-}$osc.''\\ is $\\ln Z_{M_{1,\\rm RN}} - \\max(\\ln Z_{M_2}, \\ln Z_{M_{2,\\rm RN}})$, in which both hypotheses include red noise; negative values favor the oscillator. ``Best noise'' is the most competitive of the red-noise kernels tested for that star. $N_{\\rm cyc} = T_{\\rm base}/P$ and $Q_{\\rm res} = 0.156\\,N_{\\rm cyc}$. $Q$ is from $M_2$ and $Q_{\\rm RN}$ from the oscillator with red noise. Osc.~(R): oscillator preferred by at least 5 over every noise kernel; Osc.~(K): over Mat\\'ern-3/2 noise only; Undecided: $|\\ln Z_{M_2} - \\ln Z_{M_4}| < 5$. $^{\\rm a}$Upper end of $Q$ unresolved ($Q_{95} > Q_{\\rm res}$)."
def table(name, cols, cap, lab, heads, body, note, size="\\scriptsize"):
    (TAB / f"{name}.tex").write_text(f"\\begin{{deluxetable*}}{{{cols}}}\n\\tablecaption{{{cap}\\label{{{lab}}}}}\n\\tablewidth{{0pt}}\n\\tabletypesize{{{size}}}\n\\tablehead{{\n" + " \\\\\n".join(hd(h) for h in heads) + "\n}\n\\startdata\n" + "\n".join(body) + f"\n\\enddata\n\\tablecomments{{{note}}}\n\\end{{deluxetable*}}\n", encoding="utf-8", newline="\n")
table("tab_r5_main", "lrrrrrlrrl", "Main Results for the Twelve Stars", "tab:main", [H, H2], rows, NOTE)
osc = [s for s in S12 if cls[s] == "Oscillator"]; und = [s for s in V10 if cls[s] == "Undecided"]; ow = [s for s in osc if on[s] < 10]
names = lambda L: (", ".join(tx(s).replace(" ", "~") for s in sorted(L)[:-1]) + (", and " if len(L) > 2 else " and ") + tx(sorted(L)[-1]).replace(" ", "~")) if len(L) > 1 else tx(L[0]).replace(" ", "~")
W = lambda n: "zero one two three four five six seven eight nine ten eleven twelve".split()[n] if n <= 12 else str(n)
a = [-Dh[s] for s in V10]; b = [-Db[s] for s in V10]; f = [-Dh[s] for s in FIVE]; fb = [-Db[s] for s in FIVE]
M |= {"RevCohMin": f"{min(a):.1f}", "RevCohMax": f"{max(a):.1f}", "RevCohBothMin": f"{min(b):.1f}", "RevCohBothMax": f"{max(b):.1f}", "RevCohMinName": tx(V10[int(np.argmin(a))]).replace(" ", "~"), "RevCohNPass": W(sum(x >= 5 for x in a)), "RevCohBothNPass": W(sum(x >= 5 for x in b)),
      "RevFiveMin": f"{min(f):.1f}", "RevFiveMax": f"{max(f):.1f}", "RevFiveNPass": W(sum(x >= 5 for x in f)), "RevSpread": f"{max(spread.values()):.1f}", "RevNOsc": W(len(osc)), "RevNWeak": W(len(ow)), "RevNUnd": W(len(und)), "RevOscNames": names(osc), "RevWeakNames": names(ow), "RevUndNames": names(und),
      "RevOscMin": f"{min(on[s] for s in osc):.1f}", "RevOscMax": f"{max(on[s] for s in osc):.1f}", "RevStrongMin": f"{min(on[s] for s in osc if s not in ow):.1f}", "RevMinEss": f"{min(x['ess'] for x in F1.values()):.0f}"}
rq = [s for s in osc if res[s]]; uq = [s for s in osc if not res[s]]; M |= {"RevNRes": W(len(rq)), "RevResQMin": f"{min(Q[s][2] for s in rq):.2f}", "RevResQMax": f"{max(Q[s][2] for s in rq):.2f}", "RevUnresNames": names(uq), "RevResNames": names(rq), "RevCycMin": f"{min(Q[s][2] for s in rq) / np.pi:.1f}", "RevCycMax": f"{max(Q[s][2] for s in rq) / np.pi:.1f}"}
for s in S12:
    k = key(s); M |= {f"RevD{k}": f"{abs(Dh[s]):.1f}", f"RevOM{k}": f"{o4[s]:+.1f}", f"RevON{k}": f"{on[s]:.1f}", f"RevQA{k}": f"{QA[s][2]:.2f}", f"RevCold{k}": cold[s], f"RevQ{k}": f"{Q[s][2]:.2f}", f"RevQLo{k}": f"{Q[s][0]:.1f}", f"RevQNF{k}": f"{Q[s][4]:.1f}", f"RevQres{k}": f"{QR[s]:.1f}", f"RevP{k}": f"{P[s][2]:.1f}", f"RevPI{k}": f"{P[s][2]:.0f}"}

# richer coherent models (internal review, F)
R8 = R / "results/revision_r8"; RI = {}
for s in V10:
    z = {}
    for m in ("CA", "CH", "C3"): r = [J(R8 / f"rich/{s}_{m}_{k}.json") for k in (0, 1)]; assert not any(x["hit"] for x in r); z[m] = max(x["lnz"] for x in r); spread[s, m] = abs(r[0]["lnz"] - r[1]["lnz"])
    RI[s] = {m: v - max(Z[s]["o"], Z[s]["o3"]) for m, v in z.items()} | {"c3": Dh[s]}
# one coherent mode, and two noise components on both sides (PLAN, L)
R10 = R / "results/revision_r10"; TN = {}
for s in V10:
    z = {}
    for m in ("s3", "s5", "s33", "s35", "c33", "c35", "o33", "o35"): r = [J(R10 / f"{s}_{m}_{k}.json") for k in (0, 1)]; assert not any(x["hit"] for x in r), (s, m); z[m] = max(x["lnz"] for x in r); spread[s, m] = abs(r[0]["lnz"] - r[1]["lnz"])
    TN[s] = z; ob = max(Z[s]["o"], Z[s]["o3"]); oa = max(Z[s]["o"], Z[s]["o3"], Z[s]["o5"], z["o33"], z["o35"]); c2 = max(z[m] for m in ("s33", "s35", "c33", "c35"))
    RI[s] |= {"s3": z["s3"] - ob, "m52": Db[s], "two": c2 - oa}
    r11 = []   # richer models with other noise (PLAN, N), seven shells
    for m in ("CA", "CH", "C3"):
        for q in ("5", "35"):
            r = [J(f) for f in sorted((R / "results/revision_r11").glob(f"{s}_{m}_{q}_?.json"))]
            if r: assert len(r) == 2 and not any(x["hit"] for x in r), (s, m, q); r11.append(max(x["lnz"] for x in r)); spread[s, m + q] = abs(r[0]["lnz"] - r[1]["lnz"])
    assert len(r11) in (0, 6); RICH11 = globals().setdefault("RICH11", {}); RICH11[s] = max(r11) - oa if r11 else None
    RI[s]["all"] = max(*r11, Z[s]["c3"], Z[s]["c5"], z["s3"], z["s5"], c2, *(RI[s][m] + ob for m in ("CA", "CH", "C3"))) - oa
print("richer with other noise minus best oscillator", RICH11); print("two noise terms", {s: {m: round(v, 1) for m, v in RI[s].items()} | {"o_gain": round(max(TN[s]["o33"], TN[s]["o35"]) - max(Z[s]["o3"], Z[s]["o5"]), 1), "c_gain": round(max(TN[s]["c33"], TN[s]["c35"]) - max(Z[s]["c3"], Z[s]["c5"]), 1)} for s in V10}); print("spread r10", max(v for (s, m), v in spread.items() if m in TN[V10[0]]))
SM = [J(f) for f in sorted((R10 / "sim22223").glob("*.json"))]; assert len(SM) == 40 and not any(x["hit"] for x in SM); _d = [x["D_all"] for x in SM]; six = [s for s in ("AFGL2688", "IRAS04296+3429", "IRAS07134+1005", "IRAS19500-1709", "IRAS22272+5435", "IRAS23304+6147")]
M |= {"TnSimN": str(len(_d)), "TnSimK": W(sum(x <= -5 for x in _d)), "TnSimKnum": str(sum(x <= -5 for x in _d)), "TnSimMin": f"{min(_d):.1f}", "TnSimRight": W(sum(x >= 5 for x in _d)), "SixMin": f"{min(-max(RI[s].values()) for s in six):.1f}", "TnStar": f"{-max(RI['IRAS22223+4327'].values()):.1f}"}
M["StarSpread"] = f"{spread['IRAS22223+4327', max(('s33', 's35', 'c33', 'c35'), key=lambda m: TN['IRAS22223+4327'][m])]:.1f}"; print("largest spread", max((v, k) for k, v in spread.items() if k[1] not in ("c3", "c5")), "best for 22223", max(("s33", "s35", "c33", "c35"), key=lambda m: TN["IRAS22223+4327"][m]))
M |= {"ZOne": f"{-RI['IRASZ02229+6208']['s3']:.1f}", "ZTwo": f"{-RI['IRASZ02229+6208']['two']:.1f}"}
M["StressFalseHiOne"] = f"{hi1(0, 100):.1f}"   # none of 100 simulated doublets, one-sided like the other upper limits
M["OtherSpread"] = f"{max(v for (s, m), v in spread.items() if m not in ('c3', 'c5')):.1f}"
from math import erf; _k = np.load(R / "results/revision_r2/posteriors/real_IRAS23304+6147_M2RN.npz")["samples"][:, 2]; M |= {"TailFifty": f"{100 * (_k < .02).mean():.1f}", "TailFiftyPrior": f"{100 * erf(.02 / .5 / 2 ** .5) / erf(2 / .5 / 2 ** .5):.1f}"}
rich = {s: max(v.values()) for s, v in RI.items()}; print("richer coherent models", {s: {m: round(x, 1) for m, x in v.items()} for s, v in RI.items()})
RN = {"CA": "varying amplitude", "CH": "harmonics", "C3": "three modes", "c3": "two modes"}
table("tab_r8_rich", "lrrrrrrrr", "Richer Coherent Models", "tab:rich", [["Target", "Two modes", "One mode", "Varying", "Harmonics", "Three modes", "Mat\\'ern-5/2", "Two noise", "Best of"], ["", "", "", "amplitude", "", "", "allowed", "terms", "all"]], [f"{tx(s)} & " + " & ".join(sg(RI[s][m]) for m in ("c3", "s3", "CA", "CH", "C3", "m52", "two", "all")) + " \\\\" for s in order if s in V10], "See text.", "\\footnotesize")
M["RichSpread"] = f"{max(v for (s, m), v in spread.items() if m in ('CA', 'CH', 'C3')):.1f}"; M["RichSpreadThree"] = f"{max(v for (s, m), v in spread.items() if m == 'C3'):.1f}"
for m, t in (("CH", "Harm"), ("C3", "Three")): v = [-RI[s][m] for s in V10]; M |= {f"RichAll{t}Min": f"{min(v):.1f}", f"RichAll{t}Max": f"{max(v):.1f}"}
gain = {s: Z[s]["o3"] - Z[s]["o"] for s in V10}; fast = [s for s in V10 if gain[s] >= 5]; M |= {"FastN": W(len(fast)), "FastNames": names(fast), "FastMin": f"{min(gain[s] for s in fast):.0f}", "FastMax": f"{max(gain[s] for s in fast):.0f}", "FastRest": f"{max(gain[s] for s in V10 if s not in fast):.1f}", "FastRhoMin": f"{min(F1[s, 'o3']['pct'][4][2] for s in fast):.0f}", "FastRhoMax": f"{max(F1[s, 'o3']['pct'][4][2] for s in fast):.0f}"}
# relative strength of noise and signal in the fitted doublets
for s in S12: k = key(s); M[f"RevRich{k}"] = f"{-rich[s]:.1f}" if s in rich else ""
# amplitude-period trend on the plotted values, ten shells
from scipy.stats import kendalltau
kt = kendalltau([P[s][2] for s in V10], [F1[s, "o3"]["pct"][0][2] for s in V10], method="exact"); M |= {"KenFreeTau": f"{kt.statistic:.2f}", "KenFreeP": f"{kt.pvalue:.2f}" if kt.pvalue >= .01 else f"{kt.pvalue:.3f}"}
# the five additional stars, free periods throughout
R4 = R / "results/revision_r4"; QF = {}; rows = []; fz = {}
for s in FIVE:
    z = Z[s]; a4 = z["o"] - z["3"]; n2 = max([z["3"], z["5"]] + [J(R4 / f"red2/{s}_{m}.json")["lnz"] for m in ("2OU", "M4M4", "M4M52")]); am = max(z["o"], z["o3"], z["o5"]) - n2; q, qn, p1, p2 = F1[s, "o"]["Q"], F1[s, "o3"]["Q"], F1[s, "o"]["pct"][1], F1[s, "o3"]["pct"][1]; fz[s] = klass(am); r = J(R4 / f"primary/{s}.json"); ur = "" if qn[4] <= r["baseline_yr"] * 365.25 / p2[2] / 6.4 else "$^{\\rm a}$"; l = J(R4 / f"chaos/{s}.json")["p"]; lq = J(D / f"quad/{s}.json")["p"]
    rows.append(f"{tx(s)} & {r['n_obs']} & {r['baseline_yr']:.2f} & {num(p2[2])} [{num(p2[0])}, {num(p2[4])}] & {sg(Dh[s])} & {sg(am)} & {sg(a4)} & {qn[2]:.1f} [{num(qn[0])}, {num(qn[4])}]{ur} & {r["baseline_yr"] * 365.25 / p2[2] / 6.4:.1f} & {q[2]:.1f} & {l:.3f} & {lq:.3f} & {fz[s]} \\\\")
    k = key(s); M |= {f"FvOM{k}": f"{a4:.1f}", f"FvOB{k}": f"{am:.1f}", f"FvP{k}": f"{p1[2]:.0f}", f"FvPN{k}": f"{p2[2]:.0f}", f"FvQ{k}": f"{q[2]:.1f}", f"FvQN{k}": f"{qn[2]:.1f}", f"FvQNLo{k}": f"{qn[0]:.1f}", f"FvQNHi{k}": num(qn[4])}
table("tab_r5_five", "lrrrrrrlrrrrl", "The Five Additional ZTF Stars", "tab:five", [["Target", "$N_{\\rm obs}$", "$T_{\\rm base}$", "$P$ [95\\%]", "Coherent${-}$osc.", "Osc.${-}$noise", "$M_2-M_4$", "$Q$ [$Q_{025}, Q_{95}$]", "$Q_{\\rm res}$", "$Q$ ($M_2$)", "$p$", "$p_{\\rm quad}$", "Class"], ["", "", "(yr)", "(d)", "(RN allowed)", "(best of each)", "", "", "", "", "", "", ""]], rows, "See text."); print("five", fz)

# ---------------------------------------------------------------- B. calibration
C = [J(f) for f in sorted((D / "calib").glob("*.json"))]; dc = np.array([c["D"] for c in C if c["kind"] == "coh"]); do = np.array([c["D"] for c in C if c["kind"] == "osc"]); hit = sum(c[m]["hit"] for c in C for m in ("c3", "o", "o3"))
n, no = len(dc), len(do); k = int((dc <= -5).sum()); g = int((dc >= 5).sum()); ko = int((do >= 5).sum()); go = int((do <= -5).sum())
M |= {"CalRNCohN": str(n), "CalRNCohFalse": str(k), "CalRNCohFalseHi": f"{hi1(k, n):.1f}", "CalRNCohFalsePct": f"{100 * k / n:.1f}", "CalRNCohRight": str(g), "CalRNCohRightPct": f"{100 * g / n:.0f}", "CalRNOscN": str(no), "CalRNOscFalse": str(ko), "CalRNOscFalseW": "none" if ko == 0 else W(ko), "CalRNOscFalseHi": f"{hi1(ko, no):.1f}", "CalRNOscRight": str(go), "CalRNOscRightPct": f"{100 * go / no:.0f}", "CalRNCohMin": f"{dc.min():.1f}", "CalRNHit": str(hit), "CalRNN": str(n + no), "CalRNFits": str(3 * (n + no))}
bad = [c for c in C if c["kind"] == "coh" and c["D"] <= -5]
print("false oscillators:", [(c["star"], round(c["D"], 1), {a: (round(v, 3) if isinstance(v, float) else v) for a, v in c["truth"].items()}) for c in bad])
by = {s: (sum(c["star"] == s and c["kind"] == "coh" for c in C), sum(c["star"] == s and c["kind"] == "coh" and c["D"] >= 5 for c in C), sum(c["star"] == s and c["kind"] == "coh" and c["D"] <= -5 for c in C)) for s in V10}; print("per star n/recovered/false", by)
for thr in (-3, -5, -7, -10): print("coherent truth D <=", thr, int((dc <= thr).sum()), "of", n)
frac = {s: float((np.sum(dc <= Dh[s]) + 1) / (n + 1)) for s in V10}; print("share of coherent simulations as extreme as the star", {s: round(v, 4) for s, v in frac.items()}); M["CalRNPmax"] = f"{100 * max(frac.values()):.1f}"

SP = ["IRAS05113+1347", "IRAS05341+0852"]; DN = [s for s in V10 if s not in SP]
for tag, G0 in (("Sparse", SP), ("Dense", DN)):
    x = np.array([c["D"] for c in C if c["kind"] == "coh" and c["star"] in G0]); k0 = int((x <= -5).sum()); M |= {f"Cal{tag}N": str(len(x)), f"Cal{tag}K": str(k0), f"Cal{tag}Pct": f"{100 * k0 / len(x):.0f}", f"Cal{tag}Hi": f"{hi1(k0, len(x)):.1f}", f"Cal{tag}Right": str(int((x >= 5).sum())), f"Cal{tag}RightPct": f"{100 * (x >= 5).mean():.0f}", f"Cal{tag}Min": f"{x.min():.1f}"}
sure = [s for s in DN if Dh[s] <= -5 and Db[s] <= -5 and rich[s] <= -5 and not any(c["star"] == s and c["kind"] == "coh" and c["D"] <= Dh[s] for c in C)]
M |= {"RevSureN": W(len(sure)), "RevSureNames": names(sure), "RevSureMin": f"{min(min(-Dh[s], -Db[s], -rich[s]) for s in sure):.1f}", "SureAllMin": f"{min(-RI[s]['all'] for s in sure):.1f}", "SureAllMax": f"{max(-RI[s]['all'] for s in sure):.1f}", "SureOneMin": f"{min(-RI[s]['s3'] for s in sure):.1f}", "SureOneMax": f"{max(-RI[s]['s3'] for s in sure):.1f}", "SureTwoMin": f"{min(-RI[s]['two'] for s in sure):.1f}", "SureTwoMax": f"{max(-RI[s]['two'] for s in sure):.1f}", "RevSureRichMin": f"{min(-rich[s] for s in sure):.1f}", "RevSureNoAfgl": W(len([s for s in sure if s != "AFGL2688"])), "RevSureMax": f"{max(-Dh[s] for s in sure):.1f}", "RevSureSimMin": f"{min(c['D'] for c in C if c['kind'] == 'coh' and c['star'] in sure):.1f}", "RevSureSimN": str(sum(c["kind"] == "coh" and c["star"] in sure for c in C)), "RevSureMainMin": f"{min(-Dh[s] for s in sure):.1f}"} | {f"RevDB{key(s)}": f"{-Db[s]:.1f}" for s in S12}
print("SURE", sure)

HD = [J(f) for f in (R8 / "hidden").glob("*.json")]; assert not any(h["hit"] for h in HD); hd_ = [h["c3"] - max(h["o"], h["o3"]) <= -5 for h in HD]; hb = [a and max(h["o"], h["o3"]) - max(h["3"], h["5"]) >= 5 for a, h in zip(hd_, HD)]
M |= {"HidN": str(len(HD)), "HidD": str(sum(hd_)), "HidBoth": str(sum(hb))}
CL = {}
for f in (R8 / "clip").glob("*.json"): x = J(f); assert not x["hit"]; CL.setdefault(x["star"], {}).setdefault(x["model"], []).append(x)
cz = {s: {m: max(x["lnz"] for x in v) for m, v in d.items()} for s, d in CL.items()}; cD = {s: z["c3"] - max(z["o"], z["o3"]) for s, z in cz.items()}; cO = {s: max(z["o"], z["o3"], z["o5"]) - max(z[m] for m in ("3", "5", "uu", "33", "35")) for s, z in cz.items()}
M |= {"ClipN": str(len(CL)), "ClipMax": str(max(d["o"][0]["removed"] for d in CL.values())), "ClipDMin": f"{min(-v for v in cD.values()):.1f}", "ClipDMax": f"{max(-v for v in cD.values()):.1f}"}; print("clipped", {s: (d["o"][0]["removed"], round(cD[s], 1), round(cO[s], 1), klass(cO[s]) == cls[s]) for s, d in CL.items()})

# ---------------------------------------------------------------- C. without the spline
rows = []; NS = {"o": "$M_2$", "o3": "$M_2$ + Mat\\'ern-3/2", "o5": "$M_2$ + Mat\\'ern-5/2", "ot": "$M_2$ + cubic trend", "o3t": "$M_2$ + Mat\\'ern-3/2 + cubic trend", "3": "Mat\\'ern-3/2", "5": "Mat\\'ern-5/2", "uu": "two Ornstein--Uhlenbeck", "33": "two Mat\\'ern-3/2", "35": "Mat\\'ern-3/2 + Mat\\'ern-5/2", "3t": "Mat\\'ern-3/2 + cubic trend", "33t": "two Mat\\'ern-3/2 + cubic trend"}
NS |= {"o33": "$M_2$ + two Mat\\'ern-3/2", "o35": "$M_2$ + Mat\\'ern-3/2 + Mat\\'ern-5/2", "o33t": "$M_2$ + two Mat\\'ern-3/2 + cubic trend", "333": "three Mat\\'ern-3/2", "335": "two Mat\\'ern-3/2 + Mat\\'ern-5/2", "333t": "three Mat\\'ern-3/2 + cubic trend"}
NS = dict(sorted(NS.items(), key=lambda kv: (kv[0][0] != "o", len(kv[0]))))
ns = {s: {m: J(D / f"nospline/{s}_{m}_0.json") for m in [*NS, "c3"]} for s in ("IRAS19500-1709", "IRAS05113+1347")}
top = {s: max(v["lnz"] for m, v in ns[s].items() if m[0] in "35u") for s in ns}
for m, lab in NS.items():
    c = []
    for s in ns: r = ns[s][m]; assert not r["hit"]; c += [sg(r["lnz"] - top[s])] + ([num(r["pct"][1][2]), f"{r['Q'][2]:.1f} [{num(r['Q'][0])}, {num(r['Q'][5])}]"] if m[0] == "o" else ["\\nodata", "\\nodata"])
    rows.append(("\\hline\n" if m == next(q for q in NS if q[0] != "o") else "") + f"{lab} & " + " & ".join(c) + " \\\\")
table("tab_r5_nospline", "lrrlrrl", "Oscillation and Slow Variation Fitted Together, Without the Spline", "tab:nospline", [["Model", "$\\Delta\\ln Z$", "$P$ (d)", "$Q$ [95\\%]", "$\\Delta\\ln Z$", "$P$ (d)", "$Q$ [95\\%]"], ["", "(19500$-$1709)", "", "", "(05113+1347)", "", ""]], rows, "Only a straight line per band was removed. $\\Delta\\ln Z$ is relative to the best model without an oscillation. Columns 2--4 are for IRAS~19500$-$1709 and columns 5--7 for IRAS~05113+1347. Periods are free over 15--250~d.", "\\footnotesize")
for s in ns:
    k = key(s); best = max((m for m in ns[s] if m[0] == "o"), key=lambda m: ns[s][m]["lnz"]); r = ns[s][best]; M |= {f"NoSpl{k}": f"{r['lnz'] - top[s]:.1f}", f"NoSplP{k}": f"{r['pct'][1][2]:.1f}", f"NoSplQ{k}": f"{r['Q'][2]:.1f}", f"NoSplQLo{k}": f"{r['Q'][0]:.1f}", f"NoSplQHi{k}": num(r["Q"][5]), f"NoSplCoh{k}": f"{ns[s]['c3']['lnz'] - max(ns[s]['o']['lnz'], ns[s]['o3']['lnz']):+.1f}"}; print("no spline", s, best, M[f"NoSpl{k}"], {m: round(v["lnz"] - top[s], 1) for m, v in ns[s].items()})

# ---------------------------------------------------------------- D. drift
rows = []; dr = {s: (J(D / f"drift/{s}_od3_0.json"), J(D / f"drift/{s}_o3_0.json")) for s in V10}; dz = {}
for s in [s for s in order if s in V10]:
    a, b0 = dr[s]; assert not a["hit"]; q = a["pct"][3]; dz[s] = a["lnz"] - b0["lnz"]; k = key(s); M |= {f"DrLo{k}": f"{q[0]:+.2f}".replace("+", "+"), f"DrHi{k}": f"{q[4]:+.2f}", f"DrMed{k}": f"{q[2]:+.2f}"}
    rows.append(f"{tx(s)} & {num(a['pct'][1][2])} & {sg(q[2], 2)} & [{sg(q[0], 2)}, {sg(q[4], 2)}] & {sg(dz[s])} \\\\")
table("tab_r5_drift", "lrrcr", "Period Drift from the Drifting Oscillator", "tab:a8", [["Star", "$P$ (d)", "$\\dot{P}_{50}$", "95\\% interval", "$\\Delta\\ln Z$ (drift${-}$no drift)"]], rows, "$\\dot{P}$ in d\\,yr$^{-1}$, with a uniform prior on $[-6, 6]$ and the period free over 15--250~d. The last column compares the drifting oscillator with $M_{2,\\rm RN}$; negative values mean that no drift is needed.", "\\footnotesize")
X = [J(f) for f in sorted((D / "driftcal").glob("*.json"))]; cov = lambda L: sum(x["pct"][3][0] <= x["pdot"] <= x["pct"][3][4] for x in L); pr = [x for x in X if x["prior_draw"]]; fx = [x for x in X if not x["prior_draw"]]; ez = lambda L: sum(x["pct"][3][0] > 0 or x["pct"][3][4] < 0 for x in L)
M |= {"DrCalN": str(len(X)), "DrCalPriorN": str(len(pr)), "DrCalPriorK": str(cov(pr)), "DrCalFixN": str(len(fx)), "DrCalFixK": str(cov(fx)), "DrDlnzMin": f"{min(dz.values()):.1f}", "DrDlnzMax": f"{max(dz.values()):+.1f}", "DrWidth": f"{np.median([x['pct'][3][4] - x['pct'][3][0] for x in X]):.1f}", "DrEdge": W(sum(max(abs(dr[s][0]["pct"][3][0]), abs(dr[s][0]["pct"][3][4])) > 5.5 for s in V10)), "DrNZero": W(sum(dr[s][0]["pct"][3][0] > 0 or dr[s][0]["pct"][3][4] < 0 for s in V10))}
for v, t in ((0., "Zero"), (-1., "One"), (-2., "Two"), (-4., "Four")): L = [x for x in fx if x["pdot"] == v]; M |= {f"DrDet{t}K": str(ez(L)), f"DrDet{t}N": str(len(L))}
print("drift", {s: [round(v, 2) for v in dr[s][0]["pct"][3]] + [round(dz[s], 1)] for s in V10}); print("drift hits", sum(x["hit"] for x in X))

# ---------------------------------------------------------------- E. quadratic-only nonlinearity test
QD = {s: J(D / f"quad/{s}.json") for s in S12 + FIVE if (D / f"quad/{s}.json").exists()}; QD = {s: v for s, v in QD.items() if v["testable"]}; pv = sorted((v["p"], s) for s, v in QD.items()); sig = []
for i, (v, s) in enumerate(pv):
    if v * (len(pv) - i) > .05: break
    sig.append(s)
sh = [s for s in V10 if s in QD]; low = [s for s in sh if QD[s]["p"] <= .0505]; M |= {"QuadN": str(len(QD)), "QuadShN": W(len(sh)), "QuadShLow": W(len(low))}
print("quad", {s: (v["n_used"], round(v["T"], 1), round(v["p"], 3), v["power"]["rsct"]["power"]) for s, v in QD.items()}, "Holm", sig, "low", low)
LT = []
for s in order:
    v = J(R / f"results/revision_r2/chaos/{s}.json"); LT.append(f"{tx(s)} & {v['n_used']} & " + (f"{v['T']:.1f} & {v['crit95']:.1f} & {v['p']:.3f} & {QD[s]['p']:.3f} & {v['power']['rsct']['power']:.2f} & {v['power']['roessler']['power']:.2f}" if v["testable"] else " & ".join(["\\nodata"] * 6)) + " \\\\")
table("tab_r5_linearity", "lrrrrrrr", "Test for Nonlinear Dynamics", "tab:lin", [["Target", "$n$", "$T$", "95\\% null", "$p$", "$p_{\\rm quad}$", "Power (R Sct)", "Power (R\\\"ossler)"]], LT, "See text.", "\\footnotesize")
for s in fast: M[f"ChaosQ{key(s)}"] = f"{J(R / f'results/revision_r2/chaos/{s}.json')['theta'][2]:.1f}"
M["QuadHolm"] = names(sig) if sig else "none"
# noise carried by the R Sct control
rs = pd.read_csv(R / "data/raw/aavso_rsct/rsct_visual_3day.csv"); M |= {"RsctErr": f"{rs.err.median():.2f}", "RsctRms": f"{rs.mag.std():.2f}", "RsctNoisePct": f"{100 * rs.err.median() / rs.mag.std():.0f}"}
(R / "paper/macros_r5.tex").write_text("% generated by scripts/r5_macros.py\n" + "".join(f"\\newcommand{{\\{a}}}{{{b}}}\n" for a, b in M.items()), encoding="utf-8", newline="\n")
if (TAB / "tabA2_stress_grid.tex").exists():   # older LaTeX tables, only with the manuscript
    t = (TAB / "tabA2_stress_grid.tex").read_text(encoding="utf-8"); u = t.replace("04 = IRAS~04296+3429 (16.96~yr)", "04 = IRAS~04296+3429 (its two ZTF bands, 7.54~yr)"); assert u != t; (TAB / "tab_r5_stress.tex").write_text(u, encoding="utf-8", newline="\n")

L = (TAB / "tab2_ladder.tex").read_text(encoding="utf-8") if (TAB / "tab2_ladder.tex").exists() else "\\startdata \\enddata"; h, b = L.split("\\startdata"); b, e = b.split("\\enddata"); out = []
for ln in b.strip().split("\n"): out.append(ln if ln.startswith("\\hline") else " & ".join(c.strip() for c in ln.replace("\\\\", "").split("&")[:8]).replace("$^{\\rm a}$", "") + " \\\\")
out = [ln for ln in out if not ln.startswith("\\hline")]
if (TAB / "tab2_ladder.tex").exists(): table("tab_r5_ladder", "lrrrrrrr", "Evidence Without Red Noise in the Coherent Models, and With Narrow Period Windows", "tab:cool_bayes", [["Target", "$\\Delta\\ln Z$", "$\\Delta\\ln Z$", "$\\Delta\\ln Z$", "$\\Delta\\ln Z$", "$Q_{50}$ [$Q_{025}, Q_{95}$]", "$Q_{\\rm res}$", "$\\sigma_{50}$ [95\\% CI]"], ["", "($M_1-M_2$)", "($M_{1,\\mathrm{AM}}-M_2$)", "($M_{1,H}-M_2$)", "($M_2-M_4$)", "", "", "(mag)"]], out, "See text.")

# ---------------------------------------------------------------- figures
BLUE, OR, GR = "#2b5c9e", "#d07a1f", "#9a9a9a"; MK = {"Oscillator": "o", "Undecided": "D", "Noise": "X"}
fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.9), gridspec_kw=dict(width_ratios=[1.25, 1]), sharey=True); yy = {s: i for i, s in enumerate(order[::-1])}; rng = np.random.default_rng(0); a = ax[0]
dsp, ddn = (np.array([c['D'] for c in C if c['kind'] == 'coh' and (c['star'] in SP) == q]) for q in (True, False))
for v, y0, c in ((ddn, len(order) + 2.7, '#5a5a5a'), (dsp, len(order) + 1.5, '#5a5a5a'), (do, len(order) + .3, OR)): a.scatter(np.clip(v, -400, 400), y0 + rng.uniform(-.38, .38, len(v)), s=3, color=c, alpha=.6, lw=0)
for s in order: a.plot(Dh[s], yy[s], "D", color=BLUE, ms=5)
a.axvline(0, color="k", lw=.7); [x.axvspan(-5, 5, color=GR, alpha=.15, lw=0) for x in ax]; a.set_xscale("symlog", linthresh=10); a.set_xlim(-400, 400); a.set_xticks([-100, -10, -5, 0, 5, 10, 100]); a.set_xticklabels(["\u2212100", "\u221210", "\u22125", "0", "5", "10", "100"], fontsize=7); a.minorticks_off()
a.set_yticks([*range(len(order)), len(order) + .3, len(order) + 1.5, len(order) + 2.7]); a.set_yticklabels([pl(s) for s in order[::-1]] + ["Simulated oscillators", "Simulated beating, ~100 epochs", "Simulated beating, \u2265300 epochs"], fontsize=7); a.set_xlabel("$\\Delta\\ln Z$, coherent doublet \u2212 oscillator"); a.set_title("(a) Red noise in both models", fontsize=8, loc="left"); a.axhline(len(order) - .4, color=GR, lw=.6)
a = ax[1]
for s in order: a.plot(max(on[s], -34), yy[s], "o", color=BLUE, ms=4.5)
a.axvline(0, color="k", lw=.7); a.set_xlim(-36, 48); a.set_xlabel("$\\Delta\\ln Z$, best oscillator \u2212 best noise model"); a.set_title("(b) Is there an oscillation?", fontsize=8, loc="left")
fig.tight_layout(w_pad=1); fig.savefig(FIG / "fig_r5_evidence.pdf"); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.1)); a, b = ax
for s in V10:
    x = F1[s, "o3"]["pct"]; c = BLUE if cls[s] == "Oscillator" else GR; fc = c if cls[s] == "Oscillator" else "white"; mk = MK[cls[s]]
    a.errorbar(x[1][2], x[0][2], xerr=[[x[1][2] - x[1][0]], [x[1][4] - x[1][2]]], yerr=[[x[0][2] - x[0][0]], [x[0][4] - x[0][2]]], fmt=mk, color=c, mfc=fc, ms=5, lw=.8)
    q = Q[s]; b.errorbar(NC[s], q[2], yerr=[[q[2] - q[0]], [q[4] - q[2]]], fmt=mk, color=c, mfc=fc if res[s] else "white", ms=5, lw=.9, capsize=2)
    if not res[s]: b.plot(NC[s], q[4], "^", color=c, ms=4)
a.set_xscale("log"); a.set_yscale("log"); a.minorticks_off(); a.set_xticks([15, 30, 60, 120, 250]); a.set_xticklabels(["15", "30", "60", "120", "250"]); a.set_yticks([.01, .03, .1, .3]); a.set_yticklabels(["0.01", "0.03", "0.1", "0.3"]); a.set_xlabel("Period $P$ (d)"); a.set_ylabel("rms amplitude $\\sigma$ (mag)"); a.set_title("(a) Amplitude", fontsize=8, loc="left")
g = np.linspace(14, 180, 100); b.plot(g, g / 6.4, "--", color="#b3261e", lw=1.1); b.axhline(.5, color=GR, ls=":", lw=1); b.set_xscale("log"); b.set_yscale("log"); b.minorticks_off(); b.set_xticks([15, 30, 60, 120]); b.set_xticklabels(["15", "30", "60", "120"]); b.set_yticks([.5, 1, 2, 5, 10, 20]); b.set_yticklabels(["0.5", "1", "2", "5", "10", "20"]); b.set_xlabel("Cycles observed, $T_{\\rm base}/P$"); b.set_ylabel("Quality factor $Q$"); b.set_title("(b) Damping", fontsize=8, loc="left")
h = [plt.Line2D([], [], marker="o", color=BLUE, ls=""), plt.Line2D([], [], marker="D", color=GR, mfc="white", ls=""), plt.Line2D([], [], color="#b3261e", ls="--")]
fig.legend(h, ["Oscillator", "Undecided", "Resolution limit"], loc="lower center", ncol=3, frameon=False, fontsize=7.5); fig.tight_layout(w_pad=1.5, rect=(0, .06, 1, 1)); fig.savefig(FIG / "fig_r5_damping.pdf"); plt.close(fig)
for a, b in M.items(): print(a, b, end="; ")
print(); print({s: (cls[s], round(on[s], 1), round(o4[s], 1), round(omin[s], 1), round(Dh[s], 1), round(Db[s], 1), round(NC[s]), res[s]) for s in S12})

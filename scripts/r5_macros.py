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
two = pd.read_csv(R / "results/validation_v38_final/m4_2ou_osc6.csv").set_index("canon"); nul = {}
for s in S12:   # noise evidences: the two Matern kernels here, the Ornstein-Uhlenbeck ones from the earlier fits (no period enters them)
    z = dict(Z[s]); nul[s] = {"3": z["3"], "5": z["5"]}
    if s in two.index: nul[s] |= {"OU": two.lnz_M2_locked[s] - two.dlnz_M2_M4_OU[s], "2OU": two.lnz_M4_2OU[s]}
nul["IRAS07134+1005"]["2OU"] = 1162.137
o4 = {s: Z[s]["o"] - Z[s]["3"] for s in S12}; omin = {s: Z[s]["o"] - max(nul[s].values()) for s in S12}
cls = {s: ("Osc. (R)" if omin[s] >= 5 else "Osc. (K)") if o4[s] >= 5 else "Noise" if o4[s] <= -5 else "Undecided" for s in S12}
Q = {s: F1[s, "o"]["Q"] for s in S12}; QN = {s: F1[s, "o3"]["Q"] for s in S12}; P = {s: F1[s, "o"]["pct"][1] for s in S12}
T = {s: float(COOL.baseline_d[s]) for s in S12}; NC = {s: T[s] / P[s][2] for s in S12}; QR = {s: NC[s] / 6.4 for s in S12}; res = {s: Q[s][4] <= QR[s] for s in S12}
order = sorted(V10, key=lambda s: (["Osc. (R)", "Osc. (K)", "Undecided", "Noise"].index(cls[s]), -o4[s])) + S12[10:]
rows = []; prev = None
for s in order:
    g = cls[s] if s in V10 else "survey"; rule = "\\hline\n" if prev and g != prev else ""; prev = g
    rows.append(rule + f"{tx(s)} & {num(P[s][2])} [{num(P[s][0])}, {num(P[s][4])}] & {NC[s]:.0f} & {sg(Dh[s])} & {sg(o4[s])} & {sg(omin[s])} & {Q[s][2]:.2f} [{Q[s][0]:.2f}, {Q[s][4]:.2f}]{'' if res[s] else '$^{\\rm a}$'} & {QR[s]:.1f} & {'\\nodata' if cls[s] == 'Noise' else f'{QN[s][2]:.1f} [{num(QN[s][0])}, {num(QN[s][5])}]'} & {cls[s]} \\\\")
H = ["Target", "$P$ [95\\%]", "$N_{\\rm cyc}$", "Coherent${-}$osc.", "Osc.${-}$noise", "Osc.${-}$noise", "$Q$ [$Q_{025}, Q_{95}$]", "$Q_{\\rm res}$", "$Q_{\\rm RN}$ [95\\%]", "Class"]
H2 = ["", "(d)", "", "(red noise in both)", "($M_2{-}M_4$)", "(best noise)", "", "", "", ""]
hd = lambda h: " & ".join(f"\\colhead{{{x}}}" for x in h)
NOTE = "All fits leave the periods free over 15--250~d. Differences are in $\\ln Z$. ``Coherent${-}$osc.''\\ is $\\ln Z_{M_{1,\\rm RN}} - \\max(\\ln Z_{M_2}, \\ln Z_{M_{2,\\rm RN}})$, in which both hypotheses include red noise; negative values favor the oscillator. ``Best noise'' is the most competitive of the red-noise kernels tested for that star. $N_{\\rm cyc} = T_{\\rm base}/P$ and $Q_{\\rm res} = 0.16\\,N_{\\rm cyc}$. $Q$ is from $M_2$ and $Q_{\\rm RN}$ from the oscillator with red noise. Osc.~(R): oscillator preferred by at least 5 over every noise kernel; Osc.~(K): over Mat\\'ern-3/2 noise only; Undecided: $|\\ln Z_{M_2} - \\ln Z_{M_4}| < 5$. $^{\\rm a}$Upper end of $Q$ unresolved ($Q_{95} > Q_{\\rm res}$)."
def table(name, cols, cap, lab, heads, body, note, size="\\scriptsize"):
    (TAB / f"{name}.tex").write_text(f"\\begin{{deluxetable*}}{{{cols}}}\n\\tablecaption{{{cap}\\label{{{lab}}}}}\n\\tablewidth{{0pt}}\n\\tabletypesize{{{size}}}\n\\tablehead{{\n" + " \\\\\n".join(hd(h) for h in heads) + "\n}\n\\startdata\n" + "\n".join(body) + f"\n\\enddata\n\\tablecomments{{{note}}}\n\\end{{deluxetable*}}\n", encoding="utf-8", newline="\n")
table("tab_r5_main", "lrrrrrlrll", "Main Results for the Twelve Stars", "tab:main", [H, H2], rows, NOTE)
osc = [s for s in S12 if cls[s].startswith("Osc")]; rob = [s for s in osc if cls[s] == "Osc. (R)"]; sen = [s for s in osc if cls[s] == "Osc. (K)"]; und = [s for s in V10 if cls[s] == "Undecided"]
names = lambda L: (", ".join(tx(s).replace(" ", "~") for s in sorted(L)[:-1]) + (", and " if len(L) > 2 else " and ") + tx(sorted(L)[-1]).replace(" ", "~")) if len(L) > 1 else tx(L[0]).replace(" ", "~")
W = lambda n: "zero one two three four five six seven eight nine ten eleven twelve".split()[n] if n <= 12 else str(n)
a = [-Dh[s] for s in V10]; b = [-Db[s] for s in V10]; f = [-Dh[s] for s in FIVE]; fb = [-Db[s] for s in FIVE]
M |= {"RevCohMin": f"{min(a):.1f}", "RevCohMax": f"{max(a):.1f}", "RevCohBothMin": f"{min(b):.1f}", "RevCohBothMax": f"{max(b):.1f}", "RevCohMinName": tx(V10[int(np.argmin(a))]).replace(" ", "~"), "RevCohNPass": W(sum(x >= 5 for x in a)), "RevCohBothNPass": W(sum(x >= 5 for x in b)),
      "RevFiveMin": f"{min(f):.1f}", "RevFiveMax": f"{max(f):.1f}", "RevFiveNPass": W(sum(x >= 5 for x in f)), "RevSpread": f"{max(spread.values()):.1f}", "RevNOsc": W(len(osc)), "RevNRob": W(len(rob)), "RevNSen": W(len(sen)), "RevNUnd": W(len(und)), "RevOscNames": names(osc), "RevRobNames": names(rob), "RevSenNames": names(sen), "RevUndNames": names(und),
      "RevOscMin": f"{min(o4[s] for s in osc):.1f}", "RevOscMax": f"{max(o4[s] for s in osc):.1f}", "RevRobMin": f"{min(omin[s] for s in rob):.1f}", "RevMinEss": f"{min(x['ess'] for x in F1.values()):.0f}"}
rq = [s for s in osc if res[s]]; uq = [s for s in osc if not res[s]]; M |= {"RevNRes": W(len(rq)), "RevResQMin": f"{min(Q[s][2] for s in rq):.2f}", "RevResQMax": f"{max(Q[s][2] for s in rq):.2f}", "RevUnresNames": names(uq), "RevCycMin": f"{min(Q[s][2] for s in rq) / np.pi:.1f}", "RevCycMax": f"{max(Q[s][2] for s in rq) / np.pi:.1f}"}
for s in S12:
    k = key(s); M |= {f"RevD{k}": f"{abs(Dh[s]):.1f}", f"RevOM{k}": f"{o4[s]:+.1f}", f"RevOB{k}": f"{omin[s]:.1f}", f"RevQ{k}": f"{Q[s][2]:.2f}", f"RevQLo{k}": f"{Q[s][0]:.1f}", f"RevQNF{k}": f"{Q[s][4]:.1f}", f"RevQres{k}": f"{QR[s]:.1f}", f"RevQN{k}": f"{QN[s][2]:.2f}", f"RevP{k}": f"{P[s][2]:.1f}"}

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
sure = [s for s in DN if Dh[s] <= -5 and Db[s] <= -5 and not any(c["star"] == s and c["kind"] == "coh" and c["D"] <= Dh[s] for c in C)]
M |= {"RevSureN": W(len(sure)), "RevSureNames": names(sure), "RevSureMin": f"{min(min(-Dh[s], -Db[s]) for s in sure):.1f}", "RevSureMax": f"{max(-Dh[s] for s in sure):.1f}", "RevSureSimMin": f"{min(c['D'] for c in C if c['kind'] == 'coh' and c['star'] in sure):.1f}", "RevSureSimN": str(sum(c["kind"] == "coh" and c["star"] in sure for c in C)), "RevSureMainMin": f"{min(-Dh[s] for s in sure):.1f}"} | {f"RevDB{key(s)}": f"{-Db[s]:.1f}" for s in S12}
print("SURE", sure)

# ---------------------------------------------------------------- C. without the spline
rows = []; NS = {"o": "$M_2$", "o3": "$M_2$ + Mat\\'ern-3/2", "o5": "$M_2$ + Mat\\'ern-5/2", "ot": "$M_2$ + cubic trend", "o3t": "$M_2$ + Mat\\'ern-3/2 + cubic trend", "3": "Mat\\'ern-3/2", "5": "Mat\\'ern-5/2", "uu": "two Ornstein--Uhlenbeck", "33": "two Mat\\'ern-3/2", "35": "Mat\\'ern-3/2 + Mat\\'ern-5/2", "3t": "Mat\\'ern-3/2 + cubic trend", "33t": "two Mat\\'ern-3/2 + cubic trend"}
ns = {s: {m: J(D / f"nospline/{s}_{m}_0.json") for m in [*NS, "c3"]} for s in ("IRAS19500-1709", "IRAS05113+1347")}
top = {s: max(v["lnz"] for m, v in ns[s].items() if m[0] in "35u") for s in ns}
for m, lab in NS.items():
    c = []
    for s in ns: r = ns[s][m]; assert not r["hit"]; c += [sg(r["lnz"] - top[s])] + ([num(r["pct"][1][2]), f"{r['Q'][2]:.1f} [{num(r['Q'][0])}, {num(r['Q'][5])}]"] if m[0] == "o" else ["\\nodata", "\\nodata"])
    rows.append(("\\hline\n" if m == "3" else "") + f"{lab} & " + " & ".join(c) + " \\\\")
table("tab_r5_nospline", "lrrlrrl", "Oscillation and Slow Variation Fitted Together, Without the Spline", "tab:nospline", [["Model", "$\\Delta\\ln Z$", "$P$ (d)", "$Q$ [95\\%]", "$\\Delta\\ln Z$", "$P$ (d)", "$Q$ [95\\%]"]], rows, "Only a straight line per band was removed. $\\Delta\\ln Z$ is relative to the best model without an oscillation. Columns 2--4 are for IRAS~19500$-$1709 and columns 5--7 for IRAS~05113+1347. Periods are free over 15--250~d.", "\\footnotesize")
for s in ns:
    k = key(s); best = max((m for m in ns[s] if m[0] == "o"), key=lambda m: ns[s][m]["lnz"]); r = ns[s][best]; M |= {f"NoSpl{k}": f"{r['lnz'] - top[s]:.1f}", f"NoSplP{k}": f"{r['pct'][1][2]:.1f}", f"NoSplQ{k}": f"{r['Q'][2]:.1f}", f"NoSplQLo{k}": f"{r['Q'][0]:.1f}", f"NoSplQHi{k}": num(r["Q"][5]), f"NoSplCoh{k}": f"{ns[s]['c3']['lnz'] - max(ns[s]['o']['lnz'], ns[s]['o3']['lnz']):+.1f}"}; print("no spline", s, best, M[f"NoSpl{k}"], {m: round(v["lnz"] - top[s], 1) for m, v in ns[s].items()})

# ---------------------------------------------------------------- D. drift
rows = []; dr = {s: (J(D / f"drift/{s}_od_0.json"), J(D / f"drift/{s}_o_0.json")) for s in S12}; dz = {}
for s in order:
    a, b0 = dr[s]; assert not a["hit"]; q = a["pct"][3]; dz[s] = a["lnz"] - b0["lnz"]; k = key(s); M |= {f"DrLo{k}": f"{q[0]:+.2f}".replace("+", "+"), f"DrHi{k}": f"{q[4]:+.2f}", f"DrMed{k}": f"{q[2]:+.2f}"}
    rows.append(f"{tx(s)} & {num(a['pct'][1][2])} & {sg(q[2], 2)} & [{sg(q[0], 2)}, {sg(q[4], 2)}] & {sg(dz[s])} \\\\")
table("tab_r5_drift", "lrrcr", "Period Drift from the Drifting Oscillator", "tab:a8", [["Star", "$P$ (d)", "$\\dot{P}_{50}$", "95\\% interval", "$\\Delta\\ln Z_{M_{2,\\dot P}-M_2}$"]], rows, "$\\dot{P}$ in d\\,yr$^{-1}$, with a uniform prior on $[-6, 6]$ and the period free over 15--250~d. The last column compares the drifting oscillator with $M_2$; negative values mean that no drift is needed.", "\\footnotesize")
X = [J(f) for f in sorted((D / "driftcal").glob("*.json"))]; cov = lambda L: sum(x["pct"][3][0] <= x["pdot"] <= x["pct"][3][4] for x in L); pr = [x for x in X if x["prior_draw"]]; fx = [x for x in X if not x["prior_draw"]]; ez = lambda L: sum(x["pct"][3][0] > 0 or x["pct"][3][4] < 0 for x in L)
M |= {"DrCalN": str(len(X)), "DrCalPriorN": str(len(pr)), "DrCalPriorK": str(cov(pr)), "DrCalFixN": str(len(fx)), "DrCalFixK": str(cov(fx)), "DrDlnzMin": f"{min(dz.values()):.1f}", "DrDlnzMax": f"{max(dz.values()):+.1f}", "DrWidth": f"{np.median([x['pct'][3][4] - x['pct'][3][0] for x in X]):.1f}", "DrEdge": W(sum(max(abs(dr[s][0]["pct"][3][0]), abs(dr[s][0]["pct"][3][4])) > 5.5 for s in S12)), "DrNZero": W(sum(dr[s][0]["pct"][3][0] > 0 or dr[s][0]["pct"][3][4] < 0 for s in S12))}
for v, t in ((0., "Zero"), (-1., "One"), (-2., "Two"), (-4., "Four")): L = [x for x in fx if x["pdot"] == v]; M |= {f"DrDet{t}K": str(ez(L)), f"DrDet{t}N": str(len(L))}
print("drift", {s: [round(v, 2) for v in dr[s][0]["pct"][3]] + [round(dz[s], 1)] for s in S12}); print("drift hits", sum(x["hit"] for x in X))

# ---------------------------------------------------------------- E. quadratic-only nonlinearity test
QD = {s: J(D / f"quad/{s}.json") for s in S12 + FIVE if (D / f"quad/{s}.json").exists()}; QD = {s: v for s, v in QD.items() if v["testable"]}; pv = sorted((v["p"], s) for s, v in QD.items()); sig = []
for i, (v, s) in enumerate(pv):
    if v * (len(pv) - i) > .05: break
    sig.append(s)
sh = [s for s in V10 if s in QD]; low = [s for s in sh if QD[s]["p"] <= .0505]; M |= {"QuadN": str(len(QD)), "QuadShN": W(len(sh)), "QuadShLow": W(len(low))}
print("quad", {s: (v["n_used"], round(v["T"], 1), round(v["p"], 3), v["power"]["rsct"]["power"]) for s, v in QD.items()}, "Holm", sig, "low", low)
M["QuadHolm"] = names(sig) if sig else "none"
# noise carried by the R Sct control
rs = pd.read_csv(R / "data/raw/aavso_rsct/rsct_visual_3day.csv"); M |= {"RsctErr": f"{rs.err.median():.2f}", "RsctRms": f"{rs.mag.std():.2f}", "RsctNoisePct": f"{100 * rs.err.median() / rs.mag.std():.0f}"}
(R / "paper/macros_r5.tex").write_text("% generated by scripts/r5_macros.py\n" + "".join(f"\\newcommand{{\\{a}}}{{{b}}}\n" for a, b in M.items()), encoding="utf-8", newline="\n")
if (TAB / "tabA2_stress_grid.tex").exists():   # older LaTeX tables, only with the manuscript
    t = (TAB / "tabA2_stress_grid.tex").read_text(encoding="utf-8"); u = t.replace("04 = IRAS~04296+3429 (16.96~yr)", "04 = IRAS~04296+3429 (its two ZTF bands, 7.54~yr)"); assert u != t; (TAB / "tab_r5_stress.tex").write_text(u, encoding="utf-8", newline="\n")

L = (TAB / "tab2_ladder.tex").read_text(encoding="utf-8") if (TAB / "tab2_ladder.tex").exists() else "\\startdata \\enddata"; h, b = L.split("\\startdata"); b, e = b.split("\\enddata"); out = []
for ln in b.strip().split("\n"): out.append(ln if ln.startswith("\\hline") else " & ".join(c.strip() for c in ln.replace("\\\\", "").split("&")[:8]).replace("$^{\\rm a}$", "") + " \\\\")
out = [ln for ln in out if not ln.startswith("\\hline")]
table("tab_r5_ladder", "lrrrrrrr", "Evidence Without Red Noise in the Coherent Models, and With Narrow Period Windows", "tab:cool_bayes", [["Target", "$\\Delta\\ln Z$", "$\\Delta\\ln Z$", "$\\Delta\\ln Z$", "$\\Delta\\ln Z$", "$Q_{50}$ [$Q_{025}, Q_{95}$]", "$Q_{\\rm res}$", "$\\sigma_{50}$ [95\\% CI]"], ["", "($M_1-M_2$)", "($M_{1,\\mathrm{AM}}-M_2$)", "($M_{1,H}-M_2$)", "($M_2-M_4$)", "", "", "(mag)"]], out, "See text.")

# ---------------------------------------------------------------- figures
BLUE, OR, GR = "#2b5c9e", "#d07a1f", "#9a9a9a"; MK = {"Osc. (R)": "o", "Osc. (K)": "s", "Undecided": "D", "Noise": "X"}
fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.9), gridspec_kw=dict(width_ratios=[1.25, 1]), sharey=True); yy = {s: i for i, s in enumerate(order[::-1])}; rng = np.random.default_rng(0); a = ax[0]
dsp, ddn = (np.array([c['D'] for c in C if c['kind'] == 'coh' and (c['star'] in SP) == q]) for q in (True, False))
for v, y0, c in ((ddn, len(order) + 2.7, '#5a5a5a'), (dsp, len(order) + 1.5, '#5a5a5a'), (do, len(order) + .3, OR)): a.scatter(np.clip(v, -400, 400), y0 + rng.uniform(-.38, .38, len(v)), s=3, color=c, alpha=.6, lw=0)
for s in order: a.plot(Dh[s], yy[s], "D", color=BLUE, ms=5)
a.axvline(0, color="k", lw=.7); [x.axvspan(-5, 5, color=GR, alpha=.15, lw=0) for x in ax]; a.set_xscale("symlog", linthresh=10); a.set_xlim(-400, 400); a.set_xticks([-100, -10, -5, 0, 5, 10, 100]); a.set_xticklabels(["\u2212100", "\u221210", "\u22125", "0", "5", "10", "100"], fontsize=7); a.minorticks_off()
a.set_yticks([*range(len(order)), len(order) + .3, len(order) + 1.5, len(order) + 2.7]); a.set_yticklabels([pl(s) for s in order[::-1]] + ["Simulated oscillators", "Simulated beating, ~100 epochs", "Simulated beating, \u2265300 epochs"], fontsize=7); a.set_xlabel("$\\Delta\\ln Z$, coherent doublet \u2212 oscillator"); a.set_title("(a) Red noise in both models", fontsize=8, loc="left"); a.axhline(len(order) - .4, color=GR, lw=.6)
a = ax[1]
for s in order: a.plot(max(o4[s], -30), yy[s] + .13, "o", color=BLUE, ms=4.5); a.plot(max(omin[s], -30), yy[s] - .13, "x", color="k", ms=5, mew=1.2)
a.axvline(0, color="k", lw=.7); a.set_xlim(-16, 52); a.set_xlabel("$\\Delta\\ln Z$, oscillator \u2212 noise"); a.set_title("(b) Is there an oscillation?", fontsize=8, loc="left"); a.legend([plt.Line2D([], [], marker="o", color=BLUE, ls=""), plt.Line2D([], [], marker="x", color="k", ls="", mew=1.2)], ["Mat\u00e9rn-3/2 noise", "Best noise model"], frameon=False, fontsize=7, loc="upper right")
fig.tight_layout(w_pad=1); fig.savefig(FIG / "fig_r5_evidence.pdf"); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.1)); a, b = ax
for s in S12:
    x = F1[s, "o"]["pct"]; c = BLUE if cls[s].startswith("Osc") else GR; fc = c if cls[s] == "Osc. (R)" else "white"; mk = MK[cls[s]]
    a.errorbar(x[1][2], x[0][2], xerr=[[x[1][2] - x[1][0]], [x[1][4] - x[1][2]]], yerr=[[x[0][2] - x[0][0]], [x[0][4] - x[0][2]]], fmt=mk, color=c, mfc=fc, ms=5, lw=.8)
    q = Q[s]; b.errorbar(NC[s], q[2], yerr=[[q[2] - q[0]], [q[4] - q[2]]], fmt=mk, color=c, mfc=fc if res[s] else "white", ms=5, lw=.9, capsize=2)
    if not res[s]: b.plot(NC[s], q[4], "^", color=c, ms=4)
a.set_xscale("log"); a.set_yscale("log"); a.minorticks_off(); a.set_xticks([15, 30, 60, 120, 250]); a.set_xticklabels(["15", "30", "60", "120", "250"]); a.set_yticks([.01, .03, .1, .3]); a.set_yticklabels(["0.01", "0.03", "0.1", "0.3"]); a.set_xlabel("Period $P$ (d)"); a.set_ylabel("rms amplitude $\\sigma$ (mag)"); a.set_title("(a) Amplitude", fontsize=8, loc="left")
g = np.linspace(14, 180, 100); b.plot(g, g / 6.4, "--", color="#b3261e", lw=1.1); b.axhline(.5, color=GR, ls=":", lw=1); b.set_xscale("log"); b.set_yscale("log"); b.minorticks_off(); b.set_xticks([15, 30, 60, 120]); b.set_xticklabels(["15", "30", "60", "120"]); b.set_yticks([.5, 1, 2, 5, 10, 20]); b.set_yticklabels(["0.5", "1", "2", "5", "10", "20"]); b.set_xlabel("Cycles observed, $T_{\\rm base}/P$"); b.set_ylabel("Quality factor $Q$"); b.set_title("(b) Damping", fontsize=8, loc="left")
h = [plt.Line2D([], [], marker="o", color=BLUE, ls=""), plt.Line2D([], [], marker="s", color=BLUE, mfc="white", ls=""), plt.Line2D([], [], marker="D", color=GR, mfc="white", ls=""), plt.Line2D([], [], marker="X", color=GR, mfc="white", ls=""), plt.Line2D([], [], color="#b3261e", ls="--")]
fig.legend(h, ["Oscillator, any noise model", "Oscillator, depends on noise model", "Undecided", "Noise", "Resolution limit"], loc="lower center", ncol=5, frameon=False, fontsize=6.8, handletextpad=.3, columnspacing=1.2); fig.tight_layout(w_pad=1.5, rect=(0, .06, 1, 1)); fig.savefig(FIG / "fig_r5_damping.pdf"); plt.close(fig)
for a, b in M.items(): print(a, b, end="; ")
print(); print({s: (cls[s], round(o4[s], 1), round(omin[s], 1), round(Dh[s], 1), round(Db[s], 1), round(NC[s]), res[s]) for s in S12})

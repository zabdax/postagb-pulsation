#!/usr/bin/env python3
"""Polish the v3.7 figures without any model refitting.

Reads ONLY from results/v37/
(the frozen numerical baseline).  Writes new PDFs into paper/figures/.  No
CSV/JSON in the frozen baseline is modified and no dynesty/celerite2 model
refit is run.  The WWZ display maps are recomputed with the project's frozen
v3.7 WWZ plotting routine for the case-study figure only.

Fixes applied:
  1. fig1 (manuscript Figure 2): unified HRD with clean math text, no title,
     and open squares for the three hot TESS targets without Gaia RUWE.
  2. fig2 (manuscript Figure 3): clipped multi-band residuals and WWZ maps,
     with no baked-in display note.
  3. fig3 (manuscript Figure 1): clean injection-calibration ticks and legends.
  4. fig4 (manuscript Figure 4): caption-matched open triangle, damping floor,
     and red-noise legend label.
  5. fig5/fig6: clean math-text labels and caption-matched marker semantics.

Part 2 (stress-audit integration):
  * every figure is saved with bbox_inches="tight", pad_inches=0.12 so long
    y-tick labels (e.g. "IRAS Z02229+6208" in fig5) keep a left margin;
  * fig6 (left) plots the dense 2001-point profile-likelihood |Pdot|_95 from
    results/validation_v37_stress/profile_pdot_constant_check.csv
    (column dense_ul95_exact) instead of the locked 121-point grid value;
  * set FIGS=fig5,fig6 to write only selected figures.
"""
import os
from pathlib import Path
import math
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullFormatter, ScalarFormatter

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results" / "v37"
OUT = ROOT / "paper" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

BAND_LABELS = {"Rc": r"$R_C$", "V": r"$V$", "B": r"$B$", "zg": r"$zg$", "zr": r"$zr$", "zi": r"$zi$"}
MIN_BAND_EPOCHS = 25          # from frozen config/cuts_v3.yaml via v3.7 CONFIG
OUTLIER_CUT_MAG = 1.0         # isolates exactly the +2.414 mag zr point in IRAS 04296+3429


# ---------------------------------------------------------------- helpers
def canon(name):
    s = re.sub(r"[\s_]+", "", str(name).strip()).upper()
    if s and s[0].isdigit() and ("+" in s or "-" in s):
        s = "IRAS" + s
    return s


def pretty(name):
    s = str(name).strip().replace("_", " ")
    s = re.sub(r"^IRAS([0-9Z])", r"IRAS \1", s, flags=re.I)
    s = re.sub(r"^AFGL([0-9])", r"AFGL \1", s, flags=re.I)
    return s.replace("-", "−")  # typographic minus in designations


ONLY = {s.strip() for s in os.environ.get("FIGS", "").split(",") if s.strip()}


def save(fig, filename):
    path = OUT / filename
    if ONLY and filename.split("_", 1)[0] not in ONLY:
        plt.close(fig)
        print(f"  skipped {path.name} (FIGS={','.join(sorted(ONLY))})")
        return
    fig.savefig(path, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    print(f"  wrote {path.name}")


def wwz_display_map(t, y, p1, baseline, n_mc=40, n_t=24, n_p=30, seed=47267449760):
    """Frozen v3.7 WWZ display map; no posterior or model parameters are refit.

    This is the plotting routine from kaggle_q1_postagb_pipeline_v37.py,
    reproduced locally so the case-study figure shows the WWZ maps described
    by the paper.  A fixed seed keeps the AR(1) surrogate display deterministic.
    """
    rng = np.random.default_rng(seed)
    taus = np.linspace(t.min() + 0.05 * baseline, t.max() - 0.05 * baseline, n_t)
    p_grid = np.linspace(max(15.0, 0.7 * p1), min(250.0, 1.3 * p1), n_p)
    c_decay = 1.0 / (8.0 * np.pi ** 2)

    proj_ops = []
    for period in p_grid:
        omega = 2.0 * np.pi / period
        X = np.column_stack([np.ones_like(t), np.cos(omega * t), np.sin(omega * t)])
        row_ops = []
        for tau in taus:
            w = np.exp(-c_decay * (omega * (t - tau)) ** 2)
            sw = float(np.sum(w))
            if sw < 5.0:
                row_ops.append(None)
                continue
            neff = (sw * sw) / (float(np.sum(w * w)) + 1e-12)
            if neff <= 4.0:
                row_ops.append(None)
                continue
            try:
                pinv = np.linalg.solve((X.T * w) @ X + 1e-9 * np.eye(3), X.T * w)
            except np.linalg.LinAlgError:
                row_ops.append(None)
                continue
            row_ops.append((w, sw, neff, X, pinv))
        proj_ops.append(row_ops)

    def eval_map(y_vec):
        zmap = np.zeros((n_p, n_t))
        for ip in range(n_p):
            for it in range(n_t):
                op = proj_ops[ip][it]
                if op is None:
                    continue
                w, sw, neff, X, pinv = op
                beta = pinv @ y_vec
                y_bar = float(np.dot(w, y_vec)) / sw
                ymod = X @ beta
                vw = float(np.dot(w, (y_vec - y_bar) ** 2)) / sw
                vm = float(np.dot(w, (ymod - y_bar) ** 2)) / sw
                if vw > vm + 1e-12:
                    zmap[ip, it] = ((neff - 3.0) * vm) / (2.0 * (vw - vm))
        return zmap

    obs_map = eval_map(y)
    dt_med = max(float(np.median(np.diff(t))), 1.0)
    y_std = float(np.std(y))
    ac1 = float(np.clip(np.corrcoef(y[:-1], y[1:])[0, 1], 0.0, 0.95)) if len(y) > 5 else 0.0
    tau_ar = -dt_med / math.log(max(ac1, 1e-3)) if ac1 > 0.05 else 1.0
    dt_arr = np.diff(t)
    phis = np.exp(-dt_arr / max(tau_ar, 0.5))
    innov_scale = np.sqrt(np.maximum(1.0 - phis ** 2, 0.0)) * y_std
    max_surr = np.zeros(n_mc)
    for k in range(n_mc):
        eps = rng.normal(0.0, 1.0, len(t))
        s_y = np.empty_like(t)
        s_y[0] = eps[0] * y_std
        for i in range(1, len(t)):
            s_y[i] = phis[i - 1] * s_y[i - 1] + innov_scale[i - 1] * eps[i]
        max_surr[k] = float(np.max(eval_map(s_y)))
    return obs_map, taus, p_grid, float(np.percentile(max_surr, 99.0))


def display_residuals(df, mode="linear"):
    """Display-only light-curve preparation (no model fit, no parameter estimation).

    Mirrors v3.7 clean_and_detrend: mask saturated SP2 when enough other epochs
    exist, drop sparse bands, inverse-variance bin duplicate times, remove a
    weighted linear trend per band, and return residuals plus a relative time.
    """
    work = df.copy()
    is_sp2 = work["band"].astype(str).str.upper().str.startswith("SP2")
    non_sp2 = work[~is_sp2]
    if is_sp2.any() and len(non_sp2) >= 80:
        med_mag = pd.to_numeric(non_sp2["mag"], errors="coerce").median()
        if (np.isfinite(med_mag) and med_mag < 11.8) or len(non_sp2) >= 200:
            work = non_sp2.copy()

    work = work[np.isfinite(work["t"]) & np.isfinite(work["mag"]) & np.isfinite(work["err"])]
    work = work[(work["err"] > 0) & (work["err"] < 1)].copy()
    if work.empty:
        return None
    if work["t"].median() < 1e5:
        work["t"] = work["t"] + 2400000.5
    t0 = work["t"].min()
    work["t_rel"] = work["t"] - t0

    counts = work["band"].value_counts()
    bands = counts[counts >= MIN_BAND_EPOCHS].index.tolist()
    work = work[work["band"].isin(bands)].copy()
    parts = []
    for band in sorted(bands, key=lambda b: (0 if b.upper() in ("V", "ZG") else 1, -counts[b])):
        grp = work[work["band"] == band].sort_values("t_rel")
        ta, ya, ea = grp["t_rel"].to_numpy(), grp["mag"].to_numpy(), grp["err"].to_numpy()
        mt, my, me = [], [], []
        i = 0
        while i < len(ta):
            j = i + 1
            while j < len(ta) and (ta[j] - ta[i]) < 1e-4:
                j += 1
            w = 1.0 / ea[i:j] ** 2
            mt.append(np.mean(ta[i:j]))
            my.append(np.sum(w * ya[i:j]) / np.sum(w))
            me.append(1.0 / np.sqrt(np.sum(w)))
            i = j
        mt, my, me = np.asarray(mt), np.asarray(my), np.asarray(me)
        t_mid = 0.5 * (mt.min() + mt.max())
        u = (mt - t_mid) / max(mt.max() - mt.min(), 1.0)
        if mode == "linear":
            trend = np.polyval(np.polyfit(u, my, 1, w=1.0 / me), u)
        else:
            trend = np.full_like(my, np.median(my))
        parts.append(pd.DataFrame({"t": mt, "y": my - trend, "err": me, "band": band}))
    out = pd.concat(parts, ignore_index=True).sort_values("t").reset_index(drop=True)
    return out


# ------------------------------------------------------------------ data
cool = pd.read_csv(BASE / "results" / "cool_sample_results.csv")
tess = pd.read_csv(BASE / "results" / "tess_hot_census.csv")
inj = pd.read_csv(BASE / "results" / "injection_calibration.csv")
cat = pd.read_csv(BASE / "prepared" / "master_catalog_enriched.csv")
ep = pd.read_csv(BASE / "results" / "ep_floors_summary.csv")
STRESS = ROOT / "results" / "validation_v37_stress"
pdot_dense = (pd.read_csv(STRESS / "profile_pdot_constant_check.csv")
              .set_index("canon")["dense_ul95_exact"])

cool["canon"] = cool["canon"].astype(str)
m2 = cool["oscillatory_vs_M4"].astype(bool).to_numpy()

print("Inputs: cool", len(cool), "tess", len(tess), "injection", len(inj))

# ------------------------------------------------------------ Fig 1: HRD
print("Fig 1: unified HRD")
fig, ax = plt.subplots(figsize=(4.6, 3.9))
clean_l = cool[(cool["ruwe_tier"] != "Exclude_L") & cool["teff"].notna() & cool["lum"].notna()]
# Spectroscopic T_eff (Hrivnak et al. 2022, Table 5) where available; catalog SED T_eff otherwise.
_st = pd.read_csv(ROOT / "data" / "literature" / "spec_teff_hrivnak2022.csv")
_spec = {k.replace(" ", ""): v for k, v in zip(_st["target"], _st["teff_spec_k"])}
clean_l = clean_l.assign(teff=[_spec.get(cn, tf) for cn, tf in zip(clean_l["canon"], clean_l["teff"])])
clean_m2 = clean_l[clean_l["oscillatory_vs_M4"].astype(bool)]
clean_border = clean_l[~clean_l["oscillatory_vs_M4"].astype(bool)]
ax.scatter(clean_m2["teff"], clean_m2["lum"], marker="o", s=60, c="tab:blue",
           edgecolors="black", linewidths=0.5,
           label=rf"Cool oscillatory $M_2$ ($N={len(clean_m2)}$)")
ax.scatter(clean_border["teff"], clean_border["lum"], marker="D", s=60,
           facecolors="none", edgecolors="tab:orange", linewidths=1.0,
           label=rf"Cool red-noise / border $M_4$ ($N={len(clean_border)}$)")

cat_by_canon = {canon(v): i for i, v in enumerate(cat["canon"])}
hot_teff, hot_lum, hot_ruwe = [], [], []
for _, r in tess.iterrows():
    idx = cat_by_canon.get(canon(r["target"]))
    hot_teff.append(float(cat["teff"].iloc[idx]) if idx is not None and pd.notna(cat["teff"].iloc[idx]) else np.nan)
    hot_lum.append(float(cat["lum"].iloc[idx]) if idx is not None and pd.notna(cat["lum"].iloc[idx]) else np.nan)
    hot_ruwe.append(cat["ruwe"].iloc[idx] if idx is not None else np.nan)
tess["teff_cat"] = hot_teff
tess["lum_cat"] = hot_lum
tess["ruwe_cat"] = hot_ruwe
hot = tess[tess["teff_cat"].notna() & tess["lum_cat"].notna()]
hot_gaia = hot[hot["ruwe_cat"].notna()]
hot_no_gaia = hot[hot["ruwe_cat"].isna()]
ax.scatter(hot_gaia["teff_cat"], hot_gaia["lum_cat"], marker="s", s=45, c="darkorange",
           edgecolors="k", linewidths=0.4,
           label=rf"TESS hot stars with Gaia RUWE ($N={len(hot_gaia)}$)", zorder=4)
if len(hot_no_gaia):
    ax.scatter(hot_no_gaia["teff_cat"], hot_no_gaia["lum_cat"], marker="s", s=55,
               facecolors="none", edgecolors="darkorange", linewidths=1.1,
               label=rf"TESS hot, no Gaia RUWE ($N={len(hot_no_gaia)}$)", zorder=5)
bd_hot = hot[hot["target"].map(canon) == canon("BD+13 2491")]
if len(bd_hot):
    ax.scatter(bd_hot["teff_cat"], bd_hot["lum_cat"], marker="o", s=125,
               facecolors="none", edgecolors="black", linewidths=1.0,
               label="BD+13 2491 (QLP candidate)", zorder=6)

ax.axhline(2500, color="navy", ls="--", lw=0.9, label=r"Post-AGB ($2500\,L_\odot$)")
ax.axhline(1000, color="firebrick", ls=":", lw=0.9, label=r"Post-RGB ($1000\,L_\odot$)")
ax.set_yscale("log")
ax.set_xscale("log")
ax.invert_xaxis()
ax.set_xticks([30000, 20000, 15000, 10000, 7000, 5000])
ax.get_xaxis().set_major_formatter(ScalarFormatter())
ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_xlabel(r"$T_{\rm eff}$ (K)")
ax.set_ylabel(r"Luminosity ($L/L_\odot$)")
ax.legend(frameon=False, fontsize=6.5, loc="lower left", handletextpad=0.3, borderaxespad=0.3)
save(fig, "fig1_hrd_stratified.pdf")

# --------------------------------------------------------- Fig 2: case study
print("Fig 2: three-star case study with WWZ maps")
top3 = cool.nlargest(3, "n_obs")
fig, axes = plt.subplots(
    len(top3), 2, figsize=(10.5, 8.6), squeeze=False,
    gridspec_kw={"hspace": 0.48, "wspace": 0.28},
)
for row, (_, r) in enumerate(top3.iterrows()):
    lc_path = BASE / "prepared" / "cool_lcs" / f"{r['canon']}.parquet"
    lc = display_residuals(pd.read_parquet(lc_path), mode=r["detrend_used"]) if lc_path.exists() else None
    if lc is None:
        axes[row, 0].text(0.5, 0.5, "no prepared light curve", ha="center", transform=axes[row, 0].transAxes)
        continue
    # Display-only clipping: remove the single +2.414 mag zr epoch in
    # IRAS 04296+3429; the manuscript caption, not the figure, documents it.
    if r["canon"] == canon("IRAS 04296+3429"):
        keep = np.ones(len(lc), dtype=bool)
        for band in lc["band"].unique():
            sel = (lc["band"] == band).to_numpy()
            med = np.median(lc["y"].to_numpy()[sel])
            bad = sel & (np.abs(lc["y"].to_numpy() - med) > OUTLIER_CUT_MAG)
            keep &= ~bad
        lc = lc[keep].reset_index(drop=True)

    times = lc["t"].to_numpy()
    for band in lc["band"].unique():
        sel = lc["band"] == band
        axes[row, 0].errorbar(times[sel], lc["y"].to_numpy()[sel],
                              yerr=lc["err"].to_numpy()[sel], fmt=".", ms=2.5,
                              alpha=0.7, label=BAND_LABELS.get(band, band))
    if r["canon"] == canon("IRAS 04296+3429"):
        axes[row, 0].set_ylim(0.35, -0.35)
    else:
        lo, hi = np.nanpercentile(lc["y"], 0.5), np.nanpercentile(lc["y"], 99.5)
        span = max(hi - lo, 0.5) * 1.25
        mid = 0.5 * (hi + lo)
        axes[row, 0].set_ylim(mid + span, mid - span)
    axes[row, 0].set_title(pretty(r["canon"]), fontsize=9)
    axes[row, 0].set_ylabel("Residual (mag)")
    axes[row, 0].legend(frameon=False, fontsize=7, ncol=4)

    # Deterministic WWZ display map from the frozen v3.7 routine.  The AR(1)
    # surrogates only set the color scale; no posterior or model is refit.
    obs_map, taus, periods, _ = wwz_display_map(
        times, lc["y"].to_numpy(), float(r["p1"]), float(r["baseline_d"])
    )
    im = axes[row, 1].imshow(
        obs_map, aspect="auto", origin="lower",
        extent=[taus.min(), taus.max(), periods.min(), periods.max()],
        cmap="magma",
    )
    axes[row, 1].axhline(float(r["p1"]), color="cyan", ls="--", lw=0.9)
    axes[row, 1].set_ylabel(r"Trial period $P$ (d)")
    axes[row, 1].set_title(pretty(r["canon"]) + r": WWZ, dashed = $P_1$", fontsize=9)
    fig.colorbar(im, ax=axes[row, 1], label=r"WWZ $Z$")

axes[-1, 0].set_xlabel(r"Relative BJD (d)")
axes[-1, 1].set_xlabel(r"Relative BJD (d)")
fig.subplots_adjust(bottom=0.065, top=0.98)
save(fig, "fig2_case_study_3star.pdf")

# --------------------------------------------- Fig 3: injection calibration
print("Fig 3: injection calibration")
m2inj = inj[inj["truth"] == "M2"]
m1inj = inj[inj["truth"] == "M1"]
crit = max(5.0, float(np.percentile(m2inj["dlnz"], 99.0))) if len(m2inj) else 5.0
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
if len(m2inj) and len(m1inj):
    ax1.hist(m2inj["dlnz"], bins=30, alpha=0.65, label="Simulated oscillators")
    ax1.hist(m1inj["dlnz"], bins=30, alpha=0.65, label="Simulated doublets")
    ax1.axvline(crit, color="firebrick", ls="--",
                label=rf"Threshold, $\Delta\ln Z=+{crit:.0f}$")
    ax1.set_xlabel(r"$\Delta\ln Z$ ($M_1-M_2$)")
    ax1.set_ylabel("Number of simulations")
    ax1.legend(frameon=False, fontsize=8)
    qs = sorted(m2inj["Q_true"].unique())
    frac = [float(np.mean(m2inj[m2inj["Q_true"] == q]["Q_95"] <= m2inj[m2inj["Q_true"] == q]["Q_res"])) for q in qs]
    ax2.plot(qs, frac, "o-", color="navy", lw=1.8, label="Fraction resolved")
    ax2.axvline(float(m2inj["Q_res"].median()), color="firebrick", ls="--",
                label=r"Median $Q_{\rm res}=0.156\,T_{\rm obs}/P$")
    ax2.set_xscale("log")
    ax2.set_xticks([2, 5, 10, 15, 50])
    ax2.get_xaxis().set_major_formatter(ScalarFormatter())
    ax2.xaxis.set_minor_formatter(NullFormatter())
    ax2.set_ylim(-0.05, 1.05)
    ax2.set_xlabel(r"True $Q$")
    ax2.set_ylabel("Resolved fraction")
    ax2.legend(frameon=False, fontsize=8, loc="upper right")
fig.tight_layout()
save(fig, "fig3_injection_calibration.pdf")

# --------------------------------------- Fig 4: sigma / Q with log colorbar
print("Fig 4: sigma-Q coherence")
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
ratio = cool["sigma_over_A"].to_numpy(dtype=float)
norm = LogNorm(vmin=0.8, vmax=25.0)
for is_m2 in (True, False):
    sel = m2 == is_m2
    cmap_vals = plt.cm.viridis(norm(np.clip(ratio[sel], 0.8, 25.0)))
    ax1.scatter(cool["p1"].to_numpy()[sel], cool["sigma_50"].to_numpy()[sel],
                c=cmap_vals,
                edgecolors=cmap_vals, marker="o" if is_m2 else "D", s=65,
                label="$M_2$ oscillatory" if is_m2 else r"Red-noise / border ($M_4$)", zorder=3)
ax1.errorbar(cool["p1"], cool["sigma_50"],
             yerr=[np.maximum(cool["sigma_50"] - cool["sigma_025"], 1e-4),
                   np.maximum(cool["sigma_975"] - cool["sigma_50"], 1e-4)],
             fmt="none", ecolor="gray", alpha=0.7, zorder=2)
ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.set_xticks([30, 50, 100, 200])
ax1.xaxis.set_major_formatter(ScalarFormatter())
ax1.xaxis.set_minor_formatter(NullFormatter())
ax1.set_xlabel(r"Dominant period $P_1$ (d)")
ax1.set_ylabel("Stochastic amplitude (mag)")
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="viridis"), ax=ax1)
cb.set_label(r"$\sigma_{50}/A_{\rm puls}$")
ax1.legend(handles=[
    Line2D([], [], ls="none", marker="o", ms=8, color="0.45", label=r"Oscillatory $M_2$"),
    Line2D([], [], ls="none", marker="D", ms=7, color="0.45", label=r"Red-noise / border ($M_4$)"),
], frameon=False, fontsize=8, loc="upper left")

resolved = cool["resolved_Q"].astype(bool).to_numpy()
for is_m2 in (True, False):
    for is_res in (True, False):
        sel = (m2 == is_m2) & (resolved == is_res)
        if not sel.any():
            continue
        colour = "black" if is_res else "gray"
        lower_23304 = cool["canon"].to_numpy()[sel] == canon("IRAS 23304+6147")
        ax2.errorbar(cool["baseline_d"].to_numpy()[sel], cool["Q_50"].to_numpy()[sel],
                     yerr=[np.maximum(cool["Q_50"].to_numpy()[sel] - cool["Q_025"].to_numpy()[sel], 1e-3),
                           np.maximum(cool["Q_975"].to_numpy()[sel] - cool["Q_50"].to_numpy()[sel], 1e-3)],
                     fmt="none", color=colour, markersize=6, capsize=2)
        for xx, yy, open_triangle in zip(cool["baseline_d"].to_numpy()[sel],
                                         cool["Q_50"].to_numpy()[sel], lower_23304):
            ax2.scatter(xx, yy, marker="^" if open_triangle else "o", s=38,
                        color=colour,
                        facecolors="white" if open_triangle else (colour if is_m2 else "none"),
                        edgecolors=colour, linewidths=0.9, zorder=3)
        label = (r"$M_2$ resolved $Q$" if is_res else r"$M_2$ $Q$ lower limit") if is_m2 \
            else (r"Red-noise / border ($M_4$)" if is_res else r"$M_4$ $Q$ lower limit")
        ax2.scatter([], [], marker="^" if lower_23304.any() else "o", s=38, color=colour,
                    facecolors="white" if lower_23304.any() else (colour if is_m2 else "none"),
                    edgecolors=colour, linewidths=0.9, label=label)
bg = np.linspace(cool["baseline_d"].min() * 0.95, cool["baseline_d"].max() * 1.05, 80)
ax2.plot(bg, bg / (6.4 * 80.0), "--", color="firebrick",
         label=r"$Q_{\rm res}=0.16\,T_{\rm obs}/P$ ($P=80$ d)")
ax2.axhline(0.5, color="gray", ls=":", lw=1.0, label="Critical damping ($Q=0.5$)")
ax2.set_yscale("log")
ax2.set_xlabel("Observing baseline (d)")
ax2.set_ylabel(r"Damping quality factor $Q$")
ax2.legend(frameon=True, framealpha=0.95, edgecolor="0.8", fontsize=7, loc="lower right", bbox_to_anchor=(1.0, 0.06))
fig.tight_layout()
save(fig, "fig4_sigma_Q_coherence.pdf")

# ------------------------------------------ Fig 5: comparator ladder
print("Fig 5: comparator ladder")
fig, ax = plt.subplots(figsize=(10.5, 5.8))
ordered = cool.assign(_m2=m2).sort_values(["_m2", "dlnz_M2_M4"], ascending=[False, False])
y = np.arange(len(ordered))
comparisons = [
    ("dlnz_M1_M2", -0.22, r"$\Delta\ln Z$ ($M_1-M_2$)", "#264653"),
    ("dlnz_M1AM_M2", 0.0, r"$\Delta\ln Z$ ($M_{1,\rm AM}-M_2$)", "#f4a261"),
    ("dlnz_M2_M4", 0.22, r"$\Delta\ln Z$ ($M_4-M_2$)", "#2a9d8f"),
]
for col, offset, label, colour in comparisons:
    vals = ordered[col].to_numpy() if col != "dlnz_M2_M4" else -ordered[col].to_numpy()
    for is_m2 in (True, False):
        sel = ordered["_m2"].to_numpy() == is_m2
        ax.barh(y[sel] + offset, vals[sel], height=0.22,
                color=colour if is_m2 else "none",
                edgecolor=colour, linewidth=0.7,
                hatch=None if is_m2 else "//")
ax.axvline(0, color="black", lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels([pretty(c) for c in ordered["canon"]], fontsize=9)
ax.invert_yaxis()
ax.set_xlabel(r"$\Delta\ln Z$ (negative favors oscillatory SHO $M_2$)")
ax.axhline(5.5, color="black", ls="--", lw=0.8)
ax.legend(handles=[
    Patch(facecolor="0.55", edgecolor="black", label=r"Filled: oscillatory $M_2$"),
    Patch(facecolor="white", edgecolor="black", hatch="//", label=r"Hatched: red-noise / border $M_4$"),
] + [Patch(facecolor=colour, edgecolor=colour, label=label)
    for _, _, label, colour in comparisons],
     frameon=False, fontsize=9, loc="center left", bbox_to_anchor=(1.01, 0.5))
fig.tight_layout()
save(fig, "fig5_comparator_ladder.pdf")

# ------------------------------------ Fig 6: drift limits and TESS limits
print("Fig 6: drift and TESS")
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
ep_map = {canon(r["target"]): float(r["ep_0.0136"]) for _, r in ep.iterrows()}
ep0136 = np.array([ep_map[canon(r)] for r in cool["canon"]])
pdot_ul_dense = cool["canon"].map(pdot_dense).to_numpy(dtype=float)
assert np.isfinite(pdot_ul_dense).all()
for is_m2 in (True, False):
    sel = m2 == is_m2
    ax1.scatter(cool["p1"].to_numpy()[sel], pdot_ul_dense[sel],
                color="navy", marker="o", s=48,
                facecolors="navy" if is_m2 else "none",
                label=r"$|\dot{P}|_{95}$, $M_2$" if is_m2 else r"$|\dot{P}|_{95}$, $M_4$ (open)")
    ax1.scatter(cool["p1"].to_numpy()[sel], ep0136[sel], color="darkorange", marker="^", s=48,
                facecolors="darkorange" if is_m2 else "none",
                label=r"EP floor, $M_2$" if is_m2 else r"EP floor, $M_4$ (open)")
ax1.axhline(0.6, color="firebrick", ls="--", lw=0.9, label=r"Reference level (0.6 d yr$^{-1}$)")
ax1.set_yscale("log")
ax1.set_xlabel(r"Dominant period $P_1$ (d)")
ax1.set_ylabel(r"$\left|\dot{P}\right|$ (d yr$^{-1}$)")
ax1.legend(frameon=False, fontsize=7)
if len(tess):
    spoc = tess["crowdsap_status"].astype(str).str.startswith("SPOC")
    cand = tess["detections"].astype(bool)
    ax2.scatter(tess.loc[spoc & ~cand, "teff"], tess.loc[spoc & ~cand, "amp_ul_999_mmag"],
                color="tab:blue", marker="o", s=45, label=r"SPOC nulls ($N=3$)")
    ax2.scatter(tess.loc[~spoc & ~cand, "teff"], tess.loc[~spoc & ~cand, "amp_ul_999_mmag"],
                color="tab:orange", marker="s", s=45, label=r"QLP nulls ($N=14$)")
    ax2.scatter(tess.loc[cand, "teff"], tess.loc[cand, "amp_ul_999_mmag"],
                facecolors="none", edgecolors="black", marker="D", s=65,
                label=r"QLP candidate: BD+13 2491 ($N=1$)")
    ax2.axhline(10.0, color="firebrick", ls="--", lw=0.9, label="Radial ceiling (10 mmag)")
    ax2.set_yscale("log")
    ax2.set_xlabel(r"$T_{\rm eff}$ (K)")
    ax2.set_ylabel("99.9% coherent amplitude limit (mmag)")
    ax2.legend(frameon=False, fontsize=8)
else:
    ax2.text(0.5, 0.5, "No TESS targets", ha="center", transform=ax2.transAxes)
    ax2.set_axis_off()
fig.tight_layout()
save(fig, "fig6_drift_and_tess.pdf")

print("Done. Polished figures written to", OUT)

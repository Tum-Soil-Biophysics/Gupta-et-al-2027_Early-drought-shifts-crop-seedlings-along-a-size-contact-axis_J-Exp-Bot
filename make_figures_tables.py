"""Figures and Supplementary tables for:
Gupta et al., Early drought shifts crop seedlings along a size-contact axis shaped by soil texture and
species-associated differences in carbon at the root-soil interface (Journal of Experimental Botany).

Uses code_JXB.py (data loading, unit conversion, bulk-soil correction, global linear mixed model,
contrasts and compact letters) from the same folder, and writes:

  outputs/figures/Fig3.png   A-C total root length, D-F rhizosheath mass, G-I excess rhizosheath C per plant,
                             J-L rhizosheath C content (means +- SE; y-axes shared within rows;
                             negative means shown as they are; daggers = above bulk soil)
  outputs/figures/Fig4.png   A-C RhizoM/L (one log axis for all species), D-F excess C per root length
  outputs/figures/Fig5.png   A key of the response-ratio plane; B sandy loam, C silt loam: drought / well-watered
                             ratios of root length and rhizosheath mass for each plant, genotype means
                             (maize split into European and African) and species means
  outputs/figures/FigS1.png  rhizosheath N and C:N
  outputs/tables/TableS1.csv ... TableS9.csv and Supplementary_Tables.xlsx (Supplementary Tables S1-S9)
  outputs/statistics/*.csv   every P value and letter shown in Figs 3, 4 and S1

All text in the figures is at least 10 pt at the printed width (183 mm).

Usage:
    python make_figures_tables.py [path/to/code_JXB.py] [output_folder]
Defaults: code_JXB.py next to this script, and ./outputs next to this script.
Data.xlsx must sit next to code_JXB.py. Runtime about 3 minutes (mixed models for ten traits).
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats

HERE = Path(__file__).resolve().parent
CODE = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "code_JXB.py"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "outputs"
FIGDIR, STATDIR = OUT / "figures", OUT / "statistics"
for _d in (FIGDIR, STATDIR):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- Saniv's script as a module
spec = importlib.util.spec_from_file_location("code_JXB", CODE)
SN = importlib.util.module_from_spec(spec)
spec.loader.exec_module(SN)                     # main() is not run (guarded by __name__)

_, species_data = SN.load_data()
GD = SN.build_global_crop_df(species_data)
levels = {"Treat": ["Optimum", "Severe Drought"], "Soil": ["Silt Loam", "Sandy Loam"],
          "Cultivar": ["Maize", "Soybean", "Cowpea"]}
TRL, MASS, TOT, CONC, RML, TCL = ("Total Root Length", "Rhizosheath Mass", "Total Carbon",
                                  "Rhizosheath C", "RhizoM/Length", "TC/Length")
FIGTR = [TRL, MASS, TOT, CONC, RML, TCL]
GF = SN._fit_trait_models_with_diagnostics(GD, FIGTR, SN.FORMULA_GLOBAL, levels)
soils = ["Sandy Loam", "Silt Loam"]
treats = ["Optimum", "Severe Drought"]
SPP = ["Maize", "Soybean", "Cowpea"]
BULK = SN.BULK_SOIL_CARBON_MGC_PER_G

# ---------------------------------------------------------------- means, SE and statistics
MS = (GD.melt(id_vars=["Cultivar", "Soil", "Treat"], value_vars=FIGTR, var_name="trait")
        .dropna(subset=["value"])
        .groupby(["trait", "Cultivar", "Soil", "Treat"], observed=True)["value"]
        .agg(["mean", "sem", "count"]).reset_index())
rows = []
for sp in SPP:
    for s in soils:                                    # drought vs well watered (red asterisks)
        pd_ = SN._get_drought_simple_pvals(GF, s, sp)
        for t in FIGTR:
            rows.append(dict(kind="drought", trait=t, species=sp, soil=s, treat="", P=pd_[t], letter=""))
    for tr, up in (("Optimum", True), ("Severe Drought", False)):   # soil letters per regime
        cld = SN._soil_cld(GF, {"Treat": tr, "Cultivar": sp}, soils=soils, upper=up)
        for t in FIGTR:
            p_soil = SN._contrast_p(GF[t], {"Treat": tr, "Soil": soils[0], "Cultivar": sp},
                                    {"Treat": tr, "Soil": soils[1], "Cultivar": sp})
            for s in soils:
                rows.append(dict(kind="soil", trait=t, species=sp, soil=s, treat=tr, P=p_soil,
                                 letter=cld.get(t, {}).get(s, "")))
keys, raw = [], []                                     # C content above bulk soil (daggers)
for sp in SPP:
    for s in soils:
        for tr in treats:
            v = GD[(GD.Cultivar == sp) & (GD.Soil == s) & (GD.Treat == tr)][CONC].dropna().to_numpy(float)
            keys.append((sp, s, tr))
            raw.append(float(stats.ttest_1samp(v, BULK[s], alternative="greater").pvalue))
for (sp, s, tr), p_ in zip(keys, SN._holm_adjust(raw)):
    rows.append(dict(kind="above_bulk", trait=CONC, species=sp, soil=s, treat=tr, P=p_, letter=""))
ST = pd.DataFrame(rows)
ST.to_csv(STATDIR / "Fig3_Fig4_statistics.csv", index=False)

def cell(t, sp, s, tr):
    return MS[(MS.trait == t) & (MS.Cultivar == sp) & (MS.Soil == s) & (MS.Treat == tr)].iloc[0]
def letter(t, sp, s, tr):
    q = ST[(ST.kind == "soil") & (ST.trait == t) & (ST.species == sp) & (ST.soil == s) & (ST.treat == tr)]
    return q.letter.iloc[0]
def pdro(t, sp, s):
    return ST[(ST.kind == "drought") & (ST.trait == t) & (ST.species == sp) & (ST.soil == s)].P.iloc[0]
def pbulk(sp, s, tr):
    return ST[(ST.kind == "above_bulk") & (ST.species == sp) & (ST.soil == s) & (ST.treat == tr)].P.iloc[0]
def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
def daggers(p):
    return "\u2020\u2020\u2020" if p < 0.001 else "\u2020\u2020" if p < 0.01 else "\u2020" if p < 0.05 else ""

# ---------------------------------------------------------------- style
plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10, "legend.frameon": False,
    "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
    "ytick.direction": "out", "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42,
    "hatch.linewidth": 0.7})
CW = {"Optimum": "#1F77B4", "Severe Drought": "#D1472B"}
XC = {"Sandy Loam": 0.0, "Silt Loam": 1.1}
DX = {"Optimum": -0.2, "Severe Drought": 0.2}
BW = 0.36

def panel_letter(ax, s, dx):
    ax.text(dx, 1.02, s, transform=ax.transAxes, fontsize=12, fontweight="bold", ha="left", va="bottom")

def bracket(ax, s, yb, pad, st_, xs):
    x0, x1 = xs
    ax.plot([x0, x0, x1, x1], [yb - 0.5 * pad, yb, yb, yb - 0.5 * pad], color="#666666", lw=0.7)
    ax.text(XC[s], yb + 0.1 * pad, st_, ha="center", va="bottom", fontsize=10, color="#C0001A")

def bar_panel(ax, t, sp, ylim, conc=False):
    lo, hi = ylim
    pad = 0.045 * (hi - lo)
    for s in soils:
        tops = []
        for tr in treats:
            c = cell(t, sp, s, tr)
            x = XC[s] + DX[tr]
            ax.bar(x, c["mean"], BW, color=CW[tr], hatch="////" if s == "Sandy Loam" else None,
                   edgecolor="white", lw=0, zorder=2)
            ax.errorbar(x, c["mean"], yerr=c["sem"], color="#333333", lw=0.8, capsize=2, zorder=3)
            y = max(c["mean"] + c["sem"], 0) + pad
            if conc:
                d = daggers(pbulk(sp, s, tr))
                if d:
                    ax.text(x, y - 0.3 * pad, d, ha="center", va="bottom", fontsize=10, color="#111111")
                    y += 2.0 * pad
            ax.text(x, y, letter(t, sp, s, tr), ha="center", va="bottom", fontsize=10, fontweight="bold")
            tops.append(y + 2.6 * pad)
        if conc:
            ax.plot([XC[s] - 0.42, XC[s] + 0.42], [BULK[s]] * 2, ls=(0, (4, 2.5)), color="#444444",
                    lw=0.9, zorder=4)
        st_ = stars(pdro(t, sp, s))
        if st_:
            bracket(ax, s, max(tops), pad, st_, (XC[s] + DX["Optimum"], XC[s] + DX["Severe Drought"]))
    if lo < 0:
        ax.axhline(0, color="#333333", lw=0.6, zorder=1)
    ax.set_ylim(lo, hi)
    ax.set_xlim(-0.55, 1.65)
    ax.set_xticks([XC[s] for s in soils])
    ax.set_xticklabels(["Sandy loam", "Silt loam"])

def row_limits(t, frac):
    m = MS[MS.trait == t]
    top = (m["mean"] + m["sem"]).max()
    bot = min(0, (m["mean"] - m["sem"]).min())
    r = top - bot
    return (bot - 0.06 * r if bot < 0 else 0, top + frac * r)

# ---------------------------------------------------------------- Fig. 3
rows3 = [(TRL, "Total root length (m)"), (MASS, "Rhizosheath mass (g)"),
         (TOT, "Excess rhizosheath C\n(mg plant$^{-1}$)"), (CONC, "Rhizosheath C content\n(mg g$^{-1}$)")]
fig, axs = plt.subplots(4, 3, figsize=(7.2, 9.6), sharey="row", sharex=True,
                        gridspec_kw=dict(wspace=0.08, hspace=0.30))
for i, (t, lab) in enumerate(rows3):
    yl = row_limits(t, 0.75 if t == CONC else 0.55)
    for j, sp in enumerate(SPP):
        ax = axs[i, j]
        bar_panel(ax, t, sp, yl, conc=(t == CONC))
        if i == 0:
            ax.set_title(sp, pad=6)
        panel_letter(ax, "ABCDEFGHIJKL"[i * 3 + j], -0.24 if j == 0 else -0.07)
    axs[i, 0].set_ylabel(lab)
hd = [Patch(facecolor=CW["Optimum"], label="Well watered"),
      Patch(facecolor=CW["Severe Drought"], label="Drought"),
      Patch(facecolor="#9A9A9A", hatch="////", edgecolor="white", lw=0, label="Sandy loam"),
      Patch(facecolor="#9A9A9A", label="Silt loam"),
      Line2D([], [], ls=(0, (4, 2.5)), color="#444444", lw=0.9, label="Bulk soil C"),
      Line2D([], [], ls="", marker="$\u2020$", ms=7, color="#111111", label="Above bulk soil")]
fig.legend(handles=hd, loc="upper center", ncol=3, bbox_to_anchor=(0.53, 1.0), handlelength=1.6,
           handletextpad=0.5, columnspacing=1.2)
fig.subplots_adjust(top=0.905, bottom=0.045, left=0.13, right=0.99)
fig.savefig(FIGDIR / "Fig3.png")
plt.close(fig)

# ---------------------------------------------------------------- Fig. 4
def dot_panel_log(ax, t, sp, ylim):
    lo, hi = ylim
    f = (hi / lo) ** 0.045
    for s in soils:
        tops = []
        for tr in treats:
            c = cell(t, sp, s, tr)
            x = XC[s] + DX[tr] * 0.8
            m, se = c["mean"], c["sem"]
            ax.errorbar(x, m, yerr=[[min(se, m - lo * 1.0001)], [se]], color=CW[tr], lw=1.1, capsize=2.5, zorder=3)
            ax.plot(x, m, "o", ms=6, mfc=CW[tr], mec=CW[tr], zorder=4)
            ytop = (m + se) * f
            ax.text(x, ytop, letter(t, sp, s, tr), ha="center", va="bottom", fontsize=10, fontweight="bold")
            tops.append(ytop * f ** 3.2)
        st_ = stars(pdro(t, sp, s))
        if st_:
            yb = max(tops)
            x0, x1 = XC[s] + DX["Optimum"] * 0.8, XC[s] + DX["Severe Drought"] * 0.8
            ax.plot([x0, x0, x1, x1], [yb / f ** 0.6, yb, yb, yb / f ** 0.6], color="#666666", lw=0.7)
            ax.text(XC[s], yb * f ** 0.15, st_, ha="center", va="bottom", fontsize=10, color="#C0001A")
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_xlim(-0.55, 1.65)
    ax.set_xticks([XC[s] for s in soils])
    ax.set_xticklabels(["Sandy loam", "Silt loam"])
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))

def dot_panel_lin(ax, t, sp):
    m_ = MS[(MS.trait == t) & (MS.Cultivar == sp)]
    top = (m_["mean"] + m_["sem"]).max()
    bot = min(0, (m_["mean"] - m_["sem"]).min())
    r = top - bot
    lo, hi = (bot - 0.08 * r if bot < 0 else 0), top + 0.60 * r
    pad = 0.045 * (hi - lo)
    for s in soils:
        tops = []
        for tr in treats:
            c = cell(t, sp, s, tr)
            x = XC[s] + DX[tr] * 0.8
            ax.errorbar(x, c["mean"], yerr=c["sem"], color=CW[tr], lw=1.1, capsize=2.5, zorder=3)
            ax.plot(x, c["mean"], "o", ms=6, mfc=CW[tr], mec=CW[tr], zorder=4)
            y = c["mean"] + c["sem"] + pad
            ax.text(x, y, letter(t, sp, s, tr), ha="center", va="bottom", fontsize=10, fontweight="bold")
            tops.append(y + 2.6 * pad)
        st_ = stars(pdro(t, sp, s))
        if st_:
            bracket(ax, s, max(tops), pad, st_, (XC[s] + DX["Optimum"] * 0.8, XC[s] + DX["Severe Drought"] * 0.8))
    ax.axhline(0, color="#333333", lw=0.6, zorder=1)
    ax.set_ylim(lo, hi)
    ax.set_xlim(-0.55, 1.65)
    ax.set_xticks([XC[s] for s in soils])
    ax.set_xticklabels(["Sandy loam", "Silt loam"])

fig = plt.figure(figsize=(7.2, 5.6))
gs = fig.add_gridspec(2, 3, hspace=0.30)
top_axes = [fig.add_subplot(gs[0, 0])]
top_axes += [fig.add_subplot(gs[0, j], sharey=top_axes[0]) for j in (1, 2)]
bot_axes = [fig.add_subplot(gs[1, j], sharex=top_axes[j]) for j in range(3)]
for j, sp in enumerate(SPP):
    ax = top_axes[j]
    dot_panel_log(ax, RML, sp, (1, 500))
    ax.set_title(sp, pad=6)
    if j:
        ax.tick_params(labelleft=False)
    ax.tick_params(labelbottom=False)
    panel_letter(ax, "ABC"[j], -0.24 if j == 0 else -0.07)
    dot_panel_lin(bot_axes[j], TCL, sp)
    panel_letter(bot_axes[j], "DEF"[j], -0.24 if j == 0 else -0.13)
top_axes[0].set_ylabel("RhizoM/L (g m$^{-1}$)")
bot_axes[0].set_ylabel("Excess C per root length\n(mg m$^{-1}$)")
hd4 = [Line2D([], [], marker="o", ms=6, color=CW["Optimum"], lw=1.1, label="Well watered"),
       Line2D([], [], marker="o", ms=6, color=CW["Severe Drought"], lw=1.1, label="Drought")]
fig.legend(handles=hd4, loc="upper center", ncol=2, bbox_to_anchor=(0.53, 1.0), handletextpad=0.5,
           columnspacing=1.5)
fig.subplots_adjust(top=0.90, bottom=0.08, left=0.13, right=0.99, wspace=0.24)
fig.savefig(FIGDIR / "Fig4.png")
plt.close(fig)
print("Saved Fig3.png, Fig4.png and Fig3_Fig4_statistics.csv in", OUT)

# ---------------------------------------------------------------- Fig. S1 (nitrogen)
NT, TNL, NCONT, CNC = "Total Nitrogen", "TN/Length", "Rhizosheath N", "Rhizosheath C:N"
BULKN = SN.BULK_SOIL_NITROGEN_MGN_PER_G
mass_ = GD[MASS].where(GD[MASS] > 0)
GD[NCONT] = (GD[NT] + GD["Soil"].astype(str).map(BULKN) * mass_) / mass_   # measured N per g rhizosheath
GD[CNC] = GD[CONC] / GD[NCONT]                                              # C:N of the rhizosheath soil
NTR = [NT, NCONT, TNL, CNC]
GF.update(SN._fit_trait_models_with_diagnostics(GD, NTR, SN.FORMULA_GLOBAL, levels))
MSN = (GD.melt(id_vars=["Cultivar", "Soil", "Treat"], value_vars=NTR, var_name="trait")
         .dropna(subset=["value"])
         .groupby(["trait", "Cultivar", "Soil", "Treat"], observed=True)["value"]
         .agg(["mean", "sem", "count"]).reset_index())
rows = []
for sp in SPP:
    for s in soils:
        pd_ = SN._get_drought_simple_pvals({t: GF[t] for t in NTR}, s, sp)
        for t in NTR:
            rows.append(dict(kind="drought", trait=t, species=sp, soil=s, treat="", P=pd_[t], letter=""))
    for tr, up in (("Optimum", True), ("Severe Drought", False)):
        cld = SN._soil_cld({t: GF[t] for t in NTR}, {"Treat": tr, "Cultivar": sp}, soils=soils, upper=up)
        for t in NTR:
            p_soil = SN._contrast_p(GF[t], {"Treat": tr, "Soil": soils[0], "Cultivar": sp},
                                    {"Treat": tr, "Soil": soils[1], "Cultivar": sp})
            for s in soils:
                rows.append(dict(kind="soil", trait=t, species=sp, soil=s, treat=tr, P=p_soil,
                                 letter=cld.get(t, {}).get(s, "")))
keys, raw = [], []
for sp in SPP:
    for s in soils:
        for tr in treats:
            v = GD[(GD.Cultivar == sp) & (GD.Soil == s) & (GD.Treat == tr)][NCONT].dropna().to_numpy(float)
            keys.append((sp, s, tr))
            raw.append(float(stats.ttest_1samp(v, BULKN[s], alternative="greater").pvalue))
for (sp, s, tr), p_ in zip(keys, SN._holm_adjust(raw)):
    rows.append(dict(kind="above_bulk", trait=NCONT, species=sp, soil=s, treat=tr, P=p_, letter=""))
STN = pd.DataFrame(rows)
STN.to_csv(STATDIR / "FigS1_statistics.csv", index=False)
# the panel helpers (cell, letter, pdro, pbulk) read MS / ST: point them at the nitrogen tables
MS, ST = MSN, STN

def bar_panel_N(ax, t, sp, ylim, bulk_line=None, dag=False):
    lo, hi = ylim
    pad = 0.045 * (hi - lo)
    for s in soils:
        tops = []
        for tr in treats:
            c = cell(t, sp, s, tr)
            x = XC[s] + DX[tr]
            ax.bar(x, c["mean"], BW, color=CW[tr], hatch="////" if s == "Sandy Loam" else None,
                   edgecolor="white", lw=0, zorder=2)
            ax.errorbar(x, c["mean"], yerr=c["sem"], color="#333333", lw=0.8, capsize=2, zorder=3)
            y = max(c["mean"] + c["sem"], 0) + pad
            if dag:
                dd = daggers(pbulk(sp, s, tr))
                if dd:
                    ax.text(x, y - 0.3 * pad, dd, ha="center", va="bottom", fontsize=10, color="#111111")
                    y += 2.0 * pad
            ax.text(x, y, letter(t, sp, s, tr), ha="center", va="bottom", fontsize=10, fontweight="bold")
            tops.append(y + 2.6 * pad)
        if bulk_line:
            ax.plot([XC[s] - 0.42, XC[s] + 0.42], [bulk_line[s]] * 2, ls=(0, (4, 2.5)), color="#444444",
                    lw=0.9, zorder=4)
        st_ = stars(pdro(t, sp, s))
        if st_:
            bracket(ax, s, max(tops), pad, st_, (XC[s] + DX["Optimum"], XC[s] + DX["Severe Drought"]))
    if lo < 0:
        ax.axhline(0, color="#333333", lw=0.6, zorder=1)
    ax.set_ylim(lo, hi)
    ax.set_xlim(-0.55, 1.65)
    ax.set_xticks([XC[s] for s in soils])
    ax.set_xticklabels(["Sandy loam", "Silt loam"])

def lims(df, frac):
    top = (df["mean"] + df["sem"]).max()
    bot = min(0, (df["mean"] - df["sem"]).min())
    r = top - bot
    return (bot - 0.06 * r if bot < 0 else 0, top + frac * r)

BULKCN = {s: BULK[s] / BULKN[s] for s in soils}
rowsN = [(NT, "Excess rhizosheath N\n(mg plant$^{-1}$)", "row"),
         (NCONT, "Rhizosheath N content\n(mg g$^{-1}$)", "row"),
         (TNL, "Excess N per root length\n(mg m$^{-1}$)", "species"),
         (CNC, "Rhizosheath C:N\n(g g$^{-1}$)", "row")]
fig = plt.figure(figsize=(7.2, 9.6))
gsN = fig.add_gridspec(4, 3, hspace=0.30)
axsN = np.empty((4, 3), dtype=object)
for i, (t, lab, share) in enumerate(rowsN):
    for j, sp in enumerate(SPP):
        kw = {"sharex": axsN[0, j]} if i else {}
        if share == "row" and j:
            kw["sharey"] = axsN[i, 0]
        ax = fig.add_subplot(gsN[i, j], **kw)
        axsN[i, j] = ax
        if share == "row":
            yl = lims(MS[MS.trait == t], 0.75 if t == NCONT else 0.55)
        else:
            yl = lims(MS[(MS.trait == t) & (MS.Cultivar == sp)], 0.55)
        if t == CNC:
            yl = (0, yl[1])
        bar_panel_N(ax, t, sp, yl, bulk_line=(BULKN if t == NCONT else BULKCN if t == CNC else None),
                    dag=(t == NCONT))
        if share == "row" and j:
            ax.tick_params(labelleft=False)
        if i < 3:
            ax.tick_params(labelbottom=False)
        if i == 0:
            ax.set_title(sp, pad=6)
        panel_letter(ax, "ABCDEFGHIJKL"[i * 3 + j], -0.24 if j == 0 else (-0.13 if share == "species" else -0.07))
    axsN[i, 0].set_ylabel(lab)
hdN = [Patch(facecolor=CW["Optimum"], label="Well watered"),
       Patch(facecolor=CW["Severe Drought"], label="Drought"),
       Patch(facecolor="#9A9A9A", hatch="////", edgecolor="white", lw=0, label="Sandy loam"),
       Patch(facecolor="#9A9A9A", label="Silt loam"),
       Line2D([], [], ls=(0, (4, 2.5)), color="#444444", lw=0.9, label="Bulk soil"),
       Line2D([], [], ls="", marker="$\u2020$", ms=7, color="#111111", label="Above bulk soil")]
fig.legend(handles=hdN, loc="upper center", ncol=3, bbox_to_anchor=(0.53, 1.0), handlelength=1.6,
           handletextpad=0.5, columnspacing=1.2)
fig.subplots_adjust(top=0.905, bottom=0.045, left=0.13, right=0.99, wspace=0.18)
fig.savefig(FIGDIR / "FigS1.png")
plt.close(fig)
print("Saved FigS1.png and FigS1_statistics.csv in", OUT)

# ---------------------------------------------------------------- Fig. 5 (response ratios)
from matplotlib.ticker import FixedLocator, NullLocator, FixedFormatter
plt.rcParams.update({"axes.labelsize": 11, "axes.titlesize": 11, "xtick.labelsize": 10,
                     "ytick.labelsize": 10, "legend.fontsize": 10})
DR = SN._drought_ratio_df(species_data)          # drought mesocosm / WW geometric mean, same genotype and soil
SPC, SPM = SN.SPECIES_COLORS, SN.SPECIES_MARKERS
XL, YL = (0.005, 5), (0.008, 8)
TK = [0.01, 0.03, 0.1, 0.3, 1, 3]
C_CON, C_SIZ = "#DCE6F0", "#F4E9D2"
LN = {"one": dict(ls=(0, (5, 3)), color="#222222", lw=1.5),
      "mass": dict(ls=(0, (1, 1.6)), color="#E69F00", lw=2.2),
      "len": dict(ls=(0, (6, 2, 1.5, 2)), color="#0072B2", lw=1.7)}

def plane(ax, strong=False):
    xs = np.logspace(np.log10(XL[0]), np.log10(XL[1]), 200)
    ax.fill_between(xs, np.clip(xs, *YL), YL[1], color=C_CON, alpha=1 if strong else 0.6, lw=0, zorder=0)
    ax.fill_between(xs, YL[0], np.clip(xs, *YL), color=C_SIZ, alpha=1 if strong else 0.6, lw=0, zorder=0)
    ax.plot(xs, xs, zorder=3, **LN["one"])
    ax.axhline(1, zorder=3, **LN["mass"])
    ax.axvline(1, zorder=3, **LN["len"])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*XL)
    ax.set_ylim(*YL)
    ax.set_aspect("equal")
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_locator(FixedLocator(TK))
        a.set_minor_locator(NullLocator())
        a.set_major_formatter(FixedFormatter([f"{t:g}" for t in TK]))
    ax.set_xlabel("Total root length, D / WW")
    ax.set_ylabel("Rhizosheath mass, D / WW")

W, H, s_top, s_bot, gap = 7.2, 7.1, 2.3, 2.75, 0.80
fig = plt.figure(figsize=(W, H))
aA = fig.add_axes([0.80 / W, (H - 0.32 - s_top) / H, s_top / W, s_top / H])
aB = fig.add_axes([0.80 / W, 0.60 / H, s_bot / W, s_bot / H])
aC = fig.add_axes([(0.80 + s_bot + gap) / W, 0.60 / H, s_bot / W, s_bot / H])
plane(aA, strong=True)
lab = dict(fontsize=10, ha="center", va="center", color="#222222", zorder=4, linespacing=1.15)
aA.text(0.065, 2.8, "Fewer roots,\nmore rhizosheath", **lab)
aA.text(0.027, 0.30, "Both down,\nroots more", **lab)
aA.text(0.135, 0.019, "Both down,\nrhizosheath more", **lab)
ld = dict(fontsize=10, ha="left", va="center", color="#222222", textcoords="axes fraction",
          arrowprops=dict(arrowstyle="-", lw=0.8, color="#555555", shrinkA=2, shrinkB=0))
aA.annotate("Both up,\nrhizosheath more", xy=(1.6, 4.6), xytext=(1.05, 0.93), **ld)
aA.annotate("Both up,\nroots more", xy=(3.4, 1.6), xytext=(1.05, 0.70), **ld)
aA.annotate("More roots,\nless rhizosheath", xy=(2.3, 0.12), xytext=(1.05, 0.38), **ld)
DR["origin"] = np.where(DR.genotype.str.contains("African"), "African",
                        np.where(DR.genotype.str.contains("German"), "European", ""))
GMEAN = DR.groupby(["species", "soil", "origin", "genotype"])[["rL", "rM"]].mean().reset_index()  # genotype means (log10)
GC = {("Maize", "European"): "#332288", ("Maize", "African"): "#999933",
      ("Soybean", ""): SPC["Soybean"], ("Cowpea", ""): SPC["Cowpea"]}
GMK = {("Maize", "European"): "o", ("Maize", "African"): "o", ("Soybean", ""): "D", ("Cowpea", ""): "v"}
for ax, soil, ttl in ((aB, "Sandy Loam", "Sandy loam"), (aC, "Silt Loam", "Silt loam")):
    plane(ax)
    for key, h in DR[DR.soil == soil].groupby(["species", "origin"]):          # drought mesocosms
        ax.scatter(10 ** h.rL, 10 ** h.rM, marker=GMK[key], s=18, facecolor="none", edgecolor=GC[key], lw=0.7,
                   alpha=0.55, zorder=2)
    for _, r in GMEAN[GMEAN.soil == soil].iterrows():                         # genotype means
        key = (r.species, r.origin)
        ax.scatter(10 ** r.rL, 10 ** r.rM, marker=GMK[key], s=50, facecolor=GC[key], edgecolor="white", lw=0.7, zorder=4)
    for sp in SPP:                                                              # species means (of genotype means)
        m_ = GMEAN[(GMEAN.soil == soil) & (GMEAN.species == sp)][["rL", "rM"]].mean()
        ax.scatter(10 ** m_.rL, 10 ** m_.rM, marker=SPM[sp], s=200, facecolor="none", edgecolor="black", lw=1.8, zorder=6)
    ax.set_title(ttl, pad=6)
for ax, L_ in ((aA, "A"), (aB, "B"), (aC, "C")):
    ax.text(-0.30, 1.02, L_, transform=ax.transAxes, fontsize=12, fontweight="bold", ha="left", va="bottom")
# legend block 1: symbol table for panels B and C (rows: groups; columns: plant, genotype, species)
lw_in, lh_in = 2.80, 1.78
fx = lambda inch: inch / lw_in
fy = lambda inch: 1 - inch / lh_in
cols = {"Each\nplant": 1.22, "Genotype\nmean": 1.80, "Species\nmean": 2.45}
rows_ = [(("Maize", "European"), "European maize"), (("Maize", "African"), "African maize"),
         (("Soybean", ""), "Soybean"), (("Cowpea", ""), "Cowpea")]
ys = [0.78, 1.05, 1.32, 1.59]
x0 = W - lw_in - 0.08
aL = fig.add_axes([x0 / W, (H - 0.12 - lh_in) / H, lw_in / W, lh_in / H])
aL.axis("off")
T = dict(transform=aL.transAxes, fontsize=10, va="center")
aL.text(0, fy(0.10), "Symbols in B and C", ha="left", fontweight="bold", **T)
for name, x in cols.items():
    aL.text(fx(x), fy(0.44), name, ha="center", linespacing=1.1, **T)
for (key, name), y in zip(rows_, ys):
    aL.text(0, fy(y), name, ha="left", **T)
    aL.scatter([fx(cols["Each\nplant"])], [fy(y)], marker=GMK[key], s=18, facecolor="none", edgecolor=GC[key], lw=0.8,
               clip_on=False)
    aL.scatter([fx(cols["Genotype\nmean"])], [fy(y)], marker=GMK[key], s=50, facecolor=GC[key], edgecolor="white", lw=0.7,
               clip_on=False)
for sp, y in (("Maize", (ys[0] + ys[1]) / 2), ("Soybean", ys[2]), ("Cowpea", ys[3])):
    aL.scatter([fx(cols["Species\nmean"])], [fy(y)], marker=SPM[sp], s=170, facecolor="none", edgecolor="black", lw=1.7,
               clip_on=False)
aL.set_xlim(0, 1)
aL.set_ylim(0, 1)
# legend block 2: lines and shading (all panels)
h2 = [Patch(facecolor=C_CON), Patch(facecolor=C_SIZ), Line2D([], [], **LN["one"]), Line2D([], [], **LN["mass"]),
      Line2D([], [], **LN["len"])]
l2 = ["RhizoM/L rises (contact end)", "RhizoM/L falls (size end)", "RhizoM/L unchanged (1:1)",
      "Rhizosheath mass unchanged", "Root length unchanged"]
fig.legend(handles=h2, labels=l2, title="Lines and shading", title_fontproperties={"size": 10, "weight": "bold"},
           alignment="left", loc="upper left", bbox_to_anchor=(x0 / W, (H - 0.12 - lh_in - 0.08) / H), fontsize=10,
           frameon=False, handlelength=2.2, handletextpad=0.5, labelspacing=0.45, borderaxespad=0, borderpad=0)
fig.savefig(FIGDIR / "Fig5.png", pad_inches=0.02)
plt.close(fig)
print("Saved Fig5.png in", OUT)

# =============================================================================
# SUPPLEMENTARY TABLES S1-S9 (CSV files and one Excel workbook)
#   Statistics come from code_JXB.py's global mixed model and contrast functions.
#   Means are of untransformed data and are not floored at zero.
#   Estimates and 95% CI are on the analysis (transformed) scale listed in Table S3.
# =============================================================================
TABDIR = OUT / "tables"
TABDIR.mkdir(parents=True, exist_ok=True)
NAME = {TRL: "Root length (m)", MASS: "Rhizosheath mass (g)", TOT: "Excess rhizosheath C (mg plant\u207b\u00b9)",
        CONC: "Rhizosheath C content (mg g\u207b\u00b9)", RML: "RhizoM/L (g m\u207b\u00b9)", TCL: "Excess C per root length (mg m\u207b\u00b9)",
        NT: "Excess rhizosheath N (mg plant\u207b\u00b9)", NCONT: "Rhizosheath N content (mg g\u207b\u00b9)",
        TNL: "Excess N per root length (mg m\u207b\u00b9)", CNC: "Rhizosheath C:N (g g\u207b\u00b9)"}
TAB_TR = [TRL, MASS, TOT, CONC, RML, TCL]
N_TR = [NT, NCONT, TNL, CNC]
POSITIVE = {TRL, MASS, RML, CONC, NCONT, CNC}          # % change only for traits that cannot be negative
SOIL_LAB = {"Sandy Loam": "Sandy loam", "Silt Loam": "Silt loam"}
WAT_LAB = {"Optimum": "Well watered", "Severe Drought": "Drought"}
TERMS = [("C(Treat, Sum)", "Water regime"), ("C(Soil, Sum)", "Soil"), ("C(Cultivar, Sum)", "Species"),
         ("C(Treat, Sum):C(Soil, Sum)", "Water regime x Soil"), ("C(Treat, Sum):C(Cultivar, Sum)", "Water regime x Species"),
         ("C(Soil, Sum):C(Cultivar, Sum)", "Soil x Species"),
         ("C(Treat, Sum):C(Soil, Sum):C(Cultivar, Sum)", "Water regime x Soil x Species")]
ORIG = [("Origin (Maize)", "Maize origin"), ("Origin\u00d7Treat", "Maize origin x Water regime"),
        ("Origin\u00d7Soil", "Maize origin x Soil"), ("Origin\u00d7Treat\u00d7Soil", "Maize origin x Water regime x Soil")]
RAND = [("Genotype(Sp)", "Genotype (species)"), ("G\u00d7Treat(Sp)", "Genotype x Water regime (species)"),
        ("G\u00d7Soil(Sp)", "Genotype x Soil (species)")]


def fnum(x):
    if x is None or not np.isfinite(x):
        return ""
    a = abs(x)
    return f"{x:.0f}" if a >= 100 else f"{x:.1f}" if a >= 10 else f"{x:.2f}" if a >= 1 else f"{x:.3f}"


def fp(p):
    return "" if p is None or not np.isfinite(p) else ("<0.001" if p < 0.001 else f"{p:.3f}")


def fci(est, lo, hi):
    return f"{fnum(est)} ({fnum(lo)}, {fnum(hi)})"


def eta_p(r):
    F, d1, d2 = float(np.squeeze(r.fvalue)), float(r.df_num), float(r.df_denom)
    return (F * d1) / (F * d1 + d2) if np.isfinite(F) else np.nan


def raw(t, sp, s, tr):
    v = GD[(GD.Cultivar == sp) & (GD.Soil == s) & (GD.Treat == tr)][t].dropna()
    return v.mean(), (v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan), len(v)


def pct(t, a, b):
    return f"{(b / a - 1) * 100:.0f}" if (t in POSITIVE and a > 0) else "\u2013"


def ci_contrast(t, a, b):
    return SN._contrast_ci(GF[t], dict(Treat=a[0], Soil=a[1], Cultivar=a[2]), dict(Treat=b[0], Soil=b[1], Cultivar=b[2]))


TABLES = {}
# Table S1: genotypes
g1 = GD.dropna(subset=["Geno"]).copy()
g1["Group"] = np.where(g1.Geno.str.contains("African:"), "African", np.where(g1.Geno.str.contains("German:"), "European", ""))
g1["Genotype name"] = g1.Genotype.astype(str).str.replace(r"^(German|African):\s*", "", regex=True).str.strip()
T1 = (g1.groupby(["Cultivar", "Group", "Genotype name"], observed=True).size().reset_index(name="Mesocosms")
        .rename(columns={"Cultivar": "Species"}))
T1["Species"] = pd.Categorical(T1.Species.astype(str), SPP, ordered=True)
TABLES["S1"] = T1.sort_values(["Species", "Group", "Genotype name"]).reset_index(drop=True)

# Table S2: sample sizes
rows = []
for sp in SPP:
    for s in soils:
        for tr in treats:
            h = GD[(GD.Cultivar == sp) & (GD.Soil == s) & (GD.Treat == tr)]
            rows.append({"Species": sp, "Soil": SOIL_LAB[s], "Water regime": WAT_LAB[tr], "Mesocosms": len(h),
                         "Root length": int(h[TRL].notna().sum()), "Rhizosheath mass": int(h[MASS].notna().sum()),
                         "RhizoM/L": int(h[RML].notna().sum()), "C and N": int(h[CONC].notna().sum()),
                         "Excess C and N per root length": int(h[TCL].notna().sum())})
T2 = pd.DataFrame(rows)
base = T2.copy()
for tr in treats + ["Total"]:
    h = base if tr == "Total" else base[base["Water regime"] == WAT_LAB[tr]]
    tot = h.select_dtypes("number").sum()
    T2 = pd.concat([T2, pd.DataFrame([{"Species": "All species", "Soil": "Both soils",
                                       "Water regime": "Total" if tr == "Total" else WAT_LAB[tr], **tot.to_dict()}])],
                   ignore_index=True)
TABLES["S2"] = T2

# Table S3: global mixed model
rows = {"n": {}, "Transformation": {}}
for t in TAB_TR:
    f = GF[t]["fit"]
    rows["n"][NAME[t]] = str(int(f.nobs))
    rows["Transformation"][NAME[t]] = GF[t]["transform"]
    for term, lab in TERMS:
        r = f.term_test(term)
        rows.setdefault(lab, {})[NAME[t]] = f"{fp(float(np.squeeze(r.pvalue)))} ({eta_p(r):.2f})"
    for key, lab in ORIG:
        r = f.origin_test(key)
        rows.setdefault(lab, {})[NAME[t]] = f"{fp(float(np.squeeze(r.pvalue)))} ({eta_p(r):.2f})"
    for key, lab in RAND:
        rows.setdefault(lab, {})[NAME[t]] = f"{f.sd[key]:.3f}; {fp(f.lrt_p[key])}"
TABLES["S3"] = pd.DataFrame(rows).T.reset_index().rename(columns={"index": "Effect"})

# Table S4: planned contrasts legumes vs maize
rows = []
for t in TAB_TR:
    fit = GF[t]["fit"]
    def dm(tr, so, sp):
        new = pd.DataFrame([{"Treat": tr, "Soil": so, "Cultivar": sp}])
        for c, cats in levels.items():
            new[c] = pd.Categorical(new[c], categories=cats, ordered=True)
        return np.asarray(SN.build_design_matrices([fit.model.data.design_info], new, return_type="dataframe")[0], float)[0]
    q = stats.t.ppf(0.975, fit.ddf)
    def test(Lv):
        r = fit.t_test(Lv)
        e, se = float(np.squeeze(r.effect)), float(np.squeeze(r.sd))
        return e, e - q * se, e + q * se, float(np.squeeze(r.pvalue))
    Lsp = {sp: 0.5 * sum(dm("Severe Drought", so, sp) - dm("Optimum", so, sp) for so in soils) for sp in SPP}
    Dsp = {sp: 0.5 * sum(dm("Severe Drought", so, sp) for so in soils) for sp in SPP}
    e1 = test(0.5 * (Lsp["Soybean"] + Lsp["Cowpea"]) - Lsp["Maize"])
    e2 = test(0.5 * (Dsp["Soybean"] + Dsp["Cowpea"]) - Dsp["Maize"])
    rows.append({"Trait": NAME[t], "Transformation": GF[t]["transform"],
                 "Drought effect, legumes - maize (95% CI)": fci(*e1[:3]), "P (drought effect)": fp(e1[3]),
                 "Under drought, legumes - maize (95% CI)": fci(*e2[:3]), "P (under drought)": fp(e2[3])})
TABLES["S4"] = pd.DataFrame(rows)

# Table S5: drought vs well watered within species x soil
rows = []
for t in TAB_TR:
    for sp in SPP:
        for s in soils:
            mw, _, nw = raw(t, sp, s, "Optimum")
            md, _, nd = raw(t, sp, s, "Severe Drought")
            e, lo, hi, p = ci_contrast(t, ("Optimum", s, sp), ("Severe Drought", s, sp))
            rows.append({"Trait": NAME[t], "Species": sp, "Soil": SOIL_LAB[s], "Mean well watered": fnum(mw),
                         "Mean drought": fnum(md), "Change (%)": pct(t, mw, md), "Estimate (95% CI)": fci(e, lo, hi),
                         "P": fp(p)})
TABLES["S5"] = pd.DataFrame(rows)

# Table S6: soil and species effects under drought
rows = {"n (drought)": {}}
for t in TAB_TR:
    res, n_dr = SN._drought_soil_species_anova(GF[t])
    rows["n (drought)"][NAME[t]] = str(n_dr)
    for lab, lab2 in (("Soil", "Soil"), ("Species", "Species"), ("Soil\u00d7Species", "Soil x Species")):
        pv, eta = res[lab]
        rows.setdefault(lab2, {})[NAME[t]] = f"{fp(pv)} ({eta:.2f})"
TABLES["S6"] = pd.DataFrame(rows).T.reset_index().rename(columns={"index": "Effect"})

# Table S7: silt vs sandy loam within species, both water regimes
rows = []
for t in TAB_TR:
    for sp in SPP:
        for tr in treats:
            ma, _, _ = raw(t, sp, "Sandy Loam", tr)
            mb, _, _ = raw(t, sp, "Silt Loam", tr)
            e, lo, hi, p = ci_contrast(t, (tr, "Sandy Loam", sp), (tr, "Silt Loam", sp))
            rows.append({"Trait": NAME[t], "Species": sp, "Water regime": WAT_LAB[tr], "Mean sandy loam": fnum(ma),
                         "Mean silt loam": fnum(mb), "Change (%)": pct(t, ma, mb), "Estimate (95% CI)": fci(e, lo, hi),
                         "P": fp(p)})
TABLES["S7"] = pd.DataFrame(rows)

# Table S8: pairwise species comparisons under drought (Holm)
rows = []
pairs = [("Maize", "Soybean"), ("Maize", "Cowpea"), ("Soybean", "Cowpea")]
for s in soils:
    for t in TAB_TR:
        row = {"Soil": SOIL_LAB[s], "Trait": NAME[t]}
        for sp in SPP:
            m, se, n = raw(t, sp, s, "Severe Drought")
            row[f"{sp} mean \u00b1 SE"] = f"{fnum(m)} \u00b1 {fnum(se)}"
        ps = [SN._contrast_p(GF[t], {"Treat": "Severe Drought", "Soil": s, "Cultivar": a},
                             {"Treat": "Severe Drought", "Soil": s, "Cultivar": b}) for a, b in pairs]
        for (a, b), p in zip(pairs, SN._holm_adjust(ps)):
            row[f"P {a} vs {b}"] = fp(p)
        rows.append(row)
TABLES["S8"] = pd.DataFrame(rows)

# Table S9: rhizosheath N and C:N, drought vs well watered within species x soil
rows = []
for t in N_TR:
    for sp in SPP:
        for s in soils:
            mw, _, _ = raw(t, sp, s, "Optimum")
            md, _, _ = raw(t, sp, s, "Severe Drought")
            e, lo, hi, p = ci_contrast(t, ("Optimum", s, sp), ("Severe Drought", s, sp))
            rows.append({"Trait": NAME[t], "Species": sp, "Soil": SOIL_LAB[s], "Mean well watered": fnum(mw),
                         "Mean drought": fnum(md), "Change (%)": pct(t, mw, md), "Estimate (95% CI)": fci(e, lo, hi),
                         "P": fp(p)})
TABLES["S9"] = pd.DataFrame(rows)
TABLES["S9_transformations"] = pd.DataFrame([{"Trait": NAME[t], "Transformation": GF[t]["transform"],
                                              "n": int(GF[t]["fit"].nobs)} for t in N_TR])

for k, df in TABLES.items():
    df.to_csv(TABDIR / f"Table{k}.csv", index=False, encoding="utf-8-sig")
with pd.ExcelWriter(TABDIR / "Supplementary_Tables.xlsx") as xw:
    for k, df in TABLES.items():
        df.to_excel(xw, sheet_name=f"Table {k}"[:31], index=False)
print("Saved Tables S1-S9 (CSV and Supplementary_Tables.xlsx) in", TABDIR)

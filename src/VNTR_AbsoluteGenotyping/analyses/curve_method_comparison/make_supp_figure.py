"""Supplementary figure: Stage 1 regression methods compared (test people).

Reads only the saved summary tables in results/ (no refitting):
  stage1_metrics.tsv, stage1_paired.tsv, stage1_by_spread.tsv, stage1_timing.tsv
Writes figures/supp_stage1_methods.png and .pdf.

    python analyses/curve_method_comparison/make_supp_figure.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HERE = Path(__file__).resolve().parent
R, F = HERE / "results", HERE / "figures"

NAMES = {
    "ridge_iso": "Ridge score → isotonic (current)",
    "huber": "Huber robust regression",
    "svr": "Support-vector regression",
    "rf": "Random forest",
    "gbm": "Gradient-boosted trees",
    "ridge_lin": "Ridge regression only",
    "ridge_ts": "Ridge score → Theil–Sen line",
    "knn": "k-nearest neighbours",
    "single_iso": "Best single signal → isotonic (previous)",
    "mean": "Training-people mean (no signals)",
}
CUR, GREY, INK, INK2 = "#257de0", "#9a9a9a", "#191919", "#666666"
SPREADS = ["0", "1", "2-4", "5-19", "20-99", ">=100"]
SPREAD_LBL = ["0", "1", "2–4", "5–19", "20–99", "≥100"]

met = pd.read_csv(R / "stage1_metrics.tsv", sep="\t").query("people == 'test'").set_index("method")
pair = pd.read_csv(R / "stage1_paired.tsv", sep="\t").query("people == 'test'").set_index("method")
spr = pd.read_csv(R / "stage1_by_spread.tsv", sep="\t").query("people == 'test'")
tim = pd.read_csv(R / "stage1_timing.tsv", sep="\t").set_index("method")

order = met.sort_values("mean_abs_err").index.tolist()          # best first
ml = [m for m in order if m != "mean"]                           # methods using the signals
n_people = int(pair["n_people"].iloc[0])

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": "#bdbdbd",
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(11, 8.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.0], height_ratios=[1.0, 1.0],
                      left=0.215, right=0.975, top=0.94, bottom=0.08, wspace=0.08, hspace=0.42)


def ylabels(ax, methods, show):
    ax.set_yticks(range(len(methods)))
    ax.set_yticklabels([NAMES[m] for m in methods] if show else [])
    for t, m in zip(ax.get_yticklabels(), methods):
        if m == "ridge_iso":
            t.set_fontweight("bold")
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)


# A: mean absolute error, all methods
ax = fig.add_subplot(gs[0, 0])
v = met.loc[order, "mean_abs_err"].values
ax.barh(range(len(order)), v, height=0.62, color=[CUR if m == "ridge_iso" else GREY for m in order])
for i, x in enumerate(v):
    ax.text(x + 0.02, i, f"{x:.3f}", va="center", fontsize=8, color=INK)
ylabels(ax, order, True)
ax.set_xlim(0, 2.0)
ax.set_xlabel("mean absolute error (repeat units)")
ax.grid(axis="x", color="#ececec", lw=0.8); ax.set_axisbelow(True)
ax.text(-0.02, 1.06, "A", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right",
        va="bottom", color=INK)
ax.set_title(f"Error on the {n_people} test people", loc="left", fontsize=9.5, color=INK, pad=8)

# B: paired extra error per person vs current, 95% CI
ax = fig.add_subplot(gs[0, 1])
others = [m for m in ml if m != "ridge_iso"]
d = pair.loc[others]
y = np.arange(1, len(others) + 1)
ax.axvline(0, color=CUR, lw=1.5)
ax.errorbar(d["mean_err_diff"], y, xerr=[d["mean_err_diff"] - d["ci95_lo"], d["ci95_hi"] - d["mean_err_diff"]],
            fmt="o", ms=5.5, color=INK, ecolor=INK2, elinewidth=1.3, capsize=2.5)
for yi, m in zip(y, others):
    nb = int(round(d.loc[m, "people_better"] * n_people))
    ax.text(0.205, yi, f"{nb} of {n_people}", va="center", ha="right", fontsize=8, color=INK2)
ax.text(0.205, 0, "people better\nthan current", va="center", ha="right", fontsize=7.5, color=INK2)
ylabels(ax, ["ridge_iso"] + others, False)
ax.set_ylim(len(others) + 0.6, -0.6)
ax.set_xlim(-0.01, 0.21)
ax.set_xlabel("extra error per person vs current method (units; 95% CI)")
ax.grid(axis="x", color="#ececec", lw=0.8); ax.set_axisbelow(True)
ax.text(-0.02, 1.06, "B", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right",
        va="bottom", color=INK)
ax.set_title("Paired with the current method (right = worse)", loc="left", fontsize=9.5,
             color=INK, pad=8)

# C: relative error by repeat variability (heatmap)
ax = fig.add_subplot(gs[1, 0])
piv = spr.pivot(index="method", columns="spread", values="mean_abs_err").loc[ml, SPREADS]
rel = piv.div(piv.loc["ridge_iso"], axis=1)
cmap = LinearSegmentedColormap.from_list("div", ["#1f5fae", "#84b9f3", "#efefef", "#f4a3a3", "#c8282a"])
norm = TwoSlopeNorm(vmin=0.6, vcenter=1.0, vmax=1.4)
ax.imshow(rel.values, cmap=cmap, norm=norm, aspect="auto")
for i in range(rel.shape[0]):
    for j in range(rel.shape[1]):
        r = rel.values[i, j]
        txt = f"{piv.values[i, j]:.2f}" if i == 0 else f"{r:.2f}×"
        ax.text(j, i, txt, ha="center", va="center", fontsize=7.6,
                color="white" if abs(r - 1) > 0.28 else INK, fontweight="bold" if i == 0 else None)
ax.set_xticks(range(len(SPREADS))); ax.set_xticklabels(SPREAD_LBL)
ax.set_yticks(range(len(ml))); ax.set_yticklabels([NAMES[m] for m in ml])
ax.get_yticklabels()[0].set_fontweight("bold")
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_xticks(np.arange(-0.5, len(SPREADS)), minor=True)
ax.set_yticks(np.arange(-0.5, len(ml)), minor=True)
ax.grid(which="minor", color="white", lw=2); ax.tick_params(which="minor", length=0)
ncalls = spr.query("method == 'ridge_iso'").set_index("spread").loc[SPREADS, "n_calls"]
ax.set_xlabel("spread of lengths among training people at the repeat (units)\n"
              + "   ".join(f"{s}: {n/1e3:,.0f}k" for s, n in zip(SPREAD_LBL, ncalls)) + " calls",
              fontsize=8.5)
ax.text(-0.02, 1.06, "C", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right",
        va="bottom", color=INK)
ax.set_title("Error relative to current, by repeat variability\n"
             "(top row: current error in units; blue = less, red = more)",
             loc="left", fontsize=9.5, color=INK, pad=8)

# D: fit time
ax = fig.add_subplot(gs[1, 1])
t = tim.loc[ml, "ms_per_repeat"]
y = np.arange(len(ml))
ax.hlines(y, 1, t.values, color="#d6d6d6", lw=1.5)
ax.scatter(t.values, y, s=40, color=[CUR if m == "ridge_iso" else INK for m in ml], zorder=3)
for yi, x in zip(y, t.values):
    ax.text(x * 1.18, yi, f"{x:.0f} ms", va="center", fontsize=8, color=INK2)
ylabels(ax, ml, False)
ax.set_xscale("log"); ax.set_xlim(1, 3000)
ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(["1", "10", "100", "1,000"])
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_xlabel("fit time per repeat (ms, one CPU core, log scale)")
ax.grid(axis="x", color="#ececec", lw=0.8); ax.set_axisbelow(True)
ax.text(-0.02, 1.06, "D", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right",
        va="bottom", color=INK)
ax.set_title("Computational cost", loc="left", fontsize=9.5, color=INK, pad=8)

F.mkdir(exist_ok=True)
for ext in ("png", "pdf"):
    fig.savefig(F / f"supp_stage1_methods.{ext}", dpi=300, facecolor="white")
print("wrote", F / "supp_stage1_methods.png")

"""DRAFT main figure 1: how accurate are the three tools on standard data (the 52 test people;
NovaSeq 6000, PCR-free, 2x150, as in training)?  All panels use the test calls all three tools made.

  A  median absolute error (bp) per tool and spread group, with guessing the training people's average
     at the repeat as a reference row
  B  improvement over guessing the training people's average at the repeat, per spread group
  C  mean within-repeat correlation (Pearson r), per spread group
  D  estimate vs long-read truth (bp, linear axes) for three spread groups x three tools; density
     (hexbin, log colour).  All six groups, and log / difference-from-average versions, are in the
     supplement (fig_scatter_tools*.png).

Paper metrics: src/VNTR_Benchmark/group_metrics.py (estimates rounded to whole units, floored at 0).

    python src/paper_figures/fig1_draft.py  -> src/paper_figures/fig1_draft.{png,pdf}
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from matplotlib.colors import LinearSegmentedColormap, LogNorm, SymLogNorm, TwoSlopeNorm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "VNTR_Benchmark"))
import compare_by_group as cbg  # noqa: E402
from group_metrics import LABELS, PRETTY, score  # noqa: E402

INK, INK2 = "#191919", "#666666"
TOOLS = [("vntrlen", "vntrlen"), ("danbing_bc_ols", "danbing-tk"), ("gangstr", "GangSTR")]
SCATTER_GROUPS = ["1-24", "100-299", ">=1000"]
CMAP = LinearSegmentedColormap.from_list("div", ["#c8282a", "#f4a3a3", "#f7f7f7", "#84b9f3", "#1757ac"])
NORM = TwoSlopeNorm(vmin=-0.25, vcenter=0.0, vmax=1.0)

d = cbg.load()
common = d.filter(pl.all_horizontal([pl.col(t).is_finite() for t in cbg.TOOLS]))
res = {t: score(common, t, pooled=False) for t, _ in TOOLS}
common = common.with_columns(truth_bp=pl.col("truth") * pl.col("bp_per_unit"),
                             **{f"{t}_bp": pl.col(t).round().clip(lower_bound=0) * pl.col("bp_per_unit")
                                for t, _ in TOOLS + [("baseline", "")]})
MED = {t: common.group_by("spread").agg(m=(pl.col(f"{t}_bp") - pl.col("truth_bp")).abs().median())
       for t, _ in TOOLS + [("baseline", "")]}

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "text.color": INK, "axes.edgecolor": "#bdbdbd",
                     "xtick.color": INK2, "ytick.color": INK2})
fig = plt.figure(figsize=(11.5, 14.2))


def fmt(v):
    return f"{v:.2f}" if abs(v) < 10 else f"{v:.0f}"


ROWS_A = TOOLS + [("baseline", "guess the average")]
axa = fig.add_gridspec(1, 1, left=0.115, right=0.6, top=0.95, bottom=0.865)[0, 0]
ax = fig.add_subplot(axa)
vals = np.array([[MED[t].filter(pl.col("spread") == s_)["m"].item() for s_ in LABELS] for t, _ in ROWS_A])
ax.imshow(vals, cmap="Reds", norm=SymLogNorm(linthresh=1, vmin=0, vmax=max(vals.max(), 10)), aspect="auto")
for a in range(vals.shape[0]):
    for b in range(vals.shape[1]):
        v = vals[a, b]
        ax.text(b, a, f"{v:,.0f}" if v >= 1 or v == 0 else f"{v:.1f}", ha="center", va="center", fontsize=8,
                color="white" if v > 0.25 * vals.max() and v > 30 else INK, fontweight="bold" if a == 0 else None)
ax.set_yticks(range(len(ROWS_A)), [lab for _, lab in ROWS_A], color=INK)
ax.get_yticklabels()[0].set_fontweight("bold")
ax.get_yticklabels()[-1].set_color(INK2)
ax.set_xticks(range(len(LABELS)), [PRETTY[s_] for s_ in LABELS], color=INK)
ax.set_xlabel("spread of lengths among training people at the repeat (bp)")
ax.tick_params(length=0)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_xticks([b - 0.5 for b in range(len(LABELS) + 1)], minor=True)
ax.set_yticks([a - 0.5 for a in range(len(ROWS_A) + 1)], minor=True)
ax.grid(which="minor", color="white", lw=2)
ax.tick_params(which="minor", length=0)
ax.set_title("Median absolute error (bp)", fontsize=10, fontweight="bold", pad=8)
ax.text(0.0, 1.04, "A", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
fig.text(0.62, 0.905, "Half of all calls in the group are off by\nat most this many bp.  Estimates rounded to\n"
         "whole repeat units; 0 = at least half the\ncalls are exactly right.", fontsize=7.6, color=INK2, va="center")

top = fig.add_gridspec(1, 2, left=0.115, right=0.985, top=0.79, bottom=0.715, wspace=0.05)
for c, (metric, title) in enumerate([("improvement", "Improvement over guessing the average"),
                                     ("repeat_r", "Mean within-repeat correlation (Pearson r)")]):
    ax = fig.add_subplot(top[0, c])
    vals = np.array([[res[t].filter(pl.col("spread") == s)[metric].item() for s in LABELS] for t, _ in TOOLS])
    ax.imshow(np.clip(vals, -0.25, 1), cmap=CMAP, norm=NORM, aspect="auto")
    for a in range(vals.shape[0]):
        for b in range(vals.shape[1]):
            v = vals[a, b]
            ax.text(b, a, fmt(v), ha="center", va="center", fontsize=8,
                    color="white" if v > 0.62 or v < -0.15 else INK, fontweight="bold" if a == 0 else None)
    ax.set_yticks(range(len(TOOLS)), [lab for _, lab in TOOLS] if c == 0 else [], color=INK)
    if c == 0:
        ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_xticks(range(len(LABELS)), [PRETTY[s] for s in LABELS], color=INK)
    ax.set_xlabel("spread of lengths among training people at the repeat (bp)")
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([b - 0.5 for b in range(len(LABELS) + 1)], minor=True)
    ax.set_yticks([a - 0.5 for a in range(len(TOOLS) + 1)], minor=True)
    ax.grid(which="minor", color="white", lw=2)
    ax.tick_params(which="minor", length=0)
    ax.set_title(title, fontsize=10, fontweight="bold", pad=8)
    ax.text(0.0, 1.04, "BC"[c], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
cr = "   ".join(f"{lab} {d[t].is_finite().fill_null(False).mean():.0%}" for t, lab in TOOLS)
fig.text(0.115, 0.678, f"A–C: {common.height / 1e6:.2f} million test calls (52 people, {common['locus_id'].n_unique():,} "
         f"repeats) that all three tools made.  Share of all test calls each tool made: {cr}.",
         fontsize=7.8, color=INK2)

# C: 3 x 3 density scatter, rows = tools, columns = spread groups
fig.text(0.03, 0.645, "D", fontsize=13, fontweight="bold")
fig.text(0.055, 0.645, "Estimate vs true length", fontsize=10, fontweight="bold")
gs = fig.add_gridspec(3, 3, left=0.2, right=0.86, top=0.62, bottom=0.045, wspace=0.22, hspace=0.12)
for j, s in enumerate(SCATTER_GROUPS):
    g = common.filter(pl.col("spread") == s)
    x = g["truth_bp"].to_numpy().astype(float)
    lim = (0, float(np.percentile(x, 99.5)) * 1.1)
    for i, (t, lab) in enumerate(TOOLS):
        ax = fig.add_subplot(gs[i, j])
        y = np.clip(g[f"{t}_bp"].to_numpy().astype(float), *lim)
        hb = ax.hexbin(x, y, gridsize=40, extent=(*lim, *lim), cmap="Blues", norm=LogNorm(1, 1e4), mincnt=1,
                       linewidths=0)
        ax.plot(lim, lim, color="#c8282a", lw=0.8, ls="--")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_aspect("equal")
        ax.locator_params(nbins=4)
        ax.tick_params(labelsize=7)
        ax.ticklabel_format(style="plain")
        if i < 2:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("true length (bp)", fontsize=8)
        if i == 0:
            ax.set_title(f"{PRETTY[s]} bp spread\n{g.height / 1e3:,.0f}k calls", fontsize=9)
        if j == 0:
            ax.set_ylabel(f"{lab}\nestimate (bp)", fontsize=9, fontweight="bold" if i == 0 else None, color=INK)
        r = res[t].filter(pl.col("spread") == s)["improvement"].item()
        ax.text(0.04, 0.95, f"improvement {fmt(r)}", transform=ax.transAxes, fontsize=7, va="top", color=INK2)
cax = fig.add_axes([0.885, 0.22, 0.012, 0.25])
fig.colorbar(hb, cax=cax, label="calls per hexagon")
fig.text(0.2, 0.012, "Dashed line: estimate = truth.  Axes run to 1.1 × the 99.5th percentile of true length in the group; "
         "estimates beyond it are drawn at the edge.", fontsize=7.2, color=INK2)
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig1_draft.{ext}", dpi=250, facecolor="white")
print("wrote", HERE / "fig1_draft.png")

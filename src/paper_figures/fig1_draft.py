"""DRAFT main figure 1: how accurate are the three tools on standard data (the 52 test people;
NovaSeq 6000, PCR-free, 2x150, as in training)?  All panels use the test calls all three tools made.

  A  mean absolute error (bp) per tool and spread group
     (A-C in one row, each with guessing the training people's average at the repeat as a reference row;
     its correlation and improvement are 0 by definition)
  B  mean within-repeat correlation (Pearson r), per spread group
  C  improvement over guessing the training people's average at the repeat, per spread group
  D  estimate vs long-read truth (bp, linear axes) for five spread groups (all but 0 bp) x three tools; density
     (hexbin, log colour).  All six groups, and log / difference-from-average versions, are in the
     supplement (fig_scatter_tools*.png).
  E  spread of the within-repeat correlations (smoothed histogram, mirrored at -1 and 1) per tool, for
     the same five groups, over repeats where the tool varied its answer; the share where it gave every
     person the same answer is printed in each panel.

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
from scipy.stats import gaussian_kde
from matplotlib.colors import LinearSegmentedColormap, LogNorm, SymLogNorm, TwoSlopeNorm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "VNTR_Benchmark"))
sys.path.insert(0, str(HERE))
import compare_by_group as cbg  # noqa: E402
import style  # noqa: E402
from group_metrics import LABELS, PRETTY, score  # noqa: E402

INK, INK2 = "#191919", "#666666"
TOOLS = [("vntrlen", "vntrlen"), ("danbing_bc_ols", "danbing-tk"), ("gangstr", "GangSTR")]
SCATTER_GROUPS = ["1-24", "25-99", "100-299", "300-999", ">=1000"]
CMAP = style.DIVERGING
NORM = TwoSlopeNorm(vmin=-0.25, vcenter=0.0, vmax=1.0)

d = cbg.load()
common = d.filter(pl.all_horizontal([pl.col(t).is_finite() for t in cbg.TOOLS]))
res = {t: score(common, t, pooled=False) for t, _ in TOOLS}
common = common.with_columns(truth_bp=pl.col("truth") * pl.col("bp_per_unit"),
                             **{f"{t}_bp": pl.col(t).round().clip(lower_bound=0) * pl.col("bp_per_unit")
                                for t, _ in TOOLS + [("baseline", "")]})
MED = {t: common.group_by("spread").agg(m=(pl.col(f"{t}_bp") - pl.col("truth_bp")).abs().mean())
       for t, _ in TOOLS + [("baseline", "")]}

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "text.color": INK, "axes.edgecolor": "#bdbdbd",
                     "xtick.color": INK2, "ytick.color": INK2})
FIG_H = 12.9
fig = plt.figure(figsize=(13, FIG_H))


def yf(inch):
    """Figure fraction for a distance in inches from the top."""
    return 1 - inch / FIG_H



def fmt(v):
    return f"{v:.2f}" if abs(v) < 10 else f"{v:.0f}"


ROWS = TOOLS + [("baseline", "guess the average")]
MEDV = np.array([[MED[t].filter(pl.col("spread") == s_)["m"].item() for s_ in LABELS] for t, _ in ROWS])
PANELS = [("Mean Absolute Error\n(bp)", MEDV, "med"),
          ("Mean Within-Repeat\nPearson Correlation",
           np.array([[res[t].filter(pl.col("spread") == s_)["repeat_r"].item() for s_ in LABELS] for t, _ in TOOLS]
                    + [[0.0] * len(LABELS)]), "div"),
          ("Improvement over Guessing\nthe Average",
           np.array([[res[t].filter(pl.col("spread") == s_)["improvement"].item() for s_ in LABELS] for t, _ in TOOLS]
                    + [[0.0] * len(LABELS)]), "div")]
top = fig.add_gridspec(1, 3, left=0.11, right=0.99, top=yf(0.51), bottom=yf(1.58), wspace=0.05)
for c, (title, vals, kind) in enumerate(PANELS):
    ax = fig.add_subplot(top[0, c])
    keys = [t for t, _ in TOOLS] + ["guess"]
    mnorm = SymLogNorm(linthresh=1, vmin=0, vmax=max(MEDV.max(), 10))
    rgba = np.zeros(vals.shape + (4,))
    for a, key in enumerate(keys):
        # each tool its own colour, white at 0; below 0 one muted red
        cm, nm = (style.tool_seq(key), mnorm) if kind == "med" else (style.tool_div(key), NORM)
        for b in range(vals.shape[1]):
            v = vals[a, b] if kind == "med" else np.clip(vals[a, b], -0.25, 1)
            rgba[a, b] = cm(nm(v))
            txt = f"{vals[a, b]:,.0f}" if kind == "med" else fmt(vals[a, b])
            ax.text(b, a, txt, ha="center", va="center", fontsize=7.2, color=style.text_on(cm, nm, v),
                    fontweight="bold" if a == 0 else None)
    ax.imshow(rgba, aspect="auto")
    ax.set_yticks(range(len(ROWS)), [lab for _, lab in ROWS] if c == 0 else [], color=INK)
    if c == 0:
        ax.get_yticklabels()[0].set_fontweight("bold")
        ax.get_yticklabels()[-1].set_color(INK2)
    ax.set_xticks(range(len(LABELS)), [PRETTY[s_] for s_ in LABELS], color=INK, fontsize=7, rotation=35,
                  ha="right", rotation_mode="anchor")
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([b - 0.5 for b in range(len(LABELS) + 1)], minor=True)
    ax.set_yticks([a - 0.5 for a in range(len(ROWS) + 1)], minor=True)
    ax.grid(which="minor", color="white", lw=1.6)
    ax.tick_params(which="minor", length=0)
    ax.set_title(title, fontsize=9.5, fontweight="bold", pad=6)
    ax.text(-0.02 if c else -0.02, 1.08, "ABC"[c], transform=ax.transAxes, fontsize=13, fontweight="bold",
            ha="right", va="bottom")
fig.text(0.55, yf(2.14), "VNTR core spread (in bp) among training cohort", ha="center", fontsize=8.5)

# D: 3 x 5 density scatter, rows = tools, columns = spread groups
fig.text(0.03, yf(2.6), "D", fontsize=13, fontweight="bold")
fig.text(0.055, yf(2.6), "Comparison of Long-Read Genotypes with Tool Estimates", fontsize=10, fontweight="bold")
gs = fig.add_gridspec(3, len(SCATTER_GROUPS), left=0.085, right=0.9, top=yf(3.16), bottom=yf(9.64), wspace=0.3, hspace=0.12)
for j, s in enumerate(SCATTER_GROUPS):
    g = common.filter(pl.col("spread") == s)
    x = g["truth_bp"].to_numpy().astype(float)
    lim = (0, float(np.percentile(x, 99.5)) * 1.1)
    for i, (t, lab) in enumerate(TOOLS):
        ax = fig.add_subplot(gs[i, j])
        y = np.clip(g[f"{t}_bp"].to_numpy().astype(float), *lim)
        hb = ax.hexbin(x, y, gridsize=40, extent=(*lim, *lim), cmap=style.tool_seq(t if t != "danbing_bc_ols" else "danbing"),
                       norm=LogNorm(1, 1e4), mincnt=1, linewidths=0)
        if j == len(SCATTER_GROUPS) - 1:
            pos = ax.get_position()
            cax = fig.add_axes([0.915, pos.y0 + 0.15 * pos.height, 0.01, 0.7 * pos.height])
            fig.colorbar(hb, cax=cax).ax.tick_params(labelsize=7)
            if i == 1:
                cax.set_ylabel("calls per hexagon", fontsize=8)
        ax.plot(lim, lim, color="#191919", lw=0.7, ls="--")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_aspect("equal")
        ax.locator_params(nbins=4)
        ax.tick_params(labelsize=7)
        ax.ticklabel_format(style="plain")
        if i < 2:
            ax.set_xticklabels([])
        if i == 0:
            ax.set_title(f"{PRETTY[s]} bp spread\n{g.height / 1e3:,.0f}k calls", fontsize=9)
        if j == 0:
            ax.set_ylabel(f"{lab}\nestimate (bp)", fontsize=9, fontweight="bold" if i == 0 else None, color=INK)
        r = res[t].filter(pl.col("spread") == s)["improvement"].item()
        ax.text(0.04, 0.95, f"improvement {fmt(r)}", transform=ax.transAxes, fontsize=7, va="top", color=INK2)
fig.text((0.085 + 0.9) / 2, yf(9.98), "long-read genotype length (bp)", ha="center", fontsize=9)

# E: smoothed spread of the within-repeat correlations, same five groups, in line with D
from group_metrics import MIN_PEOPLE_R  # noqa: E402
RR = {t: (common.with_columns(_e=pl.col(t).round().clip(lower_bound=0)).group_by("spread", "locus_id")
          .agg(n=pl.len(), st=pl.col("truth").std(), se=pl.col("_e").std(), r=pl.corr("_e", "truth"))
          .filter((pl.col("n") >= MIN_PEOPLE_R) & (pl.col("st") > 0))
          .with_columns(flat=~(pl.col("se") > 0), r=pl.col("r").fill_nan(0.0)))
      for t, _ in TOOLS}
fig.text(0.03, yf(10.45), "E", fontsize=13, fontweight="bold")
fig.text(0.055, yf(10.45), "Within-Repeat Pearson Correlation Across VNTRs", fontsize=10, fontweight="bold")
ge = fig.add_gridspec(1, len(SCATTER_GROUPS), left=0.085, right=0.9, top=yf(10.85), bottom=yf(12.25), wspace=0.3)
xs = np.linspace(-1, 1, 401)
for j, s in enumerate(SCATTER_GROUPS):
    ax = fig.add_subplot(ge[0, j])
    for i, (t, lab) in enumerate(TOOLS):
        g = RR[t].filter(pl.col("spread") == s)
        r = g.filter(~pl.col("flat"))["r"].to_numpy()
        kde = gaussian_kde(np.concatenate([r, 2 - r, -2 - r]), bw_method=0.06 * 3 ** 0.2)  # mirrored at -1, 1
        yv = kde(xs) * 3
        col = style.TOOL[t if t != "danbing_bc_ols" else "danbing"]
        ax.fill_between(xs, yv, color=col, alpha=0.18, lw=0)
        ax.plot(xs, yv, color=col, lw=1.6, label=lab)
        ax.text(0.03, 0.95 - 0.13 * i, f"{100 * g['flat'].mean():.0f}%", transform=ax.transAxes, va="top",
                fontsize=7, color=col, fontweight="bold")
    if j == 0:
        ax.text(0.03, 1.13, "same answer for everyone:", transform=ax.transAxes, va="top", fontsize=7, color=INK2)
        ax.set_ylabel("density of repeats", fontsize=8.5)
    if j == len(SCATTER_GROUPS) - 1:
        ax.legend(frameon=False, fontsize=7.5, loc="center left", bbox_to_anchor=(1.04, 0.5))
    ax.axvline(0, color="#bdbdbd", lw=0.6)
    ax.set_xlim(-1, 1)
    ax.set_ylim(bottom=0)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1])
    ax.tick_params(labelsize=7)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.text((0.085 + 0.9) / 2, yf(12.68), "within-repeat Pearson correlation", ha="center", fontsize=9)
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig1_draft.{ext}", dpi=250, facecolor="white")
print("wrote", HERE / "fig1_draft.png")

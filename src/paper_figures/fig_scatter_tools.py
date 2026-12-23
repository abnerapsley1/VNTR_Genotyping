"""Estimate vs long-read truth for vntrlen, danbing-tk (bias-corrected, per-repeat line) and GangSTR,
one panel per tool x repeat-variability group, on the test calls all three tools made.
Density (hexbin, log colour) because there are ~2 million points. Estimates rounded to whole units.

  fig_scatter_tools.png            combined length (bp), log-log, y = x line
  fig_scatter_tools_linear.png     the same on linear axes (0 to 1.1 x the 99.5th percentile of truth)
  fig_scatter_tools_deviation.png  each person's difference from the training people's average at the
                                   repeat (bp): truth - average vs estimate - average, symmetric log axes.
                                   Shows whether a tool tells people apart, which raw lengths hide
                                   (they are dominated by differences between repeats).

    python src/paper_figures/fig_scatter_tools.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from matplotlib.colors import LogNorm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "VNTR_Benchmark"))
import compare_by_group as cbg  # noqa: E402
from group_metrics import LABELS, PRETTY  # noqa: E402

TOOLS = [("vntrlen", "vntrlen"), ("danbing_bc_ols", "danbing-tk"), ("gangstr", "GangSTR")]
INK, INK2 = "#191919", "#666666"
sys.path.insert(0, str(HERE))
import style  # noqa: E402
CMAP = style.SEQUENTIAL

d = cbg.load()
c = d.filter(pl.all_horizontal([pl.col(t).is_finite() for t in cbg.TOOLS]))
c = c.with_columns(truth_bp=pl.col("truth") * pl.col("bp_per_unit"), base_bp=pl.col("baseline") * pl.col("bp_per_unit"),
                   **{f"{t}_bp": pl.col(t).round().clip(lower_bound=0) * pl.col("bp_per_unit") for t, _ in TOOLS})
print(f"{c.height:,} common calls")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "text.color": INK, "axes.edgecolor": "#bdbdbd",
                     "xtick.color": INK2, "ytick.color": INK2})


def symlog(v, t=10.0):
    """signed log10(1 + |v|/t): a symmetric log scale that is linear near 0"""
    return np.sign(v) * np.log10(1 + np.abs(v) / t)


def grid(kind: str):
    fig, axes = plt.subplots(3, 6, figsize=(15, 7.6), gridspec_kw=dict(left=0.06, right=0.93, top=0.88, bottom=0.09,
                                                                        wspace=0.28, hspace=0.22))
    for j, s in enumerate(LABELS):
        g = c.filter(pl.col("spread") == s)
        if kind == "raw":
            x = np.log10(np.clip(g["truth_bp"].to_numpy(), 1, None))
            ys = {t: np.log10(np.clip(g[f"{t}_bp"].to_numpy(), 1, None)) for t, _ in TOOLS}
            lo, hi = np.percentile(x, 0.5), np.percentile(x, 99.5)
            pad = 0.15 * (hi - lo) + 0.1
            lim = (lo - pad, hi + pad)
        elif kind == "linear":
            x = g["truth_bp"].to_numpy().astype(float)
            ys = {t: g[f"{t}_bp"].to_numpy().astype(float) for t, _ in TOOLS}
            lim = (0, np.percentile(x, 99.5) * 1.1)
        else:
            x = symlog(g["truth_bp"].to_numpy() - g["base_bp"].to_numpy())
            ys = {t: symlog(g[f"{t}_bp"].to_numpy() - g["base_bp"].to_numpy()) for t, _ in TOOLS}
            m = max(np.percentile(np.abs(x), 99.5), 0.3) * 1.25
            lim = (-m, m)
        for i, (t, lab) in enumerate(TOOLS):
            ax = axes[i, j]
            y = np.clip(ys[t], *lim)
            hb = ax.hexbin(x, y, gridsize=45, extent=(*lim, *lim), cmap=style.tool_seq("danbing" if t == "danbing_bc_ols" else t), norm=LogNorm(1, 1e5), mincnt=1,
                           linewidths=0)
            ax.plot(lim, lim, color="#191919", lw=0.7, ls="--")
            if j == len(LABELS) - 1:
                pos = ax.get_position()
                cb = fig.colorbar(hb, cax=fig.add_axes([0.945, pos.y0 + 0.1 * pos.height, 0.008, 0.8 * pos.height]))
                cb.ax.tick_params(labelsize=6.5)
                if i == 1:
                    cb.set_label("calls per hexagon", fontsize=8)
            if kind == "deviation":
                ax.axhline(0, color="#9e9e9e", lw=0.5)
                ax.axvline(0, color="#9e9e9e", lw=0.5)
            ax.set_xlim(lim)
            ax.set_ylim(lim)
            ax.set_aspect("equal")
            ax.locator_params(nbins=4)
            ticks = ax.get_xticks()
            ticks = [v for v in ticks if lim[0] <= v <= lim[1]]
            lab_fn = {"raw": lambda v: f"{10 ** v:,.0f}", "linear": lambda v: f"{v:,.0f}",
                      "deviation": lambda v: f"{np.sign(v) * 10 * (10 ** abs(v) - 1):,.0f}"}[kind]
            ax.set_xticks(ticks, [lab_fn(v) for v in ticks], fontsize=6.5, rotation=0)
            ax.set_yticks(ticks, [lab_fn(v) for v in ticks], fontsize=6.5)
            if i == 0:
                ax.set_title(f"{PRETTY[s]} bp spread\n{g.height / 1e3:,.0f}k calls", fontsize=8.5)
            if j == 0:
                ax.set_ylabel(f"{lab}\nestimate" + (" − average (bp)" if kind == "deviation" else " (bp)"),
                              fontsize=8.5, fontweight="bold" if i == 0 else None)
            if i == 2:
                ax.set_xlabel("truth − average (bp)" if kind == "deviation" else "true length (bp)", fontsize=8)
    title = {"raw": "Estimate vs true combined length (log scale)",
             "linear": "Estimate vs true combined length",
             "deviation": "Each person's difference from the training people's average at the repeat: estimate vs truth"}[kind]
    fig.suptitle(title, fontsize=11, fontweight="bold", x=0.06, ha="left")
    if kind == "deviation":
        fig.text(0.06, 0.93, f"{c.height / 1e6:.2f} million test calls (52 people) that all three tools made; estimates "
                 "rounded to whole repeat units. Dashed line: estimate = truth. Axes: symmetric log, linear within "
                 "±10 bp.", fontsize=7.8, color=INK2)
    name = "fig_scatter_tools" + {"raw": "", "linear": "_linear", "deviation": "_deviation"}[kind]
    fig.savefig(HERE / f"{name}.png", dpi=220, facecolor="white")
    print("wrote", HERE / f"{name}.png")


grid("raw")
grid("linear")
grid("deviation")

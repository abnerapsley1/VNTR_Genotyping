"""Supplementary figure: Stage 1 regression methods compared on the 52 test people, by repeat
variability, with the paper's metrics (src/VNTR_Benchmark/group_metrics.py).

Reads results/by_group.tsv (score_by_group.py): one shared call set, estimates rounded to whole
units. Writes figures/supp_stage1_methods.png and .pdf, and results/supp_table_stage1_methods.tsv.

    python analyses/curve_method_comparison/score_by_group.py
    python analyses/curve_method_comparison/make_supp_figure.py
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import polars as pl
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "VNTR_Benchmark"))
from group_metrics import AXIS, LABELS, PRETTY  # noqa: E402

R, F = HERE / "results", HERE / "figures"
NAMES = {
    "ridge_iso": "Ridge score → isotonic regression",
    "huber": "Huber robust regression",
    "svr": "Support-vector regression",
    "rf": "Random forest",
    "gbm": "Gradient-boosted trees",
    "ridge_lin": "Ridge regression only",
    "ridge_ts": "Ridge score → Theil–Sen line",
    "knn": "k-nearest neighbours",
    "single_iso": "Best single signal → isotonic regression",
    "mean": "Training-people average (baseline)",
}
INK, INK2 = "#191919", "#666666"
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "paper_figures"))
import style  # noqa: E402
CMAP = style.tool_div("vntrlen")   # every row is a vntrlen variant: its colour above 0, muted red below


def _text_on(v):
    r, g, b, _ = CMAP(NORM(np.clip(v, -0.25, 1)))
    return INK if 0.2126 * r + 0.7152 * g + 0.0722 * b > 0.5 else "white"
NORM = TwoSlopeNorm(vmin=-0.25, vcenter=0.0, vmax=1.0)

res = pl.read_csv(R / "by_group.tsv", separator="\t").filter(pl.col("spread") != "all")
s1 = res.filter(pl.col("stage") == "stage1")
# rows ordered by Stage 1 improvement averaged over groups (each group weighted equally)
order1 = (s1.filter(pl.col("method") != "mean").group_by("method").agg(pl.col("improvement").mean())
          .sort("improvement", descending=True)["method"].to_list())
order3 = [m for m in order1 if m in res.filter(pl.col("stage") == "stage3")["method"].unique().to_list()]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK})
fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.4), sharex=True,
                         gridspec_kw=dict(height_ratios=[len(order1), len(order3)], left=0.215,
                                          right=0.985, top=0.885, bottom=0.09, wspace=0.05, hspace=0.30))
METRICS = [("improvement", "Improvement over guessing the average"),
           ("repeat_r", "Mean within-repeat correlation (Pearson r)")]


def heat(ax, stage, order, metric, show_y, xnote=None):
    t = res.filter(pl.col("stage") == stage)
    vals = [[t.filter((pl.col("method") == m) & (pl.col("spread") == s))[metric].item() for s in LABELS]
            for m in order]
    ax.imshow(vals, cmap=CMAP, norm=NORM, aspect="auto")
    for i, row in enumerate(vals):
        for j, v in enumerate(row):
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8,
                    color=_text_on(v),
                    fontweight="bold" if order[i] == "ridge_iso" else None)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([NAMES[m] for m in order] if show_y else [])
    if show_y:
        ax.get_yticklabels()[order.index("ridge_iso")].set_fontweight("bold")
    ax.set_xticks(range(len(LABELS)))
    ax.set_xticklabels([PRETTY[s] for s in LABELS])
    if xnote:
        for j, lab in enumerate(LABELS):
            ax.annotate(xnote[lab], (j, 0), xycoords=("data", "axes fraction"), xytext=(0, -17),
                        textcoords="offset points", ha="center", va="top", fontsize=7, color=INK2)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([x - 0.5 for x in range(len(LABELS) + 1)], minor=True)
    ax.set_yticks([y - 0.5 for y in range(len(order) + 1)], minor=True)
    ax.grid(which="minor", color="white", lw=2)
    ax.tick_params(which="minor", length=0)


for c, (metric, title) in enumerate(METRICS):
    heat(axes[0, c], "stage1", order1, metric, c == 0)
    heat(axes[1, c], "stage3", order3, metric, c == 0)
    axes[0, c].set_title(title, fontsize=10, fontweight="bold", pad=22)
    axes[1, c].set_xlabel(AXIS)
for r, (lab, letter) in enumerate((("Stage 1 model alone", "AB"), ("After Stage 3 (final estimate)", "CD"))):
    for c in range(2):
        ax = axes[r, c]
        ax.text(0.0, 1.015, f"{letter[c]}", transform=ax.transAxes, fontsize=12, fontweight="bold",
                ha="left", va="bottom")
        ax.text(0.045, 1.02, lab, transform=ax.transAxes, fontsize=9, color=INK2, ha="left", va="bottom")


F.mkdir(exist_ok=True)
for ext in ("png", "pdf"):
    fig.savefig(F / f"supp_stage1_methods.{ext}", dpi=300, facecolor="white")

# supplementary table: every metric, every method, every group (plus pooled, labelled)
full = pl.read_csv(R / "by_group.tsv", separator="\t")
rank = {m: i for i, m in enumerate(["mean"] + order1)}
tab = (full.with_columns(method_name=pl.col("method").replace_strict(NAMES),
                         stage_name=pl.col("stage").replace_strict({"stage1": "Stage 1 alone",
                                                                     "stage3": "After Stage 3"}),
                         group=pl.col("spread").replace_strict(PRETTY),
                         _o=pl.col("method").replace_strict(rank, return_dtype=pl.Int32),
                         _g=pl.col("spread").replace_strict({s: i for i, s in enumerate(LABELS + ["all"])},
                                                            return_dtype=pl.Int32))
       .sort("stage", "_o", "_g")
       .select("stage_name", "method_name", "group", "n_calls", "n_repeats", "mean_abs_err", "mean_abs_err_bp",
               "improvement", "repeat_r", "n_repeats_r", "rel_err", "within_1"))
tab.write_csv(R / "supp_table_stage1_methods.tsv", separator="\t", float_precision=4)
tab.write_csv(R / "supp_table_stage1_methods.csv", float_precision=4)
print("wrote", F / "supp_stage1_methods.png", "and", R / "supp_table_stage1_methods.tsv")

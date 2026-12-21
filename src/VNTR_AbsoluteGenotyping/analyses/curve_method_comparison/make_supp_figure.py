"""Supplementary figure: Stage 1 regression methods compared on the 52 test people.

Reads only the saved summary tables in results/ (no refitting):
  stage1_metrics.tsv  (Stage 1 alone)
  stage2_metrics.tsv  (end to end, after the final gradient-boosted model, "Stage 3" in the paper)
Writes figures/supp_stage1_methods.png and .pdf.

    python analyses/curve_method_comparison/make_supp_figure.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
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
    "mean": "Training-people mean (no signals)",
}
HI, GREY, INK, INK2 = "#257de0", "#9a9a9a", "#191919", "#666666"

s1 = pd.read_csv(R / "stage1_metrics.tsv", sep="\t").query("people == 'test'").set_index("method")
s3 = pd.read_csv(R / "stage2_metrics.tsv", sep="\t").set_index("method")   # ridge_iso = retrained like the others
order = s1.sort_values("mean_abs_err").index.tolist()
y = np.arange(len(order))

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": "#bdbdbd",
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 4, figsize=(13, 4.6), sharey=True,
                         gridspec_kw=dict(left=0.2, right=0.985, top=0.80, bottom=0.13, wspace=0.12))


def bars(ax, vals, fmt, xmax, xlabel, letter, title):
    for i, m in enumerate(order):
        v = vals.get(m, np.nan)
        if np.isnan(v):
            ax.text(0.01 * xmax, i, "not run" if letter in "CD" else "—", va="center",
                    fontsize=7.5, color=INK2, style="italic")
            continue
        ax.barh(i, v, height=0.62, color=HI if m == "ridge_iso" else GREY)
        ax.text(v + 0.012 * xmax, i, fmt.format(v), va="center", fontsize=7.8, color=INK)
    ax.set_xlim(0, xmax)
    ax.set_xlabel(xlabel)
    ax.grid(axis="x", color="#ececec", lw=0.8); ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    ax.text(0.0, 1.03, letter, transform=ax.transAxes, fontsize=12, fontweight="bold",
            ha="left", va="bottom", color=INK)
    ax.text(0.08, 1.03, title, transform=ax.transAxes, fontsize=9, ha="left", va="bottom", color=INK)


err1 = s1["mean_abs_err"].to_dict()
r1 = s1["within_locus_r"].where(s1.index != "mean").to_dict()
err3 = s3["mean_abs_err"].to_dict()
r3 = s3["within_locus_r"].to_dict()

bars(axes[0], err1, "{:.3f}", 2.0, "mean absolute error (units)", "A", "Error")
bars(axes[1], r1, "{:.2f}", 1.0, "correlation with truth (r)", "B", "Person-to-person correlation")
bars(axes[2], err3, "{:.3f}", 2.0, "mean absolute error (units)", "C", "Error")
bars(axes[3], r3, "{:.2f}", 1.0, "correlation with truth (r)", "D", "Person-to-person correlation")

axes[0].set_yticks(y)
axes[0].set_yticklabels([NAMES[m] for m in order])
axes[0].get_yticklabels()[order.index("ridge_iso")].set_fontweight("bold")
axes[0].set_ylim(len(order) - 0.5, -0.6)

for a, b, label in ((axes[0], axes[1], "Stage 1 model alone"),
                    (axes[2], axes[3], "After Stage 3 (final estimate)")):
    x0 = a.get_position().x0; x1 = b.get_position().x1
    fig.text((x0 + x1) / 2, 0.93, label, ha="center", va="bottom", fontsize=10.5,
             fontweight="bold", color=INK)
    fig.add_artist(plt.Line2D([x0, x1], [0.925, 0.925], color="#bdbdbd", lw=1))

F.mkdir(exist_ok=True)
for ext in ("png", "pdf"):
    fig.savefig(F / f"supp_stage1_methods.{ext}", dpi=300, facecolor="white")
print("wrote", F / "supp_stage1_methods.png")

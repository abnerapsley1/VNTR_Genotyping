"""TEMPORARY variant of figure 2 (fig2_robustness_draft.py): the same three panels, but one column / plot per
bp spread group (0, 1-24, 25-99, 100-299, 300-999, >=1000) and a correlation instead of improvement over
guessing.  Each tool on all of its own calls.

  A  depth: the paper's correlation (repeat_r) = mean over repeats of the Pearson r between estimate and truth
     across the 52 test people (danbing-tk: 20) at one repeat.  From robustness_by_group_depthcheck.tsv
     (vntrlen with its default depth check).
  B, C  platform / aligners: one or two people per dataset, so repeat_r cannot be computed.  Stand-in: across
     the repeats of a group, the Pearson r between the estimate's and the truth's departure from the long-read
     panel average (score_robustness_corr.py -> robustness_corr_deviation.tsv).

    python src/paper_figures/fig2_robustness_corr_temp.py -> src/paper_figures/fig2_robustness_corr_temp.{png,pdf}
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import style  # noqa: E402
_FIG = HERE.parent / "VNTR_Benchmark" / "figures"
DEP = (pl.read_csv(_FIG / "robustness_by_group_depthcheck.tsv", separator="\t", infer_schema_length=None)
       .filter((pl.col("scope") == "own") & (pl.col("section") == "depth")))
BASE = pl.read_csv(_FIG / "robustness_by_group.tsv", separator="\t", infer_schema_length=None).filter(
    pl.col("scope") == "own")                                  # for the share of repeats called
DEV = pl.read_csv(_FIG / "robustness_corr_deviation.tsv", separator="\t", infer_schema_length=None)
INK, INK2 = "#191919", "#666666"
TOOLS = [("vntrlen", "vntrlen", style.TOOL["vntrlen"]), ("danbing", "danbing-tk", style.TOOL["danbing"]),
         ("gangstr", "GangSTR", style.TOOL["gangstr"])]
GROUPS = [("0", "0"), ("1–24", "1-24"), ("25–99", "25-99"), ("100–299", "100-299"), ("300–999", "300-999"),
          ("≥1,000", ">=1000")]
NORM = TwoSlopeNorm(vmin=-0.5, vcenter=0.0, vmax=1.0)


def val(tab, col, section, cond, tool, spread):
    r = tab.filter((pl.col("section") == section) & (pl.col("condition") == cond) & (pl.col("tool") == tool)
                   & (pl.col("spread") == spread))
    if r.height == 0 or r[col][0] is None:
        return None
    v = float(r[col][0])
    return None if np.isnan(v) else v


def rate(section, cond, tool):
    return val(BASE, "call_rate", section, cond, tool, "all")


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "text.color": INK, "axes.edgecolor": "#bdbdbd",
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2, "ytick.color": INK2})
fig = plt.figure(figsize=(12.5, 13.6))
fig.text(0.5, 0.988, "TEMPORARY: figure 2 with correlation per spread group (not for the paper as is)",
         ha="center", fontsize=8, color="#C2554F")

# ---------------------------------------------------------------- A: depth, repeat_r
DEPTHS = [("5", 5), ("10", 10), ("15", 15), ("20", 20), ("full", 30)]
ga = fig.add_gridspec(1, 6, left=0.08, right=0.985, top=0.93, bottom=0.77, wspace=0.12)
fig.text(0.03, 0.965, "A", fontsize=13, fontweight="bold")
fig.text(0.055, 0.965, "Sequencing depth", fontsize=10, fontweight="bold")
for k, (title, g) in enumerate(GROUPS):
    ax = fig.add_subplot(ga[0, k])
    ax.axhline(0, color="#9e9e9e", lw=0.8)
    for t, lab, col in TOOLS:
        ys = [val(DEP, "repeat_r", "depth", c, t, g) for c, _ in DEPTHS]
        ax.plot([x for _, x in DEPTHS], [np.nan if y is None else y for y in ys], color=col, lw=2, marker="o",
                ms=4.5, zorder=3, label=lab)
    ax.set_ylim(-0.05, 1.0)
    ax.set_xticks([x for _, x in DEPTHS], ["5×", "10×", "15×", "20×", "full"], fontsize=7.5)
    ax.set_title(f"{title} bp spread", fontsize=9, fontweight="bold")
    ax.grid(axis="y", color="#eeeeee", lw=0.6)
    if k > 0:
        ax.tick_params(labelleft=False)
    if k == 0:
        ax.set_ylabel("mean within-repeat\ncorrelation (r)")
        ax.legend(frameon=False, fontsize=8, loc="upper left")
fig.text(0.08, 0.725, "Mean over repeats of the correlation between estimate and truth across people at one repeat.  "
         "vntrlen and GangSTR: 52 test people; danbing-tk: a fixed random 20 of them.\nEach tool on all its own calls; "
         "vntrlen with its default depth check.  Full depth = each person's own depth (29–62×).", fontsize=7.4,
         color=INK2)


# ---------------------------------------------------------------- B, C: heatmaps of the stand-in
def heat(gs_slot, rows, section, tools):
    sub = gs_slot.subgridspec(1, len(tools), wspace=0.05)
    nb = len(GROUPS)
    for k, (t, tlab, col) in enumerate(tools):
        ax = fig.add_subplot(sub[0, k])
        vals = np.array([[np.nan if (v := val(DEV, "dev_r", section, c, t, g)) is None else v for _, g in GROUPS]
                         for _, c in rows])
        rates = [rate(section, c, t) for _, c in rows]
        ax.imshow(np.full((len(rows), nb + 1), 0.0), cmap=LinearSegmentedColormap.from_list("na", ["#e4e4e4"] * 2),
                  aspect="auto", extent=(-0.5, nb + 0.5, len(rows) - 0.5, -0.5))
        tcm = style.tool_div(t)
        ax.imshow(np.ma.masked_invalid(np.clip(vals, -0.5, 1)), cmap=tcm, norm=NORM, aspect="auto",
                  extent=(-0.5, nb - 0.5, len(rows) - 0.5, -0.5))
        for a in range(len(rows)):
            for b in range(nb):
                v = vals[a, b]
                ax.text(b, a, "n/a" if np.isnan(v) else f"{v:.2f}", ha="center", va="center",
                        fontsize=6.0 if np.isnan(v) else 6.4,
                        color="#9a9a9a" if np.isnan(v) else style.text_on(tcm, NORM, np.clip(v, -0.5, 1)),
                        fontweight="bold" if k == 0 else None)
            ax.text(nb, a, "" if rates[a] is None else f"{rates[a]:.0%}", ha="center", va="center", fontsize=6.4,
                    color=INK2)
        ax.set_xlim(-0.5, nb + 0.5)
        ax.set_yticks(range(len(rows)), [r[0] for r in rows] if k == 0 else [], color=INK)
        ax.set_xticks(range(nb + 1), [lab for lab, _ in GROUPS] + ["called"], fontsize=6.3, rotation=90)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xticks([b - 0.5 for b in range(nb + 2)], minor=True)
        ax.set_yticks([a - 0.5 for a in range(len(rows) + 1)], minor=True)
        ax.grid(which="minor", color="white", lw=1.6)
        ax.tick_params(which="minor", length=0)
        ax.xaxis.set_ticks_position("top")
        ax.set_title(tlab, fontsize=9.5, fontweight="bold", color=col, pad=34)


PLAT = [("HG002, NovaSeq, PCR-free", "A0"), ("HG005, NovaSeq, PCR-free", "C0"),
        ("HG002, NovaSeq, PCR-plus", "A1"), ("HG005, NovaSeq, PCR-plus", "C1"),
        ("HG002, HiSeq X, PCR-free", "A2"), ("HG005, HiSeq X, PCR-free", "C2"),
        ("HG002, HiSeq X, PCR-plus", "A3"), ("HG005, HiSeq X, PCR-plus", "C3"),
        ("HG00514, HiSeq 2500, 2×126", "G"), ("HG005, Element AVITI", "E"),
        ("HG002, MGI DNBSEQ", "F"), ("HG002, Ultima UG100 (single-end)*", "D")]
gb = fig.add_gridspec(1, 1, left=0.22, right=0.985, top=0.625, bottom=0.36)
fig.text(0.03, 0.70, "B", fontsize=13, fontweight="bold")
fig.text(0.055, 0.70, "Platform and library (one person per dataset, sequenced by other labs)", fontsize=10,
         fontweight="bold")
heat(gb[0, 0], PLAT, "platform", TOOLS)
fig.text(0.22, 0.335, "* GangSTR makes no calls on Ultima or single-end reads with default settings; shown with read "
         "length and fragment size entered by hand.\ndanbing-tk pairs reads by name, so it does not apply to "
         "single-end data.", fontsize=7.2, color=INK2)

ALN = [("BWA-MEM, full reference (as in training)", "bwa-mem (original)"), ("bwa-mem2", "bwa-mem2"),
       ("bwa-mem2, primary-only reference", "bwa-mem2-primary"), ("minimap2", "minimap2"),
       ("Realigned by vntrlen", "vntrlen --realign")]
gc = fig.add_gridspec(1, 1, left=0.22, right=0.985, top=0.225, bottom=0.10)
fig.text(0.03, 0.29, "C", fontsize=13, fontweight="bold")
fig.text(0.055, 0.29, "Aligner and reference (HG00099, HG02011)", fontsize=10, fontweight="bold")
heat(gc[0, 0], ALN, "aligners", [TOOLS[0], TOOLS[2]])
se = {t: val(DEV, "dev_r", "singleend", "single-end", t, "all") for t in ("vntrlen", "gangstr")}
fig.text(0.22, 0.065, "Not applicable to danbing-tk (it does not use alignments).\n"
         f"Single-end reads (HG00099), all repeats: vntrlen {se['vntrlen']:.2f}, GangSTR {se['gangstr']:.2f} "
         "(read length and fragment size entered by hand).", fontsize=7.2, color=INK2)
fig.text(0.22, 0.012, "B and C have one or two people per dataset, so the within-repeat correlation of panel A cannot "
         "be computed.  Shown instead: across the repeats of each\nspread group, the correlation between how far the "
         "estimate and the truth are from the long-read panel's average (0 = follows none of the person's\ndifferences, "
         "1 = follows them all).  Columns = bp spread groups; 'called' = share of repeats the tool called.  Colour capped "
         "at −0.5.", fontsize=7.2, color=INK2)
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig2_robustness_corr_temp.{ext}", dpi=250, facecolor="white")
print("wrote", HERE / "fig2_robustness_corr_temp.png")

"""DRAFT main figure 2: how do the three tools hold up away from standard data?  Each tool is scored on
all of its own calls (score_robustness.py scope 'own'), with the share of repeats it called alongside.

  A  sequencing depth: improvement over guessing vs depth, one plot per bp spread group as in figure 1's
     scatter plots (1-24, 25-99, 100-299, 300-999, >=1000 bp; the 0 bp group is left out, as there).  vntrlen and GangSTR: 52 test people;
     danbing-tk: a fixed random 20 of them.
  B  platform and library: one person per dataset (HG002, HG005 from other labs; HG00514); improvement
     per repeat band and the share of repeats each tool called
  C  aligner, reference and single-end reads (HG00099, HG02011 where finished)

Improvement pooled over spread groups as 1 - sum(n x error) / sum(n x guess error).
Input: src/VNTR_Benchmark/figures/robustness_by_group.tsv; panel A from
robustness_by_group_depthcheck.tsv (vntrlen with its default depth-aware check, which acts below ~25x).

    python src/paper_figures/fig2_robustness_draft.py -> src/paper_figures/fig2_robustness_draft.{png,pdf}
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
# depth section: vntrlen with its default depth-aware check on (score_robustness_depthcheck.py, 2026-12-26);
# every other section from the original table
ROB = pl.concat([pl.read_csv(_FIG / "robustness_by_group.tsv", separator="\t", infer_schema_length=None)
                 .filter(pl.col("section") != "depth"),
                 pl.read_csv(_FIG / "robustness_by_group_depthcheck.tsv", separator="\t", infer_schema_length=None)
                 .drop("vntrlen_depth_check")], how="diagonal_relaxed").filter(pl.col("scope") == "own")
INK, INK2 = "#191919", "#666666"
TOOLS = [("vntrlen", "vntrlen", style.TOOL["vntrlen"]), ("danbing", "danbing-tk", style.TOOL["danbing"]),
         ("gangstr", "GangSTR", style.TOOL["gangstr"])]
BANDS = [("Stable repeats\n(0–24 bp spread)", ["0", "1-24"]),
         ("Moderate\n(25–299 bp)", ["25-99", "100-299"]),
         ("Highly variable\n(≥300 bp)", ["300-999", ">=1000"])]
# panel A: the five spread groups of figure 1's scatter plots (0 bp spread left out, as there)
A_GROUPS = [(f"{t} bp spread", [g]) for t, g in [("1–24", "1-24"), ("25–99", "25-99"), ("100–299", "100-299"),
                                                   ("300–999", "300-999"), ("≥1,000", ">=1000")]]
CMAP = style.DIVERGING
NORM = TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=0.8)


def imp(section, cond, tool, groups):
    r = ROB.filter((pl.col("section") == section) & (pl.col("condition") == cond) & (pl.col("tool") == tool)
                   & pl.col("spread").is_in(groups))
    if r.height == 0:
        return None
    n, e, i = r["n_calls"].to_numpy(), r["mean_abs_err"].to_numpy(), r["improvement"].to_numpy()
    return float(1 - (n * e).sum() / (n * e / (1 - i)).sum())


def rate(section, cond, tool):
    r = ROB.filter((pl.col("section") == section) & (pl.col("condition") == cond) & (pl.col("tool") == tool)
                   & (pl.col("spread") == "all"))
    return None if r.height == 0 else float(r["call_rate"].item())


PENDING = set()


def fmt(v):
    return f"{v:.2f}" if abs(v) < 10 else f"{v:.0f}"


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "text.color": INK, "axes.edgecolor": "#bdbdbd",
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2, "ytick.color": INK2})
fig = plt.figure(figsize=(11.5, 13.2))

# ---------------------------------------------------------------- A: depth
DEPTHS = [("5", 5), ("10", 10), ("15", 15), ("20", 20), ("full", 30)]
YMIN = -2.2
ga = fig.add_gridspec(1, 5, left=0.08, right=0.985, top=0.93, bottom=0.77, wspace=0.12)
fig.text(0.03, 0.965, "A", fontsize=13, fontweight="bold")
fig.text(0.055, 0.965, "Sequencing depth", fontsize=10, fontweight="bold")
for k, (title, groups) in enumerate(A_GROUPS):
    ax = fig.add_subplot(ga[0, k])
    ax.axhline(0, color="#9e9e9e", lw=0.8)
    for t, lab, col in TOOLS:
        ys = [imp("depth", c, t, groups) for c, _ in DEPTHS]
        xs = [x for _, x in DEPTHS]
        off = [y is not None and y < YMIN for y in ys]
        yy = [max(y, YMIN) if y is not None else np.nan for y in ys]
        ax.plot(xs, yy, color=col, lw=2, marker="o", ms=4.5, zorder=3, label=lab,
                ls=":" if all(off) else "-")
        if any(off) and not all(off):     # some points below the axis: mark them and print their values
            ax.plot([x for x, o in zip(xs, off) if o], [YMIN] * sum(off), ls="none", marker="v", ms=6,
                    color=col, mec="white", mew=0.6, zorder=4)
            ov = [y for y, o in zip(ys, off) if o]
            ax.text(30, YMIN + 0.07, f"{lab} ▼: {fmt(min(ov))} to {fmt(max(ov))}\n(off scale)", fontsize=6.5,
                    ha="right", color=col, va="bottom")
        if all(off):
            ax.text(30, YMIN + 0.07, f"{lab}: {fmt(min(ys))} to {fmt(max(ys))}\n(off scale)", fontsize=6.5, ha="right",
                    color=col, va="bottom")
    ax.set_ylim(YMIN - 0.05, 1.0)
    ax.set_xticks([x for _, x in DEPTHS], ["5×", "10×", "15×", "20×", "full"], fontsize=7.5)
    ax.set_title(title, fontsize=9, fontweight="bold")
    ax.grid(axis="y", color="#eeeeee", lw=0.6)
    if k > 0:
        ax.tick_params(labelleft=False)
    if k == len(A_GROUPS) - 1:
        ax.legend(frameon=False, fontsize=8, loc="lower right")
    if k == 0:
        ax.set_ylabel("improvement over guessing\nthe average (0 = no better)")

fig.text(0.08, 0.725, "vntrlen and GangSTR: 52 test people; danbing-tk: a fixed random 20 of them.  Each tool on all "
         "its own calls; vntrlen with its default depth check.  Full depth = each person's own depth (29–62×).\nShare of repeats called at full depth → 5×: vntrlen 100% → 100%, danbing-tk "
         f"{rate('depth', 'full', 'danbing'):.0%} → {rate('depth', '5', 'danbing'):.0%}, GangSTR "
         f"{rate('depth', 'full', 'gangstr'):.0%} → {rate('depth', '5', 'gangstr'):.0%}.", fontsize=7.4, color=INK2)


# ---------------------------------------------------------------- B, C: heatmaps
def heat(gs_slot, rows, section, tools, label, title, note):
    sub = gs_slot.subgridspec(1, len(tools), wspace=0.05)
    for k, (t, tlab, col) in enumerate(tools):
        ax = fig.add_subplot(sub[0, k])
        vals = np.array([[np.nan if (v := imp(section, c, t, g)) is None else v for _, g in BANDS] for _, c in rows])
        pend = [(section, c, t) in PENDING for _, c in rows]
        rates = [rate(section, c, t) for _, c in rows]
        ax.imshow(np.full((len(rows), len(BANDS) + 1), 0.0), cmap=LinearSegmentedColormap.from_list("na", ["#e4e4e4"] * 2),
                  aspect="auto", extent=(-0.5, len(BANDS) + 0.5, len(rows) - 0.5, -0.5))
        tcm = style.tool_div(t)     # the tool's own colour above 0, muted red below 0
        ax.imshow(np.ma.masked_invalid(np.clip(vals, -1, 0.8)), cmap=tcm, norm=NORM, aspect="auto",
                  extent=(-0.5, len(BANDS) - 0.5, len(rows) - 0.5, -0.5))
        for a in range(len(rows)):
            for b in range(len(BANDS)):
                v = vals[a, b]
                ax.text(b, a, ("running" if pend[a] else "n/a") if np.isnan(v) else fmt(v), ha="center", va="center",
                        fontsize=6.4 if np.isnan(v) else 7, color="#9a9a9a" if np.isnan(v) else
                        style.text_on(tcm, NORM, np.clip(v, -1, 0.8)), fontweight="bold" if k == 0 else None)
            ax.text(len(BANDS), a, "" if rates[a] is None else f"{rates[a]:.0%}", ha="center", va="center",
                    fontsize=7, color=INK2)
        ax.set_xlim(-0.5, len(BANDS) + 0.5)
        ax.set_yticks(range(len(rows)), [r[0] for r in rows] if k == 0 else [], color=INK)
        ax.set_xticks(range(len(BANDS) + 1), ["stable", "moderate", "highly\nvariable", "repeats\ncalled"], fontsize=7)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xticks([b - 0.5 for b in range(len(BANDS) + 2)], minor=True)
        ax.set_yticks([a - 0.5 for a in range(len(rows) + 1)], minor=True)
        ax.grid(which="minor", color="white", lw=1.6)
        ax.tick_params(which="minor", length=0)
        ax.xaxis.set_ticks_position("top")
        ax.set_title(tlab, fontsize=9.5, fontweight="bold", color=col, pad=22)
        if k == 0:
            pos = ax.get_position()
    return note


PLAT = [("HG002, NovaSeq, PCR-free", "A0"), ("HG005, NovaSeq, PCR-free", "C0"),
        ("HG002, NovaSeq, PCR-plus", "A1"), ("HG005, NovaSeq, PCR-plus", "C1"),
        ("HG002, HiSeq X, PCR-free", "A2"), ("HG005, HiSeq X, PCR-free", "C2"),
        ("HG002, HiSeq X, PCR-plus", "A3"), ("HG005, HiSeq X, PCR-plus", "C3"),
        ("HG00514, HiSeq 2500, 2×126", "G"), ("HG005, Element AVITI", "E"),
        ("HG002, MGI DNBSEQ", "F"), ("HG002, Ultima UG100 (single-end)*", "D")]
gb = fig.add_gridspec(1, 1, left=0.22, right=0.985, top=0.635, bottom=0.36)
fig.text(0.03, 0.70, "B", fontsize=13, fontweight="bold")
fig.text(0.055, 0.70, "Platform and library (one person per dataset, sequenced by other labs)", fontsize=10,
         fontweight="bold")
heat(gb[0, 0], PLAT, "platform", TOOLS, "B", "", "")
fig.text(0.22, 0.335, "* GangSTR makes no calls on Ultima or single-end reads with default settings; shown with read "
         "length and fragment size entered by hand.\ndanbing-tk pairs reads by name, so it does not apply to "
         "single-end data.", fontsize=7.2, color=INK2)

ALN = [("BWA-MEM, full reference (as in training)", "bwa-mem (original)"), ("bwa-mem2", "bwa-mem2"),
       ("bwa-mem2, primary-only reference", "bwa-mem2-primary"), ("minimap2", "minimap2"),
       ("Realigned by vntrlen", "vntrlen --realign")]
gc = fig.add_gridspec(1, 1, left=0.22, right=0.985, top=0.235, bottom=0.10)
fig.text(0.03, 0.29, "C", fontsize=13, fontweight="bold")
fig.text(0.055, 0.29, "Aligner and reference (HG00099, HG02011)", fontsize=10, fontweight="bold")
heat(gc[0, 0], ALN, "aligners", [TOOLS[0], TOOLS[2]], "C", "", "")
se = {t: imp("singleend", "single-end", t, [g for _, gs in BANDS for g in gs]) for t, _, _ in TOOLS}
fig.text(0.22, 0.065, "Not applicable to danbing-tk (it does not use alignments).\n"
         f"Single-end reads (HG00099), all repeats: vntrlen {fmt(se['vntrlen'])}, GangSTR {fmt(se['gangstr'])} "
         "(read length and fragment size entered by hand).", fontsize=7.2, color=INK2)
fig.text(0.22, 0.02, "Colour capped at −1 (twice the error of guessing); printed values are exact.  0 = no better than "
         "guessing the long-read panel's average length at the repeat; 1 = perfect.", fontsize=7.2, color=INK2)
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig2_robustness_draft.{ext}", dpi=250, facecolor="white")
print("wrote", HERE / "fig2_robustness_draft.png")

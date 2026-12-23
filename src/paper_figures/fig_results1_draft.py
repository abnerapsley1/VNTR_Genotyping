"""DRAFT main results figure 1: vntrlen vs other tools, and vntrlen under each validation test,
by repeat-variability group (spread of lengths among training people, bp).

  A  mean error (bp, log scale) on the calls all three tools made, with the error of guessing
     the training people's average at each repeat (grey line) for reference
  B  mean within-repeat correlation (Pearson r) on the same calls
  C  the same improvement for all three tools under each test condition, on the calls every tool
     that applies to the condition made there (grey: the tool does not apply or was not run)

Paper metrics: src/VNTR_Benchmark/group_metrics.py (estimates rounded to whole units).
Inputs: src/VNTR_Benchmark/work/compare (tool comparison, Test 0) and
src/VNTR_Benchmark/figures/robustness_by_group.tsv (robustness/score_robustness.py: all three tools under
the validation conditions). People pooled where a condition has several datasets.

    python src/paper_figures/fig_results1_draft.py  -> src/paper_figures/fig_results1_draft.{png,pdf}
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
SRC = HERE.parent
sys.path.insert(0, str(SRC / "VNTR_Benchmark"))
import compare_by_group as cbg  # noqa: E402
sys.path.insert(0, str(HERE))
import style  # noqa: E402
from group_metrics import LABELS, PRETTY, score  # noqa: E402

V = SRC / "vntrlen" / "validation" / "work"
INK, INK2 = "#191919", "#666666"
TOOLS = [("vntrlen", "vntrlen", style.TOOL["vntrlen"]), ("danbing_bc_ols", "danbing-tk", style.TOOL["danbing"]),
         ("gangstr", "GangSTR", style.TOOL["gangstr"])]
GUESS = "#9e9e9e"
TOOLS_COLOR = [(k, style.TOOL[k]) for k in ("vntrlen", "danbing", "gangstr")]

# ---------------------------------------------------------------- A, B: tool comparison
d = cbg.load()
common = d.filter(pl.all_horizontal([pl.col(t).is_finite() for t in cbg.TOOLS]))
res = {t: score(common, t, pooled=False) for t, _, _ in TOOLS}
res["baseline"] = score(common, "baseline", pooled=False)
rate = {t: d.group_by("spread").agg(r=pl.col(t).is_finite().fill_null(False).mean()) for t, _, _ in TOOLS}


def val(df, metric, s):
    return df.filter(pl.col("spread") == s)[metric].item()


# ---------------------------------------------------------------- C: all tools under the validation tests
ROB = pl.read_csv(SRC / "VNTR_Benchmark" / "figures" / "robustness_by_group.tsv", separator="\t",
                  infer_schema_length=None).filter(pl.col("scope") == "common")
CTOOLS = [("vntrlen", "vntrlen"), ("danbing", "danbing-tk"), ("gangstr", "GangSTR")]


def pooled(section: str, conds: list[str]) -> dict:
    """{tool: {group: improvement}} pooling conditions: 1 - sum(n*err) / sum(n*guess err); None = n/a."""
    out = {}
    for t, _ in CTOOLS:
        out[t] = {}
        for s in LABELS:
            r = ROB.filter((pl.col("section") == section) & pl.col("condition").is_in(conds) & (pl.col("tool") == t)
                           & (pl.col("spread") == s))
            if r.height == 0:
                out[t][s] = None
                continue
            n, e, imp = r["n_calls"].to_numpy(), r["mean_abs_err"].to_numpy(), r["improvement"].to_numpy()
            out[t][s] = 1 - (n * e).sum() / (n * e / (1 - imp)).sum()
    return out


def draws(size):
    return [c for c in ROB.filter(pl.col("section") == "panel")["condition"].unique().to_list()
            if c.startswith(f"{size} people")]


SECTIONS = [
    ("Sequencing depth", "20 test people", [
        ("Full depth (29–62×)", pooled("depth", ["full"])),
        ("20×", pooled("depth", ["20"])), ("15×", pooled("depth", ["15"])),
        ("10×", pooled("depth", ["10"])), ("5×", pooled("depth", ["5"]))]),
    ("Aligner", "2 people", [
        ("BWA-MEM (as in training)", pooled("aligners", ["bwa-mem (original)"])),
        ("bwa-mem2", pooled("aligners", ["bwa-mem2"])),
        ("minimap2", pooled("aligners", ["minimap2"]))]),
    ("Reference & reads", "1–2 people", [
        ("Primary-only reference (no ALT contigs)", pooled("aligners", ["bwa-mem2-primary"])),
        ("Realigned by vntrlen", pooled("aligners", ["vntrlen --realign"])),
        ("Single-end reads", pooled("singleend", ["single-end"]))]),
    ("Platform & library", "HG002, HG005, HG00514", [
        ("NovaSeq, PCR-free (other lab)", pooled("platform", ["A0", "C0"])),
        ("NovaSeq, PCR-plus", pooled("platform", ["A1", "C1"])),
        ("HiSeq X, PCR-free", pooled("platform", ["A2", "C2"])),
        ("HiSeq X, PCR-plus", pooled("platform", ["A3", "C3"])),
        ("HiSeq 2500, 2×126", pooled("platform", ["G"])),
        ("Element AVITI", pooled("platform", ["E"])),
        ("MGI DNBSEQ", pooled("platform", ["F"])),
        ("Ultima UG100 (single-end)", pooled("platform", ["D"]))]),
    ("Repeats built by the user", "52 people, ≤2,907 repeats", [
        ("Shipped catalogue", pooled("panel", ["shipped catalogue"])),
        ("Built from 212 people", pooled("panel", draws(212))),
        ("Built from 100 people", pooled("panel", draws(100))),
        ("Built from 50 people", pooled("panel", draws(50))),
        ("Built from 20 people", pooled("panel", draws(20))),
        ("No panel (new-repeat model)", pooled("panel", ["new-repeat model"]))]),
]

# ---------------------------------------------------------------- figure
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "text.color": INK, "axes.edgecolor": "#bdbdbd",
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK, "ytick.color": INK2})
CMAP = style.DIVERGING


def _ton(norm, v):
    r, g, b, _ = CMAP(norm(v))
    return INK if 0.2126 * r + 0.7152 * g + 0.0722 * b > 0.5 else "white"
fig = plt.figure(figsize=(11.5, 12.6))
TOP_NORM = TwoSlopeNorm(vmin=-0.25, vcenter=0.0, vmax=1.0)       # as in the Stage 1 methods figure
top = fig.add_gridspec(1, 2, left=0.115, right=0.985, top=0.935, bottom=0.835, wspace=0.05)


def fmt(v):
    return f"{v:.2f}" if abs(v) < 10 else f"{v:.0f}"


for c, (metric, title) in enumerate([("improvement", "Improvement over guessing the average"),
                                     ("repeat_r", "Mean within-repeat correlation (Pearson r)")]):
    ax = fig.add_subplot(top[0, c])
    vals = np.array([[val(res[t], metric, s) for s in LABELS] for t, _, _ in TOOLS])
    ax.imshow(np.clip(vals, -0.25, 1), cmap=CMAP, norm=TOP_NORM, aspect="auto")
    for a in range(vals.shape[0]):
        for b in range(vals.shape[1]):
            v = vals[a, b]
            ax.text(b, a, fmt(v), ha="center", va="center", fontsize=8,
                    color=_ton(TOP_NORM, np.clip(v, -0.25, 1)), fontweight="bold" if a == 0 else None)
    ax.set_yticks(range(len(TOOLS)), [lab for _, lab, _ in TOOLS] if c == 0 else [])
    if c == 0:
        ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_xticks(range(len(LABELS)), [PRETTY[s] for s in LABELS])
    ax.set_xlabel("spread of lengths among training people at the repeat (bp)")
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([b - 0.5 for b in range(len(LABELS) + 1)], minor=True)
    ax.set_yticks([a - 0.5 for a in range(len(TOOLS) + 1)], minor=True)
    ax.grid(which="minor", color="white", lw=2)
    ax.tick_params(which="minor", length=0)
    ax.set_title(title, fontsize=10, fontweight="bold", pad=8)
    ax.text(0.0, 1.03, "AB"[c], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
cr = "   ".join(f"{lab} {d[t].is_finite().fill_null(False).mean():.0%}" for t, lab, _ in TOOLS)
fig.text(0.115, 0.79, f"A–B: the {common.height / 1e6:.2f} million test calls (52 people, "
         f"{common['locus_id'].n_unique():,} repeats) that all three tools made.  Share of test calls each tool "
         f"made: {cr}.", fontsize=7.8, color=INK2)

# C: heatmap with sections, one block of spread groups per tool
NORM = TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=0.8)
NA = "#e4e4e4"
gs = fig.add_gridspec(len(SECTIONS), len(CTOOLS), left=0.245, right=0.985, top=0.705, bottom=0.075, hspace=0.32,
                      wspace=0.035, height_ratios=[len(r) for _, _, r in SECTIONS])


def cfmt(v):
    return f"{v:.2f}" if abs(v) < 10 else f"{v:.0f}"


for i, (name, who, rows) in enumerate(SECTIONS):
    for k, (t, tlab) in enumerate(CTOOLS):
        ax = fig.add_subplot(gs[i, k])
        vals = np.array([[np.nan if r[1][t][s] is None else r[1][t][s] for s in LABELS] for r in rows])
        ax.imshow(np.full(vals.shape, 0.0), cmap=LinearSegmentedColormap.from_list("na", [NA, NA]), aspect="auto")
        ax.imshow(np.ma.masked_invalid(np.clip(vals, -1, 0.8)), cmap=CMAP, norm=NORM, aspect="auto")
        for a in range(vals.shape[0]):
            for b in range(vals.shape[1]):
                v = vals[a, b]
                if np.isnan(v):
                    ax.text(b, a, "n/a", ha="center", va="center", fontsize=6.2, color="#9a9a9a")
                else:
                    ax.text(b, a, cfmt(v), ha="center", va="center", fontsize=6.6,
                            color=_ton(NORM, np.clip(v, -1, 0.8)), fontweight="bold" if k == 0 else None)
        ax.set_yticks(range(len(rows)), [r[0] for r in rows] if k == 0 else [])
        ax.set_xticks(range(len(LABELS)), [PRETTY[s] for s in LABELS] if i == len(SECTIONS) - 1 else [],
                      fontsize=6.8, rotation=45 if i == len(SECTIONS) - 1 else 0, ha="right" if i == len(SECTIONS) - 1 else "center",
                      rotation_mode="anchor")
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xticks([b - 0.5 for b in range(len(LABELS) + 1)], minor=True)
        ax.set_yticks([a - 0.5 for a in range(len(rows) + 1)], minor=True)
        ax.grid(which="minor", color="white", lw=1.6)
        ax.tick_params(which="minor", length=0)
        if i == 0:
            ax.set_title(tlab, fontsize=9.5, fontweight="bold", pad=4, color=dict(TOOLS_COLOR)[t])
        if k == 0:
            ax.text(-0.012 - 0.0, 1.0 + 0.32 / len(rows), f"{name}  ", transform=ax.transAxes, fontweight="bold",
                    fontsize=9, ha="right", va="bottom")
            ax.text(-0.012, 1.0 + 0.32 / len(rows), "", transform=ax.transAxes)
        if k == len(CTOOLS) - 1:
            ax.text(1.0, 1.0 + 0.32 / len(rows), who, transform=ax.transAxes, fontsize=7.2, color=INK2,
                    ha="right", va="bottom")
        if i == 0 and k == 0:
            fig.text(0.03, 0.752, "C", fontsize=13, fontweight="bold")
            fig.text(0.055, 0.752, "Improvement over guessing the average under each test, on the calls every "
                     "applicable tool made", fontsize=10, fontweight="bold")
        if i == len(SECTIONS) - 1 and k == 1:
            ax.set_xlabel("spread of lengths among training people at the repeat (bp)", labelpad=2)
fig.text(0.245, 0.012, "Colour capped at −1 (twice the error of guessing); printed values are exact.  0 = no better than "
         "guessing the training people's average at the repeat.\n"
         "n/a: danbing-tk is alignment-free (aligner rows), pairs reads by name (single-end rows) and needs a "
         "training panel; GangSTR has no training step (panel rows).", fontsize=7.2, color=INK2)

for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig_results1_draft.{ext}", dpi=250, facecolor="white")
print("wrote", HERE / "fig_results1_draft.png")

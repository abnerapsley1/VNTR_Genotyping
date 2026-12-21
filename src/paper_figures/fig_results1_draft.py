"""DRAFT main results figure 1: vntrlen vs other tools, and vntrlen under each validation test,
by repeat-variability group (spread of lengths among training people, bp).

  A  mean error (bp, log scale) on the calls all three tools made, with the error of guessing
     the training people's average at each repeat (grey line) for reference
  B  mean within-repeat correlation (Pearson r) on the same calls
  C  vntrlen's % of error removed vs guessing the average, under each test condition

Paper metrics: src/VNTR_Benchmark/group_metrics.py (estimates rounded to whole units).
Inputs: src/VNTR_Benchmark/work/compare (tool comparison, Test 0) and
src/vntrlen/validation/work/*/scores.tsv (Tests 1-5). Two people pooled where a test used two.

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
from group_metrics import LABELS, PRETTY, score  # noqa: E402

V = SRC / "vntrlen" / "validation" / "work"
INK, INK2 = "#191919", "#666666"
TOOLS = [("vntrlen", "vntrlen", "#257de0"), ("danbing_bc_ols", "danbing-tk", "#f47230"),
         ("gangstr", "GangSTR", "#00b894")]
GUESS = "#9e9e9e"

# ---------------------------------------------------------------- A, B: tool comparison
d = cbg.load()
common = d.filter(pl.all_horizontal([pl.col(t).is_finite() for t in cbg.TOOLS]))
res = {t: score(common, t, pooled=False) for t, _, _ in TOOLS}
res["baseline"] = score(common, "baseline", pooled=False)
rate = {t: d.group_by("spread").agg(r=pl.col(t).is_finite().fill_null(False).mean()) for t, _, _ in TOOLS}


def val(df, metric, s):
    return df.filter(pl.col("spread") == s)[metric].item()


# ---------------------------------------------------------------- C: validation tests
def rd(test, sub=""):
    return pl.read_csv(V / test / sub / "scores.tsv", separator="\t", infer_schema_length=None)


def pooled(t: pl.DataFrame, key: str, ids: list[str]) -> dict:
    """% of error removed per group, pooling several people: 1 - sum(n*err) / sum(n*guess err)."""
    out = {}
    for s in LABELS:
        r = t.filter(pl.col(key).is_in(ids) & (pl.col("spread") == s)).unique(subset=[key], keep="first")
        n, e, imp = r["n_calls"].to_numpy(), r["mean_abs_err"].to_numpy(), r["improvement"].to_numpy()
        out[s] = 1 - (n * e).sum() / (n * e / (1 - imp)).sum()
    return out


dep, plat, aln = rd("depth"), rd("platform"), rd("aligners")
se, rea, bt = rd("singleend"), rd("realign"), rd("build_test")


def draws(prefix, mode):
    """every random draw of people for one panel size (pooled)"""
    return [m for m in bt["model"].unique().to_list() if m.startswith(prefix + "_d") and m.endswith(mode)]


pair = ["HG00099", "HG02011"]
SECTIONS = [
    ("Sequencing depth", "52 test people", [
        ("Full depth (29–62×)", pooled(dep, "condition", ["reference"])),
        ("20×", pooled(dep, "condition", ["20"])), ("15×", pooled(dep, "condition", ["15"])),
        ("10×", pooled(dep, "condition", ["10"])), ("5×", pooled(dep, "condition", ["5"]))]),
    ("Aligner", "2 people", [
        ("BWA-MEM (as in training)", pooled(aln, "dataset", [f"{p}_original" for p in pair])),
        ("bwa-mem2", pooled(aln, "dataset", [f"{p}_bwa-mem2" for p in pair])),
        ("minimap2", pooled(aln, "dataset", [f"{p}_minimap2" for p in pair]))]),
    ("Reference & reads", "1–2 people", [
        ("Primary-only reference (no ALT contigs)", pooled(aln, "dataset", [f"{p}_bwa-mem2-primary" for p in pair])),
        ("Realigned by vntrlen", pooled(rea, "dataset", ["HG00099_realigned"])),
        ("Single-end reads", pooled(se, "dataset", ["HG00099_singleend"]))]),
    ("Platform & library", "HG002, HG005, HG00514", [
        ("NovaSeq, PCR-free (other lab)", pooled(plat, "dataset", ["A0", "C0"])),
        ("NovaSeq, PCR-plus", pooled(plat, "dataset", ["A1", "C1"])),
        ("HiSeq X, PCR-free", pooled(plat, "dataset", ["A2", "C2"])),
        ("HiSeq X, PCR-plus", pooled(plat, "dataset", ["A3", "C3"])),
        ("HiSeq 2500, 2×126", pooled(plat, "dataset", ["G"])),
        ("Element AVITI", pooled(plat, "dataset", ["E"])),
        ("MGI DNBSEQ", pooled(plat, "dataset", ["F"])),
        ("Ultima UG100 (single-end)", pooled(plat, "dataset", ["D"]))]),
    ("Repeats built by the user", "52 people, 2,907 repeats", [
        ("Shipped catalogue", pooled(bt, "model", ["shipped_catalogue"])),
        ("Built from 212 people", pooled(bt, "model", draws("n212", "auto") or ["n212_auto"])),
        ("Built from 100 people", pooled(bt, "model", draws("n100", "auto") or ["n100_auto"])),
        ("Built from 50 people", pooled(bt, "model", draws("n50", "auto") or ["n50_auto"])),
        ("Built from 20 people", pooled(bt, "model", draws("n20", "always") or ["n20_always"])),
        ("No panel (new-repeat model)", pooled(bt, "model", ["new_repeat_model"]))]),
]

# ---------------------------------------------------------------- figure
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "text.color": INK, "axes.edgecolor": "#bdbdbd",
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK, "ytick.color": INK2})
CMAP = LinearSegmentedColormap.from_list("div", ["#c8282a", "#f4a3a3", "#f7f7f7", "#84b9f3", "#1757ac"])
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
                    color="white" if v > 0.62 or v < -0.15 else INK, fontweight="bold" if a == 0 else None)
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

# C: heatmap with sections
NORM = TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=0.8)
gs = fig.add_gridspec(len(SECTIONS), 1, left=0.30, right=0.80, top=0.715, bottom=0.06, hspace=0.32,
                      height_ratios=[len(r) for _, _, r in SECTIONS])
for i, (name, who, rows) in enumerate(SECTIONS):
    ax = fig.add_subplot(gs[i, 0])
    vals = np.array([[r[1][s] for s in LABELS] for r in rows])
    ax.imshow(np.clip(vals, -1, 0.8), cmap=CMAP, norm=NORM, aspect="auto")
    for a in range(vals.shape[0]):
        for b in range(vals.shape[1]):
            v = vals[a, b]
            ax.text(b, a, f"{100 * v + 0:.0f}%".replace("-0%", "0%"), ha="center", va="center", fontsize=7.6,
                    color="white" if v > 0.55 or v < -0.7 else INK)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows])
    ax.set_xticks(range(len(LABELS)), [PRETTY[s] for s in LABELS] if i == len(SECTIONS) - 1 else [])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([b - 0.5 for b in range(len(LABELS) + 1)], minor=True)
    ax.set_yticks([a - 0.5 for a in range(len(rows) + 1)], minor=True)
    ax.grid(which="minor", color="white", lw=2)
    ax.tick_params(which="minor", length=0)
    ax.text(-0.012, 1.0 + 0.32 / len(rows), name, transform=ax.transAxes, fontweight="bold", fontsize=9,
            ha="right", va="bottom")
    ax.text(1.02, 0.5, who, transform=ax.transAxes, fontsize=7.8, color=INK2, va="center")
    if i == 0:
        ax.set_title("vntrlen under each test: % of error removed vs guessing the average", fontweight="bold",
                     fontsize=10, loc="left", pad=22)
        ax.text(-0.53, 1.0 + 1.6 / len(rows), "C", transform=ax.transAxes, fontsize=13, fontweight="bold")
    if i == len(SECTIONS) - 1:
        ax.set_xlabel("spread of lengths among training people at the repeat (bp)")
fig.text(0.30, 0.012, "Colour capped at −100% (twice the error of guessing); printed values are exact.\n"
         "0% = no better than guessing the training people's average at the repeat.", fontsize=7.6, color=INK2)

for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig_results1_draft.{ext}", dpi=250, facecolor="white")
print("wrote", HERE / "fig_results1_draft.png")

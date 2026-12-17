"""Model-construction workflow figure (Stages 1-4).

    python make_workflow_figure.py      -> workflow.pdf / workflow.png / workflow.svg (this folder)
"""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = Path(__file__).resolve().parent
INK = "#1f2933"
MUTED = "#52606d"
GREY = ("#7b8794", "#f0f2f4")
STAGE = {                      # (header colour, body tint)
    1: ("#2f6db5", "#eaf1fa"),
    2: ("#23867a", "#e7f4f2"),
    3: ("#c46a1b", "#fbf0e6"),
    4: ("#6b4fa0", "#f1edf8"),
    "new": ("#5b6b7f", "#eef1f5"),
}

fig = plt.figure(figsize=(7.5, 10.63))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100)
ax.set_ylim(0, 141.7)
ax.axis("off")


def panel(x, y, w, h, title, colours, subtitle=None, head=4.6):
    """Rounded box with a coloured title strip; returns the y of the body top."""
    edge, tint = colours
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2",
                                fc=tint, ec=edge, lw=1.2))
    ax.add_patch(FancyBboxPatch((x, y + h - head), w, head, boxstyle="round,pad=0,rounding_size=1.2",
                                fc=edge, ec=edge, lw=1.2))
    ax.add_patch(plt.Rectangle((x, y + h - head), w, head / 2, fc=edge, ec=edge, lw=0))
    ax.text(x + 1.5, y + h - head / 2, title, color="white", fontsize=9.5, fontweight="bold",
            va="center", ha="left")
    top = y + h - head - 1.2
    if subtitle:
        ax.text(x + w / 2, top - 0.4, subtitle, color=MUTED, fontsize=7.2, ha="center", va="top",
                style="italic")
        top -= 3.6
    return top


def step(x, y, w, h, text, edge, bold_first=True, size=7.4):
    """White sub-box inside a stage; first line bold."""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.8",
                                fc="white", ec=edge, lw=0.9))
    lines = text.split("\n")
    n = len(lines)
    lh = 2.15
    y0 = y + h / 2 + (n - 1) * lh / 2
    for i, line in enumerate(lines):
        ax.text(x + w / 2, y0 - i * lh, line, fontsize=size, ha="center", va="center", color=INK,
                fontweight="bold" if (i == 0 and bold_first) else "normal")


def arrow(x0, y0, x1, y1, colour=MUTED, lw=1.3, label=None, lx=0, ly=0, ha="left"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=10,
                                 color=colour, lw=lw, shrinkA=0, shrinkB=0))
    if label:
        ax.text((x0 + x1) / 2 + lx, (y0 + y1) / 2 + ly, label, fontsize=6.6, color=colour,
                ha=ha, va="center", style="italic")


# ---------------------------------------------------------------- inputs
iy, ih = 126.2, 14
inputs = [
    ("Short-read WGS", "1000 Genomes, Illumina ~30x\n290 people", "96 variables: read depth,\nread signals, sample profile"),
    ("Long-read assemblies", "vamos genotypes\n(TRCompDB v3.0)", "Truth: diploid repeat length\n27 panel & motif variables"),
    ("Reference annotation", "GRCh38 + TRCompDB\nrepeat annotation", "16 variables: repeat definition,\ngenome context, GC"),
]
for i, (t, src, var) in enumerate(inputs):
    x = 1.5 + i * 33
    top = panel(x, iy, 31, ih, t, GREY, head=4.0)
    ax.text(x + 15.5, top - 0.2, src, fontsize=7.2, ha="center", va="top", color=MUTED, linespacing=1.25)
    ax.text(x + 15.5, iy + 1.2, var, fontsize=7.2, ha="center", va="bottom", color=INK, linespacing=1.25)

# ---------------------------------------------------------------- data split
sy, sh = 115.7, 7.5
ax.add_patch(FancyBboxPatch((1.5, sy), 97, sh, boxstyle="round,pad=0,rounding_size=1.0",
                            fc="white", ec=GREY[0], lw=1.0, ls=(0, (3, 2))))
ax.text(3.2, sy + sh - 2.0, "Data split", fontsize=8, fontweight="bold", color=INK, va="center")
ax.text(3.2, sy + 3.6, "People (relatives kept together):  212 training  ·  26 for 90% prediction intervals  ·  52 test",
        fontsize=7.4, color=INK, va="center")
ax.text(3.2, sy + 1.4, "Repeats:  55,617 training  ·  1,878 for 90% prediction intervals  ·  3,009 held-out test (new-repeat model)",
        fontsize=7.4, color=INK, va="center")
for i in range(3):
    arrow(1.5 + i * 33 + 15.5, iy, 1.5 + i * 33 + 15.5, sy + sh)

# ---------------------------------------------------------------- stage 1 and 2
by, bh = 69.7, 40
c1 = STAGE[1][0]
top = panel(1.5, by, 47.5, bh, "Stage 1 · Per-repeat calibration", STAGE[1],
            "one curve per repeat · 212 people · 55,286 repeats")
step(5, top - 6.6, 40.5, 6.2, "11 short-read signals\ndepth, in-repeat reads, spanning pairs", c1)
arrow(25.25, top - 6.6, 25.25, top - 8.6, c1)
step(5, top - 15.0, 40.5, 6.4, "Ridge regression\ncombines the 11 signals into one score", c1)
arrow(25.25, top - 15.0, 25.25, top - 17.0, c1)
step(5, top - 23.6, 40.5, 6.6, "Isotonic regression\nscore → length (Theil–Sen line beyond range)", c1)
ax.text(25.25, by + 1.4, "Output: repeat-specific estimate + curve noise\nout-of-fold for training people (5 folds)",
        fontsize=7.0, ha="center", va="bottom", color=c1, linespacing=1.3)

c2 = STAGE[2][0]
top = panel(51, by, 47.5, bh, "Stage 2 · Transfer model", STAGE[2],
            "one model for all repeats · 212 people × 55,414 repeats")
step(54.5, top - 9.8, 40.5, 9.4,
     "115 inputs\nshort-read signals, sample profile,\nreference & motif annotation\n(no population length data)", c2)
arrow(74.75, top - 9.8, 74.75, top - 11.8, c2)
step(54.5, top - 18.2, 40.5, 6.4, "XGBoost (600 trees)\npredicts log length from general rules", c2)
arrow(74.75, top - 18.2, 74.75, top - 20.2, c2)
step(54.5, top - 24.6, 40.5, 4.0, "Repeat novelty score (5 nearest training repeats)", c2,
     bold_first=False, size=7.0)
ax.text(74.75, by + 1.4, "Output: cross-repeat estimate + novelty score\nout-of-fold for training people (5 folds)",
        fontsize=7.0, ha="center", va="bottom", color=c2, linespacing=1.3)

arrow(25.25, sy, 25.25, by + bh)
arrow(74.75, sy, 74.75, by + bh)

# ---------------------------------------------------------------- stage 3 (left) + new-repeat model (right)
s3y, s3h = 26, 38
c3 = STAGE[3][0]
s3w = 63.5
top = panel(1.5, s3y, s3w, s3h, "Stage 3 · Combining model", STAGE[3])
ax.text(1.5 + s3w / 2, top - 0.2, "212 people × 55,414 repeats (11.4 M rows)\n"
        "144 inputs = 139 input variables + 5 outputs of Stages 1–2",
        fontsize=7.2, color=MUTED, ha="center", va="top", style="italic", linespacing=1.3)
bw, bh3 = 26.5, 9.8
xl, xr = 4.5, 4.5 + bw + 4.0
yt = top - 6.2 - bh3
yl = yt - bh3 - 3.0
step(xl, yt, bw, bh3, "Starting point\nStage-1 estimate\n(else panel mean)", c3)
step(xr, yt, bw, bh3, "3 XGBoost models\npredict the correction:\npoint · 5th pct · 95th pct", c3)
step(xr, yl, bw, bh3, "Conformal calibration\n90% prediction intervals\nset on 26 people,\nby population spread", c3)
step(xl, yl, bw, bh3, "Result\nestimate + 90% interval\nPASS / LOW_CONF", c3)
arrow(xl + bw, yt + bh3 / 2, xr, yt + bh3 / 2, c3)
arrow(xr + bw / 2, yt, xr + bw / 2, yl + bh3, c3)
arrow(xr, yl + bh3 / 2, xl + bw, yl + bh3 / 2, c3)

cn = STAGE["new"][0]
nx, nw = 67, 31.5
top = panel(nx, s3y, nw, s3h, "New-repeat model", STAGE["new"])
ax.text(nx + nw / 2, top - 0.2, "repeats outside the catalogue\n212 people × 55,414 repeats",
        fontsize=7.2, color=MUTED, ha="center", va="top", style="italic", linespacing=1.3)
sw = nw - 5
step(nx + 2.5, top - 6.2 - 5.6, sw, 5.6, "Starting point\n2 × reference copy number", cn, size=7.1)
step(nx + 2.5, top - 6.2 - 5.6 - 2.0 - 7.6, sw, 7.6,
     "3 XGBoost models\n115 inputs as Stage 2\n(no curve, no population data)", cn, size=7.1)
b2 = top - 6.2 - 5.6 - 2.0 - 7.6
step(nx + 2.5, b2 - 2.0 - 7.6, sw, 7.6,
     "90% prediction intervals\nset on 1,878 held-out repeats;\ntested on 3,009 more", cn, size=7.1)
mx = nx + nw / 2
arrow(mx, top - 6.2 - 5.6, mx, top - 6.2 - 5.6 - 2.0, cn)
arrow(mx, b2, mx, b2 - 2.0, cn)

arrow(25.25, by, 25.25, s3y + s3h, c1, label="estimate, curve noise", lx=1.0)
arrow(58, by, 58, s3y + s3h, c2, label="estimate, novelty score", lx=-1.0, ha="right")
arrow(82.75, by, 82.75, s3y + s3h, c2, label="same input design", lx=1.0)

# ---------------------------------------------------------------- stage 4
s4y, s4h = 1.5, 22
c4 = STAGE[4][0]
top = panel(1.5, s4y, 97, s4h, "Stage 4 · Shipped model (vntrlen)", STAGE[4],
            "same people; built for all 60,504 catalogue repeats, plus repeats a user adds")
bw4 = 21.0
xs = [4 + k * (bw4 + 3.2) for k in range(4)]
bh4 = 10.0
yb = top - bh4 - 0.4
boxes4 = [
    "Curves refitted\non all 212 people\n60,150 repeats",
    "Stages 2–3 and\nnew-repeat models\nused unchanged\n(new repeats never PASS)",
    "Intervals recalibrated\non all repeats",
    "Sample checks\ndepth, platform, aligner,\nreference, sex chromosomes",
]
for x, t in zip(xs, boxes4):
    step(x, yb, bw4, bh4, t, c4)

arrow(1.5 + s3w / 2, s3y, 1.5 + s3w / 2, s4y + s4h, c3)
arrow(nx + nw / 2, s3y, nx + nw / 2, s4y + s4h, cn)

for ext in ("pdf", "png", "svg"):
    fig.savefig(OUT / f"workflow.{ext}", dpi=300)
print(f"wrote {OUT}/workflow.pdf/.png/.svg")

"""Shared colours for every paper figure (decided 2026-12-23; muted Tableau / journal style).

  Tools (from the muted Tableau set; this trio passes colour-blind checks for every pair):
      vntrlen steel blue #4E79A7, danbing-tk amber #F28E2B, GangSTR teal #76B7B2
      (sage green #59A14F was not used: it is indistinguishable from amber for red-green colour blindness)
  Two-sided scores (improvement, correlation; 0 = no better than guessing):
      coral red #E15759 (worse) - white (0) - steel blue #4E79A7 (better), darkened at the ends
  One-sided amounts (error, density): white -> muted violet #B07AA1 -> deep violet

    import sys; sys.path.insert(0, "<repo>/src/paper_figures"); import style
    style.TOOL["vntrlen"], style.DIVERGING, style.SEQUENTIAL, style.text_on(cmap, norm, v)
"""
from __future__ import annotations

import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap

STEEL, AMBER, TEAL, CORAL, VIOLET = "#4E79A7", "#F28E2B", "#76B7B2", "#E15759", "#B07AA1"
TOOL = {"vntrlen": STEEL, "danbing": AMBER, "danbing_bc_ols": AMBER, "gangstr": TEAL}
GUESS = "#999999"          # guessing the training people's average: reference, not a tool
NA = "#e4e4e4"             # not applicable / not run
INK, INK2 = "#191919", "#666666"
DIVERGING = LinearSegmentedColormap.from_list(
    "coral_steel", ["#7a1f20", CORAL, "#f3c4c4", "#f7f7f7", "#c3d3e6", STEEL, "#1f3a5c"])
SEQUENTIAL = LinearSegmentedColormap.from_list("violet", ["#ffffff", "#eadcea", VIOLET, "#6e4566", "#2f1c2c"])


def text_on(cmap, norm, v) -> str:
    """Black or white text, whichever reads better on the cell colour for value v."""
    r, g, b, _ = cmap(norm(v))
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return INK if lum > 0.5 else "white"


def rc() -> None:
    mpl.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.edgecolor": "#bdbdbd",
                         "xtick.color": INK2, "ytick.color": INK2})

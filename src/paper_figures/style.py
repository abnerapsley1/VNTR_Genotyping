"""Shared colours for every paper figure (decided 2026-12-23; muted Tableau / journal style).

  Tools (from the muted Tableau set; this trio passes colour-blind checks for every pair):
      vntrlen steel blue #4E79A7, danbing-tk amber #F28E2B, GangSTR teal #76B7B2
      (sage green #59A14F was not used: it is indistinguishable from amber for red-green colour blindness)
  Each tool has its own gradient, white at 0 deepening to its colour (tool_seq); every value below 0
  uses one muted red (tool_div: muted red - white at 0 - the tool's colour).  Used for score heatmaps
  (rows = tools), the error heatmap and each tool's scatter density.  Guessing the average: grey.
  DIVERGING / SEQUENTIAL (coral-steel, violet) remain for figures whose rows are not tools.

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


NEG = "#C2554F"   # muted red for values below 0


def _deep(hex_, f):
    from matplotlib.colors import to_rgb
    return tuple(c * f for c in to_rgb(hex_))


def tool_seq(tool: str):
    """white (0) -> the tool's colour -> a deeper shade of it.  tool 'guess' gives greys."""
    c = GUESS if tool == "guess" else TOOL[tool]
    return LinearSegmentedColormap.from_list(f"seq_{tool}", ["#ffffff", c, _deep(c, 0.45)])


def tool_div(tool: str):
    """muted red (below 0) - white (0) - the tool's colour (above 0); use with TwoSlopeNorm(vcenter=0)."""
    c = GUESS if tool == "guess" else TOOL[tool]
    return LinearSegmentedColormap.from_list(f"div_{tool}", [_deep(NEG, 0.55), NEG, "#ffffff", c, _deep(c, 0.45)])


def text_on(cmap, norm, v) -> str:
    """Black or white text, whichever reads better on the cell colour for value v."""
    r, g, b, _ = cmap(norm(v))
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return INK if lum > 0.5 else "white"


def rc() -> None:
    mpl.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.edgecolor": "#bdbdbd",
                         "xtick.color": INK2, "ytick.color": INK2})

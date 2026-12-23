"""Shared colours for every paper figure (decided 2026-12-23).

  Tools (Okabe-Ito, colour-blind safe; checked for colour-blind separation and contrast on white):
      vntrlen blue, danbing-tk vermillion, GangSTR bluish green
  Two-sided scores (improvement, correlation; 0 = no better than guessing): ColorBrewer RdBu,
      red = worse, white = 0, blue = better
  One-sided amounts (error, density): cividis, reversed so pale = small, lowest end faded towards white
      (even steps for colour-blind readers and in greyscale)

    import sys; sys.path.insert(0, "<repo>/src/paper_figures"); import style
    style.TOOL["vntrlen"], style.DIVERGING, style.SEQUENTIAL, style.text_on(cmap, norm, v)
"""
from __future__ import annotations

import matplotlib as mpl

TOOL = {"vntrlen": "#0072B2", "danbing": "#D55E00", "danbing_bc_ols": "#D55E00", "gangstr": "#009E73"}
GUESS = "#999999"          # guessing the training people's average: reference, not a tool
NA = "#e4e4e4"             # not applicable / not run
INK, INK2 = "#191919", "#666666"
DIVERGING = mpl.colormaps["RdBu"]


def _faded_cividis():
    """cividis reversed (pale yellow = few / small, dark blue = many / large), its lowest quarter faded
    towards white so sparse points on a white page stay quiet; the order of lightness is kept."""
    import numpy as np
    from matplotlib.colors import ListedColormap
    t = np.linspace(0, 1, 256)
    base = mpl.colormaps["cividis_r"](0.08 + 0.92 * t)[:, :3]
    w = (np.clip(1 - t / 0.3, 0, 1) * 0.75)[:, None]
    return ListedColormap(np.hstack([base * (1 - w) + w, np.ones((256, 1))]), name="cividis_faded")


SEQUENTIAL = _faded_cividis()


def text_on(cmap, norm, v) -> str:
    """Black or white text, whichever reads better on the cell colour for value v."""
    r, g, b, _ = cmap(norm(v))
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return INK if lum > 0.5 else "white"


def rc() -> None:
    mpl.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.edgecolor": "#bdbdbd",
                         "xtick.color": INK2, "ytick.color": INK2})

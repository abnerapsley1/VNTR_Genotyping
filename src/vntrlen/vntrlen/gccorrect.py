"""Per-sample GC-coverage correction (experimental; VALIDATION.md, Test 4).

Library preparation (PCR) and sequencing chemistry change how well GC-rich or GC-poor DNA is
covered.  Every sample's pattern is measured before genotyping (gc_depth_curve: mean depth of
random 2 kb genome windows in 5%-GC bins from 25% to 65%, relative to the sample's mean depth).
The models learned the training people's pattern, whose average is stored with the models
(gc_curve.json).  This module rescales a sample's depth-based signals so that the sample looks
as if it had the training pattern:

    f(g) = training_curve(g) / sample_curve(g)        (g = GC fraction, clamped to 0.275-0.625)

    depth ratios (repeat depth / flank depth)   x f(repeat GC) / f(flank GC)
    repeat depth and read counts per genome depth (array_depth_d20_norm, irr_count_norm,
      anchored_irr_count_norm)                  x f(repeat GC)
    spanning read pairs per genome depth        x f(flank GC)

Signals that are proportions or fragment-length shifts are left alone.  Off by default
(`vntrlen genotype --gc-correct`).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import polars as pl

FILE = "gc_curve.json"
RATIO_SIGNALS = ["depth_ratio_d20_w2000", "depth_ratio_d20_w1000", "depth_ratio_d20_w5000",
                 "depth_ratio_d1_w2000", "depth_ratio_d0_w2000"]
ARRAY_SIGNALS = ["array_depth_d20_norm", "irr_count_norm", "anchored_irr_count_norm"]
FLANK_SIGNALS = ["n_spanning_norm"]


def load(model_dir: Path) -> dict | None:
    """The training people's average GC curve stored with a model set, or None."""
    f = Path(model_dir) / FILE
    return json.loads(f.read_text())["curve"] if f.exists() else None


def _interp(curve: dict, g: np.ndarray) -> np.ndarray:
    xs = np.array(sorted(float(k) for k in curve))
    ys = np.array([curve[f"{x:.3f}"] for x in xs])
    return np.interp(np.nan_to_num(g, nan=0.45), xs, ys)      # clamped at the ends


def factor(sample: dict, train: dict, g: np.ndarray) -> np.ndarray:
    keys = sorted(set(sample) & set(train))
    if len(keys) < 4:
        return np.ones_like(g, dtype=float)
    return _interp({k: train[k] for k in keys}, g) / _interp({k: sample[k] for k in keys}, g)


def correct(feat: pl.DataFrame, sample_curve: dict | None, train_curve: dict | None) -> pl.DataFrame:
    """feat with its depth-based signals rescaled (see the module docstring)."""
    if not sample_curve or not train_curve or "array_gc" not in feat.columns:
        return feat
    ga = feat["array_gc"].cast(pl.Float64).to_numpy()
    gf = (feat["flank_gc_w2000"] if "flank_gc_w2000" in feat.columns else feat["array_gc"]) \
        .cast(pl.Float64).to_numpy()
    fa, ff = factor(sample_curve, train_curve, ga), factor(sample_curve, train_curve, gf)
    mult = {**{c: fa / ff for c in RATIO_SIGNALS}, **{c: fa for c in ARRAY_SIGNALS},
            **{c: ff for c in FLANK_SIGNALS}}
    return feat.with_columns([(pl.col(c).cast(pl.Float64) * pl.Series(m)).alias(c)
                              for c, m in mult.items() if c in feat.columns])

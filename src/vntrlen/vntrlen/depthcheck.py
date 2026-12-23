"""Depth-aware check: below the depth the models were trained at, keep weak estimates at the
repeat's usual range.

At low depth the read signal is noisier and the models' estimates scatter.  For each call:
  1. the 90% interval is set for the sample's depth: the call's interval before the conformal
     shift (stack.raw) is shifted by that depth's own amount for its interval group, re-calibrated
     on the 26 people of the 90% prediction-interval group thinned to that depth
     (VALIDATION.md, depth-aware check, step D);
  2. that interval is widened by the depth's dial t (log1p scale);
  3. if the widened interval still overlaps the training people's usual range at the repeat,
     [P5 - 0.5, P95 + 0.5] units, the evidence cannot tell this person from the usual range,
     so the estimate is moved to the nearest point of [P5, P95] (no change when it is already
     inside): the call is "held at the usual range".  Otherwise the estimate is left alone.
     The interval is extended to contain the held estimate.
chrX / chrY calls are never held (they are halved later for one-copy samples).

Two dials per depth (settings version 2), both chosen on the same 26 people, least cautious
within 0.01 of the best:
  dial_stable  stable repeats, training spread cov_panel_core90_units x bp_per_unit below
               stable_max_bp (25 bp): the most accurate stable-repeat calls (step E2).  Their
               intervals are already as narrow as the method allows, so they need a stronger dial.
  dial         every other repeat: the most accurate calls overall (step E).
At full depth nothing is held (dial and dial_stable null; decision 2026-12-23: full-depth output
unchanged, check only below ~25x); the shifts there are the shipped ones.
A version-1 settings file (no dial_stable) uses `dial` for every repeat.

Settings: depth_check.json in the model set directory, else vntrlen/data/depth_check_<set>.json
(shipped models).  The setting used is the tuned depth nearest the sample's measured depth on
a log scale (depth_median over random genome windows, as in conditions.profile).  A sample
whose depth is unknown, or a model set without settings, is left unchanged.
`vntrlen genotype --no-depth-check` turns the check off (intervals then use the shipped shifts).
"""
from __future__ import annotations

import json
import math
from importlib import resources
from pathlib import Path

import numpy as np
import polars as pl

from . import stack

FILE = "depth_check.json"
FLAG = "held_at_usual_range"
SEX = r"^(chr)?[XY]$"


def load(model_dir: Path, set_name: str) -> dict | None:
    f = Path(model_dir) / FILE
    if f.exists():
        return json.loads(f.read_text())
    pkg = resources.files("vntrlen").joinpath(f"data/depth_check_{set_name}.json")
    return json.loads(pkg.read_text()) if pkg.is_file() else None


def choose(settings: dict | None, depth: float | None) -> dict | None:
    """The tuned setting nearest `depth` on a log scale (None: no depth or no settings)."""
    if not settings or depth is None or not math.isfinite(depth) or depth <= 0:
        return None
    return min(settings["settings"], key=lambda s: abs(math.log(depth) - math.log(s["depth"])))


def held_mask(lo, hi, groups, sex, p5, p95, shift_all: float, shifts: dict, dial) -> np.ndarray:
    """`dial`: one value for every call, None (no call held), or an array per call (NaN: not held)."""
    if dial is None:
        return np.zeros(len(lo), bool)
    dial = np.broadcast_to(np.asarray(dial, dtype=float), (len(lo),))
    s = np.array([shifts.get(g, shift_all) for g in groups], dtype=float) + dial
    a, b = np.expm1(lo - s), np.expm1(hi + s)
    ok = np.isfinite(p5) & np.isfinite(p95) & np.isfinite(lo) & np.isfinite(hi) & ~sex & np.isfinite(dial)
    return ok & (a <= p95 + 0.5) & (b >= p5 - 0.5)


def dials(df: pl.DataFrame, setting: dict, p5: np.ndarray, p95: np.ndarray):
    """The dial for each call: dial_stable at stable repeats, dial elsewhere (NaN = not held)."""
    other = setting.get("dial")
    if "dial_stable" not in setting:
        return other
    nanf = lambda v: np.nan if v is None else float(v)  # noqa: E731
    bpu = (df["bp_per_unit"].cast(pl.Float64).fill_null(np.nan).to_numpy() if "bp_per_unit" in df.columns
           else np.full(df.height, np.nan))
    stable = (p95 - p5) * bpu < float(setting.get("stable_max_bp", 25.0))   # NaN compares False
    return np.where(stable, nanf(setting["dial_stable"]), nanf(other))


def apply(df: pl.DataFrame, setting: dict | None) -> pl.DataFrame:
    """After stack.predict: re-set the intervals for the depth and hold weak estimates.
    Adds est_units_unadjusted and held_at_usual (always, so output columns do not depend on it)."""
    df = df.with_columns(est_units_unadjusted=pl.col("est_units"), held_at_usual=pl.lit(False))
    if setting is None or df.height == 0:
        return df
    lp, lo, hi = (df[c].cast(pl.Float64).to_numpy() for c in ("raw_lp", "raw_lo", "raw_hi"))
    g = df["interval_group"].to_numpy()
    t = np.array([setting["shift_by_group"].get(x, setting["shift_all"]) for x in g], dtype=float)
    y_lo, y_hi = stack.interval(lo, hi, t, lp)
    nan = lambda c: df[c].cast(pl.Float64).fill_null(np.nan).to_numpy() if c in df.columns else np.full(df.height, np.nan)  # noqa: E731
    p5, p95 = nan("cov_panel_p5_units"), nan("cov_panel_p95_units")
    sex = df["chrom"].cast(pl.Utf8).fill_null("").str.contains(SEX).to_numpy()
    h = held_mask(lo, hi, g, sex, p5, p95, setting["shift_all"], setting["shift_by_group"],
                  dials(df, setting, p5, p95))
    est = df["est_units"].cast(pl.Float64).to_numpy()
    new = np.where(h, np.clip(est, p5, p95), est)
    pt = np.round(np.clip(new, 0, None))
    return df.with_columns(est_units=pl.Series(new), ci90_lo_units=pl.Series(np.minimum(y_lo, pt)),
                           ci90_hi_units=pl.Series(np.maximum(y_hi, pt)),
                           held_at_usual=pl.Series(h & (np.round(new) != np.round(est))))

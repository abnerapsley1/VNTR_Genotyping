"""The new-repeat model: genotypes repeats that match no catalogue repeat.

It uses only what is known for any repeat: the sample's read signals and sequencing
profile, the repeat's size and motif (BED, or inferred from the reference), and
annotation looked up in the bundled TRCompDB table (segmental duplication, transposable
elements, GC, recombination distance).  It starts from 2 x the reference copy number and
predicts the correction; the 90% interval is adjusted per quintile of its raw width, as
calibrated on repeats held out of training.

Accuracy on held-out repeats (stack/new_repeat/new_repeat.json, "performance") is well
below that of catalogued repeats, so its calls are never PASS.

stack/new_repeat/:  point.json, q_lo.json, q_hi.json (XGBoost), new_repeat.json (inputs, shifts)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import polars as pl

from . import gbm
from .stack import _X, interval


class NewRepeatModel:
    def __init__(self, d: Path):
        self.dir = Path(d)
        self.meta = json.loads((self.dir / "new_repeat.json").read_text())
        self.point = gbm.load(self.dir / "point.json")
        self.q_lo = gbm.load(self.dir / "q_lo.json")
        self.q_hi = gbm.load(self.dir / "q_hi.json")

    @classmethod
    def from_model_set(cls, ms) -> "NewRepeatModel | None":
        d = ms.stack_dir() / "new_repeat"
        return cls(d) if (d / "new_repeat.json").exists() else None

    @property
    def performance(self) -> dict:
        return self.meta.get("performance", {})

    def predict(self, df: pl.DataFrame) -> pl.DataFrame:
        """df: extracted features + annotate() covariates, one row per repeat.
        Adds est_units, ci90_lo_units, ci90_hi_units, interval_group."""
        a = np.log1p(np.clip(2 * df["cov_ref_units_est"].cast(pl.Float64).to_numpy(), 1, None))
        X = _X(df, self.meta["features"])
        p = gbm.predict(self.point, X)
        lp, lo, hi = a + p, a + np.minimum(gbm.predict(self.q_lo, X), p), a + np.maximum(gbm.predict(self.q_hi, X), p)
        edges = self.meta["width_edges"]
        groups = np.array([f"width_q{k + 1}" for k in range(len(edges) + 1)])[np.digitize(hi - lo, edges)]
        shifts, t_all = self.meta["conformal_shift_by_group"], self.meta["conformal_shift"]
        t = np.array([shifts.get(g, t_all) for g in groups])
        y_lo, y_hi = interval(lo, hi, t, lp)
        return df.with_columns(est_units=pl.Series(np.clip(np.expm1(lp), 0, None)),
                               ci90_lo_units=pl.Series(y_lo), ci90_hi_units=pl.Series(y_hi),
                               interval_group=pl.Series(groups))

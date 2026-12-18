"""Export every repeat's Stage 1 curve from the shipped models as tables.

    python src/VNTR_AbsoluteGenotyping/scripts/export_curve_weights.py
-> src/VNTR_AbsoluteGenotyping/docs/stage1_ridge_weights.csv.gz
   src/VNTR_AbsoluteGenotyping/docs/stage1_isotonic_knots.csv.gz

A repeat's Stage 1 estimate for a person (vntrlen/curves.py) is

    z_j   = (x_j - mean_j) / sd_j          x_j = signal j; a missing x_j is replaced by median_j first
    score = intercept + sum_j weight_j * z_j
    units = isotonic step function of score (knots file), linear between knots;
            outside [score_min, score_max] the Theil-Sen line  theil_sen_slope * score + theil_sen_intercept;
            never below 0.

median/mean/sd are over the training people at that repeat; the weights come from
sklearn RidgeCV(alphas=numpy.logspace(-2, 3, 12)), which picks the shrinkage strength (alpha) with
the lowest leave-one-out squared error.  The shipped curves do not store alpha, so it is
recovered here by refitting each repeat on the same people; the refit must reproduce the
stored weights (checked, reported as max_weight_diff).

Note: array_depth_d20_norm and depth_ratio_d20_w2000 are the same quantity (depth inside the repeat /
depth over 2 kb each side, MAPQ >= 20), so ridge gives them identical weights: the curves combine 10
distinct measurements.

Rows: one per repeat and curve type: 'paired-end' (11 signals) and 'single-end' (8 signals; the
3 read-pair signals are blank).  kind: ridge | constant (every training person has the same
length: the estimate is that length) | none (fewer than 8 training people with truth).
"""
from __future__ import annotations

import gzip
import sys
import warnings
from pathlib import Path

import numpy as np
import polars as pl
from joblib import Parallel, delayed
from sklearn.linear_model import RidgeCV

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "src" / "vntrlen"))
from vntrlen import curves  # noqa: E402

SET = REPO / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1"
TABLE = ROOT / "work" / "model" / "model_table.parquet"
OUT = ROOT / "docs" / "stage1_ridge_weights.csv.gz"
KNOTS = ROOT / "docs" / "stage1_isotonic_knots.csv.gz"
SIGS = curves.SIGNAL_SHORTLIST
MODES = {"pe": ("paired-end", curves.SIGNAL_SHORTLIST), "se": ("single-end", curves.SE_SHORTLIST)}


def refit_alpha(X: np.ndarray, y: np.ndarray, p: dict) -> tuple[float, float]:
    """Alpha chosen by RidgeCV on the stored preprocessing, and max |refit - stored| weight."""
    ok = np.isfinite(y)
    X, y = X[ok], y[ok]
    Xf = np.where(np.isfinite(X), X, np.asarray(p["med"]))
    Z = (Xf - np.asarray(p["mu"])) / np.asarray(p["sd"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = RidgeCV(alphas=curves.RIDGE_ALPHAS).fit(Z, y)
    return float(m.alpha_), float(np.max(np.abs(m.coef_ - np.asarray(p["coef"]))))


def rows_for(lid: str, cj: str | None, X: np.ndarray | None, y: np.ndarray | None):
    c = curves.loads(cj)
    rows, knots = [], []
    for key, (label, shortlist) in MODES.items():
        e = c.get(key)
        r = {"locus_id": lid, "curve": label}
        if not e:
            rows.append(dict(r, kind="none", n_people=None if y is None else int(np.isfinite(y).sum())))
            continue
        name, p = e
        const = p["x_min"] == p["x_max"]
        r.update(kind="constant" if const else "ridge", n_people=p["n"],
                 ridge_alpha=None, max_weight_diff=None, intercept=p["intercept"],
                 score_min=p["x_min"], score_max=p["x_max"], isotonic_n_knots=len(p["iso_x"]),
                 theil_sen_slope=p["lin_slope"], theil_sen_intercept=p["lin_intercept"],
                 resid_sd=p["resid_sd"], train_pearson_score_vs_truth=p["train_pearson"])
        if not const and X is not None:
            cols = [SIGS.index(s) for s in p["signals"]]
            r["ridge_alpha"], r["max_weight_diff"] = refit_alpha(X[:, cols], y, p)
        for j, s in enumerate(p["signals"]):
            r[f"{s}__median_fill"] = p["med"][j]
            r[f"{s}__mean"] = p["mu"][j]
            r[f"{s}__sd"] = p["sd"][j]
            r[f"{s}__weight"] = p["coef"][j]
        rows.append(r)
        knots += [(lid, label, k + 1, sx, sy) for k, (sx, sy) in enumerate(zip(p["iso_x"], p["iso_y"]))]
    return rows, knots


def chunk(items):
    out_r, out_k = [], []
    for it in items:
        r, k = rows_for(*it)
        out_r += r
        out_k += k
    return out_r, out_k


def main() -> None:
    loci = pl.read_parquet(SET / "loci.parquet", columns=["locus_id", "curves"])
    tbl = (pl.scan_parquet(TABLE).filter(pl.col("sample_fold") == "train")
           .select(["locus_id", "combined_units"] + SIGS).collect())
    data = {lid[0]: (g.select(SIGS).to_numpy().astype(float), g["combined_units"].to_numpy().astype(float))
            for lid, g in tbl.group_by(["locus_id"])}
    items = [(lid, cj, *data.get(lid, (None, None))) for lid, cj in loci.iter_rows()]
    n = 240
    parts = Parallel(n_jobs=30)(delayed(chunk)(items[i::n]) for i in range(n))
    rows = [r for p in parts for r in p[0]]
    knots = [k for p in parts for k in p[1]]

    head = ["locus_id", "curve", "kind", "n_people", "ridge_alpha", "intercept", "score_min", "score_max",
            "isotonic_n_knots", "theil_sen_slope", "theil_sen_intercept", "resid_sd",
            "train_pearson_score_vs_truth", "max_weight_diff"]
    sig_cols = [f"{s}__{q}" for s in SIGS for q in ("median_fill", "mean", "sd", "weight")]
    df = (pl.DataFrame(rows, infer_schema_length=None)
          .select([pl.col(c) if c in {k for row in rows for k in row} else pl.lit(None).alias(c) for c in head + sig_cols])
          .sort("locus_id", "curve"))
    bad = df.filter(pl.col("max_weight_diff") > 1e-6)
    print(f"refit check: {df['max_weight_diff'].is_not_null().sum():,} ridge curves refitted; "
          f"max weight difference {df['max_weight_diff'].max():.2e}; {bad.height} above 1e-6")
    with gzip.open(OUT, "wb") as fh:
        df.drop("max_weight_diff").write_csv(fh, float_precision=8)
    with gzip.open(KNOTS, "wb") as fh:
        pl.DataFrame(knots, schema=["locus_id", "curve", "knot", "score", "units"], orient="row").sort(
            "locus_id", "curve", "knot").write_csv(fh, float_precision=8)
    print(f"wrote {OUT} ({df.height:,} rows x {df.width} cols), {KNOTS} ({len(knots):,} knots)")
    pe = df.filter((pl.col("curve") == "paired-end") & (pl.col("kind") == "ridge"))
    print(df.group_by("curve", "kind").len().sort("curve", "kind"))
    print(pe.group_by("ridge_alpha").len().sort("ridge_alpha")
          .with_columns(pct=(pl.col("len") / pe.height * 100).round(1)))


if __name__ == "__main__":
    main()

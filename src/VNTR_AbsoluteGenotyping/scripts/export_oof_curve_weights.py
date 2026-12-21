"""Export the out-of-fold (training-only) Stage 1 curves: the 5 fits per repeat that produced the
Stage 1 estimates for training people, which Stage 3 was trained on.

    python src/VNTR_AbsoluteGenotyping/scripts/export_oof_curve_weights.py
-> src/VNTR_AbsoluteGenotyping/docs/stage1_oof_ridge_weights.csv.gz
   src/VNTR_AbsoluteGenotyping/docs/stage1_oof_isotonic_knots.csv.gz
   src/VNTR_AbsoluteGenotyping/docs/stage1_oof_folds.csv

Same format as stage1_ridge_weights.csv.gz / stage1_isotonic_knots.csv.gz (export_curve_weights.py,
the curves refitted on all training people, which are shipped and used to score test people), plus
a 'fold' column. Fold f's curve is fitted on the training people NOT in fold f, and gives the
Stage 1 estimates for the training people in fold f. Folds: each training person is assigned to
one of 5 folds by a hash of their sample id (config model.random_seed, model.stack_cv_folds), as in
pipeline/model/per_locus_calibration.py. Research Stage 1 used paired-end curves (11 signals) only,
so there is no single-end curve here.

The fits are recomputed (they were not stored) with the same code (vntrlen.curves.fit_ridge),
people, folds and settings; the script checks that each refit reproduces the stored out-of-fold
estimates in work/model/plc_predictions.parquet and reports the largest difference.
"""
from __future__ import annotations

import gzip
import hashlib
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

TABLE = ROOT / "work" / "model" / "model_table.parquet"
PLC = ROOT / "work" / "model" / "plc_predictions.parquet"
OUT = ROOT / "docs" / "stage1_oof_ridge_weights.csv.gz"
KNOTS = ROOT / "docs" / "stage1_oof_isotonic_knots.csv.gz"
FOLDS = ROOT / "docs" / "stage1_oof_folds.csv"
SIGS = curves.SIGNAL_SHORTLIST
SEED, K, MIN_N = 20260831, 5, 8           # config.yaml: random_seed, stack_cv_folds, min_panel_samples_per_locus


def cv_fold(sample_id: str) -> int:       # = per_locus_calibration._sample_cv_fold
    h = hashlib.sha1(f"{SEED}:cv:{sample_id}".encode()).digest()
    return int.from_bytes(h[:8], "big") % K


def alpha_of(X: np.ndarray, y: np.ndarray, p: dict) -> float:
    """The RidgeCV alpha behind p (fit_ridge does not store it): refit on its own preprocessing."""
    ok = np.isfinite(y)
    Z = (np.where(np.isfinite(X[ok]), X[ok], np.asarray(p["med"])) - np.asarray(p["mu"])) / np.asarray(p["sd"])
    return float(RidgeCV(alphas=curves.RIDGE_ALPHAS).fit(Z, y[ok]).alpha_)


def one_locus(lid, X, y, cvf, stored):
    rows, knots, maxdiff, nchk, nbad = [], [], 0.0, 0, 0
    for f in range(K):
        held, fit = cvf == f, cvf != f
        r = {"locus_id": lid, "fold": f + 1, "n_people_left_out": int(held.sum())}
        e = curves.fit_ridge({c: X[fit, j] for j, c in enumerate(SIGS)}, y[fit], SIGS, MIN_N)
        if e is None:
            rows.append(dict(r, kind="none", n_people=int(np.isfinite(y[fit]).sum())))
            continue
        p = e[1]
        const = p["x_min"] == p["x_max"]
        r.update(kind="constant" if const else "ridge", n_people=p["n"],
                 ridge_alpha=None if const else alpha_of(X[fit], y[fit], p), intercept=p["intercept"],
                 score_min=p["x_min"], score_max=p["x_max"], isotonic_n_knots=len(p["iso_x"]),
                 theil_sen_slope=p["lin_slope"], theil_sen_intercept=p["lin_intercept"],
                 resid_sd=p["resid_sd"], train_pearson_score_vs_truth=p["train_pearson"])
        for j, s in enumerate(p["signals"]):
            r[f"{s}__median_fill"], r[f"{s}__mean"] = p["med"][j], p["mu"][j]
            r[f"{s}__sd"], r[f"{s}__weight"] = p["sd"][j], p["coef"][j]
        rows.append(r)
        knots += [(lid, f + 1, k + 1, sx, sy) for k, (sx, sy) in enumerate(zip(p["iso_x"], p["iso_y"]))]
        if held.any():                       # reproduce the stored out-of-fold estimates
            pred = curves.predict_entry(e, {c: X[held, j] for j, c in enumerate(SIGS)})[0]
            d = np.abs(pred - stored[held])
            d = d[np.isfinite(d)]
            if d.size:
                maxdiff = max(maxdiff, float(d.max()))
                nchk += d.size
                nbad += int((d > 1e-3).sum())
    return rows, knots, (maxdiff, nchk, nbad)


def chunk(items):
    warnings.filterwarnings("ignore")
    np.seterr(all="ignore")
    out = [one_locus(*it) for it in items]
    return ([r for o in out for r in o[0]], [k for o in out for k in o[1]],
            (max([o[2][0] for o in out] + [0.0]), sum(o[2][1] for o in out), sum(o[2][2] for o in out)))


def main() -> None:
    tbl = (pl.scan_parquet(TABLE).filter((pl.col("locus_fold") == "train") & (pl.col("sample_fold") == "train"))
           .select(["locus_id", "sample_id", "combined_units"] + SIGS).collect())
    plc = pl.read_parquet(PLC, columns=["locus_id", "sample_id", "plc_pred"])
    tbl = tbl.join(plc, on=["locus_id", "sample_id"], how="left").with_columns(
        cvf=pl.col("sample_id").map_elements(cv_fold, return_dtype=pl.Int64)).sort("locus_id", "sample_id")
    folds = tbl.select("sample_id", "cvf").unique().sort("sample_id").with_columns(fold=pl.col("cvf") + 1).drop("cvf")
    folds.write_csv(FOLDS)
    print("people per fold:", folds.group_by("fold").len().sort("fold").rows())
    items = [(lid, g.select(SIGS).to_numpy().astype(float), g["combined_units"].to_numpy().astype(float),
              g["cvf"].to_numpy(), g["plc_pred"].to_numpy().astype(float))
             for (lid,), g in tbl.group_by(["locus_id"], maintain_order=True)]
    print(f"{len(items):,} repeats x {K} folds")
    n = 480
    parts = Parallel(n_jobs=30)(delayed(chunk)(items[i::n]) for i in range(n))
    rows = [r for p in parts for r in p[0]]
    knots = [k for p in parts for k in p[1]]
    maxdiff = max(p[2][0] for p in parts)
    nchk, nbad = sum(p[2][1] for p in parts), sum(p[2][2] for p in parts)
    head = ["locus_id", "fold", "n_people_left_out", "kind", "n_people", "ridge_alpha", "intercept", "score_min",
            "score_max", "isotonic_n_knots", "theil_sen_slope", "theil_sen_intercept", "resid_sd",
            "train_pearson_score_vs_truth"]
    sig_cols = [f"{s}__{q}" for s in SIGS for q in ("median_fill", "mean", "sd", "weight")]
    have = {k for row in rows for k in row}
    df = (pl.DataFrame(rows, infer_schema_length=None)
          .select([pl.col(c) if c in have else pl.lit(None).alias(c) for c in head + sig_cols])
          .sort("locus_id", "fold"))
    print(f"reproduction check: {nchk:,} stored out-of-fold estimates compared; {nbad:,} differ by > 0.001 units; "
          f"largest difference {maxdiff:.2e} units")
    with gzip.open(OUT, "wb") as fh:
        df.write_csv(fh, float_precision=8)
    with gzip.open(KNOTS, "wb") as fh:
        pl.DataFrame(knots, schema=["locus_id", "fold", "knot", "score", "units"], orient="row").sort(
            "locus_id", "fold", "knot").write_csv(fh, float_precision=8)
    print(f"wrote {OUT} ({df.height:,} rows x {df.width} cols), {KNOTS} ({len(knots):,} knots), {FOLDS}")
    print(df.group_by("kind").len().sort("kind"))
    rd = df.filter(pl.col("kind") == "ridge")
    print(rd.group_by("ridge_alpha").len().sort("ridge_alpha").with_columns(pct=(pl.col("len") / rd.height * 100).round(1)))


if __name__ == "__main__":
    main()

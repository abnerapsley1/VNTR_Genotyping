"""Re-score the Stage 1 method comparison with the paper's metrics (src/VNTR_Benchmark/group_metrics.py).

One call set for everything: test people's calls where all ten Stage 1 methods and all four
end-to-end runs gave an estimate. Estimates are rounded to whole units. Baseline = the training
people's mean length at the repeat (the 'mean' method).

Writes results/by_group.tsv: one row per stage x method x variability group.

    python analyses/curve_method_comparison/score_by_group.py
"""
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2] / "VNTR_Benchmark"))
from evaluate_stage1 import METHODS  # noqa: E402
from group_metrics import add_spread, score  # noqa: E402

BUNDLE_LOCI = HERE.parents[3] / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"

RUNS = ["ridge_iso", "huber", "svr", "rf"]


def main() -> None:
    d = (pl.read_parquet(HERE / "results" / "stage1_predictions.parquet")
         .filter(pl.col("sample_fold") == "test").drop("sample_fold"))
    for r in RUNS:
        p = (pl.read_parquet(HERE / "work_stage2" / r / "predictions.parquet",
                             columns=["locus_id", "sample_id", "sample_fold", "y_pred"])
             .filter(pl.col("sample_fold") == "test").select("locus_id", "sample_id", pl.col("y_pred").alias(f"s3_{r}")))
        d = d.join(p, on=["locus_id", "sample_id"], how="inner")
    cols = METHODS + [f"s3_{r}" for r in RUNS]
    n0 = d.height
    d = d.filter(pl.all_horizontal([pl.col(c).is_finite() for c in cols]))
    d = add_spread(d.join(pl.read_parquet(BUNDLE_LOCI, columns=["locus_id", "bp_per_unit"]), on="locus_id", how="left"))
    d = d.with_columns(baseline=pl.col("mean"))
    print(f"{d.height:,} of {n0:,} test calls have every estimate; {d['sample_id'].n_unique()} people, "
          f"{d['locus_id'].n_unique():,} repeats")
    out = []
    for m in METHODS:
        out.append(score(d, m).with_columns(stage=pl.lit("stage1"), method=pl.lit(m)))
    for r in RUNS:
        out.append(score(d, f"s3_{r}").with_columns(stage=pl.lit("stage3"), method=pl.lit(r)))
    res = pl.concat(out).select("stage", "method", pl.exclude("stage", "method"))
    res.write_csv(HERE / "results" / "by_group.tsv", separator="\t")
    with pl.Config(tbl_rows=200, tbl_cols=20, tbl_width_chars=250, float_precision=3):
        print(res.select("stage", "method", "spread", "n_calls", "mean_abs_err", "mean_abs_err_bp", "improvement",
                         "repeat_r", "n_repeats_r", "rel_err", "within_1"))


if __name__ == "__main__":
    main()

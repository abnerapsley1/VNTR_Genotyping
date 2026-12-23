"""Depth-aware check, step G: the 52 test people with the check off and on, at full depth, 20x,
15x, 10x and 5x.  Paper metrics per bp spread group (group_metrics.py) plus 90% interval
coverage and how often an unusual person (true length outside the training P5-P95) is still
called outside that range on the correct side ("caught").

Inputs
  thinned: src/vntrlen/validation/work/depth_raw/<depth>/<sample>.tsv (run_test_depth_raw.py:
           vntrlen with the check off, keeping raw_lp/raw_lo/raw_hi/interval_group); "on" applies
           vntrlen.depthcheck.apply with the shipped settings, exactly as vntrlen genotype does
           (checked end to end on two people, see VALIDATION.md)
  full:    data/vntrlen_bundle/test_predictions_package.parquet; at full depth the check is off
           and the shifts are the shipped ones, so on = off
  truth:   combined_units in test_predictions_package (vamos)

    (vntr_analysis env) python src/VNTR_AbsoluteGenotyping/analyses/depth_check/step_g_test.py
    -> results/step_g_test.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "src" / "vntrlen"))
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark"))
from vntrlen import depthcheck  # noqa: E402
import group_metrics as gm  # noqa: E402

RAW = ROOT / "src" / "vntrlen" / "validation" / "work" / "depth_raw"
PKG = ROOT / "data" / "vntrlen_bundle" / "test_predictions_package.parquet"
LOCI = sorted((ROOT / "data" / "vntrlen_bundle").glob("*/shipped_GRCh38_v1/loci.parquet"))[0]
OUT = HERE / "results" / "step_g_test.tsv"
SETTINGS = depthcheck.load(Path("/nonexistent"), "shipped_GRCh38_v1")


def loci() -> pl.DataFrame:
    l = pl.read_parquet(LOCI, columns=["locus_id", "cov_mean_combined_units", "bp_per_unit", "cov_panel_p5_units",
                                       "cov_panel_p95_units"]).rename({"cov_mean_combined_units": "baseline"})
    return gm.add_spread(l)


def thinned(depth: str, truth: pl.DataFrame, L: pl.DataFrame) -> pl.DataFrame:
    cols = ["sample_id", "model_locus_id", "chrom", "est_units", "ci90_lo_units", "ci90_hi_units", "tier",
            "raw_lp", "raw_lo", "raw_hi", "interval_group"]
    d = pl.concat([pl.read_csv(f, separator="\t", columns=cols, infer_schema_length=0)
                   for f in sorted((RAW / depth).glob("*.tsv"))])
    d = (d.filter(pl.col("tier") != "NA").rename({"model_locus_id": "locus_id"})
         .with_columns([pl.col(c).cast(pl.Float64) for c in ("est_units", "ci90_lo_units", "ci90_hi_units",
                                                             "raw_lp", "raw_lo", "raw_hi")]))
    d = d.join(truth, on=["sample_id", "locus_id"]).join(L, on="locus_id").filter(pl.col("spread").is_not_null())
    setting = next(s for s in SETTINGS["settings"] if s["label"] == depth)
    on = depthcheck.apply(d, setting)
    return d.select("sample_id", "locus_id", "spread", "truth", "baseline", "bp_per_unit", "cov_panel_p5_units",
                    "cov_panel_p95_units", est_off="est_units", lo_off="ci90_lo_units", hi_off="ci90_hi_units").with_columns(
        est_on=on["est_units"], lo_on=on["ci90_lo_units"], hi_on=on["ci90_hi_units"], held=on["held_at_usual"])


def full(truth: pl.DataFrame, L: pl.DataFrame) -> pl.DataFrame:
    d = (pl.read_parquet(PKG, columns=["sample_id", "locus_id", "est_units", "ci90_lo_units", "ci90_hi_units", "tier"])
         .filter(pl.col("tier") != "NA").join(truth, on=["sample_id", "locus_id"]).join(L, on="locus_id")
         .filter(pl.col("spread").is_not_null()))
    return d.select("sample_id", "locus_id", "spread", "truth", "baseline", "bp_per_unit", "cov_panel_p5_units",
                    "cov_panel_p95_units", est_off="est_units", lo_off="ci90_lo_units", hi_off="ci90_hi_units").with_columns(
        est_on=pl.col("est_off"), lo_on=pl.col("lo_off"), hi_on=pl.col("hi_off"), held=pl.lit(False))


def caught(d: pl.DataFrame, est: str) -> pl.Expr:
    r = pl.col(est).round().clip(lower_bound=0)
    p5, p95 = pl.col("cov_panel_p5_units"), pl.col("cov_panel_p95_units")
    return ((pl.col("truth") < p5) & (r < p5)) | ((pl.col("truth") > p95) & (r > p95))


def main() -> None:
    truth = pl.read_parquet(PKG, columns=["sample_id", "locus_id", "combined_units"]).rename(
        {"combined_units": "truth"}).with_columns(pl.col("truth").cast(pl.Float64))
    L = loci()
    rows = []
    for depth in ["full", "20", "15", "10", "5"]:
        d = full(truth, L) if depth == "full" else thinned(depth, truth, L)
        off = gm.score(d, "est_off", lo="lo_off", hi="hi_off")
        on = gm.score(d, "est_on", lo="lo_on", hi="hi_on")
        unusual = (pl.col("truth") < pl.col("cov_panel_p5_units")) | (pl.col("truth") > pl.col("cov_panel_p95_units"))
        extra = d.with_columns(u=unusual, c_off=caught(d, "est_off") & unusual, c_on=caught(d, "est_on") & unusual)
        ex = pl.concat([extra.group_by("spread").agg(held=pl.col("held").mean(), n_unusual=pl.col("u").sum(),
                                                     caught_off=pl.col("c_off").sum(), caught_on=pl.col("c_on").sum()),
                        extra.select(spread=pl.lit("all"), held=pl.col("held").mean(), n_unusual=pl.col("u").sum(),
                                     caught_off=pl.col("c_off").sum(), caught_on=pl.col("c_on").sum())],
                       how="vertical_relaxed")
        m = (off.select("spread", "n_calls", improvement_off="improvement", repeat_r_off="repeat_r",
                        mae_bp_off="mean_abs_err_bp", coverage_off="coverage90", width_off="ci90_width")
             .join(on.select("spread", improvement_on="improvement", repeat_r_on="repeat_r", mae_bp_on="mean_abs_err_bp",
                             coverage_on="coverage90", width_on="ci90_width"), on="spread")
             .join(ex, on="spread").with_columns(depth=pl.lit(depth), n_people=pl.lit(d["sample_id"].n_unique())))
        rows.append(m)
        print(depth, d["sample_id"].n_unique(), d.height, flush=True)
        print(m.select("spread", "improvement_off", "improvement_on", "repeat_r_off", "repeat_r_on", "coverage_off",
                       "coverage_on", "held"), flush=True)
    pl.concat(rows).write_csv(OUT, separator="\t", float_precision=4)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()

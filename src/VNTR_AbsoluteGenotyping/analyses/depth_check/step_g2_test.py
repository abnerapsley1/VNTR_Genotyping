"""Depth-aware check, step G2: the 52 test people at full depth, 20x, 15x, 10x and 5x with the check
off, with the previous check (one dial for every repeat, steps E-F) and with the new check (a
separate dial for stable repeats, step E2).  Paper metrics per bp spread group (group_metrics.py),
share of estimates moved, 90% interval coverage, and how often an unusual person (true length
outside the training P5-P95) is still called outside that range on the correct side ("caught").

Inputs: src/vntrlen/validation/work/depth_raw/<depth>/<sample>.tsv (run_test_depth_raw.py: vntrlen
with the check off, keeping raw_lp/raw_lo/raw_hi/interval_group; full depth added for step G2).
"previous" and "new" apply vntrlen.depthcheck.apply exactly as vntrlen genotype does, with the
version-1 setting (dial_stable removed) and the shipped version-2 setting.

    (vntr_analysis env) python src/VNTR_AbsoluteGenotyping/analyses/depth_check/step_g2_test.py
    -> results/step_g2_test.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import step_g_test as sg  # noqa: E402

depthcheck, gm = sg.depthcheck, sg.gm
OUT = HERE / "results" / "step_g2_test.tsv"
V = ["off", "prev", "new"]


def loci() -> pl.DataFrame:
    return sg.loci()


def calls(depth: str, truth: pl.DataFrame, L: pl.DataFrame) -> pl.DataFrame:
    cols = ["sample_id", "model_locus_id", "chrom", "est_units", "ci90_lo_units", "ci90_hi_units", "tier",
            "raw_lp", "raw_lo", "raw_hi", "interval_group"]
    d = pl.concat([pl.read_csv(f, separator="\t", columns=cols, infer_schema_length=0)
                   for f in sorted((sg.RAW / depth).glob("*.tsv"))])
    d = (d.filter(pl.col("tier") != "NA").rename({"model_locus_id": "locus_id"})
         .with_columns([pl.col(c).cast(pl.Float64) for c in ("est_units", "ci90_lo_units", "ci90_hi_units",
                                                             "raw_lp", "raw_lo", "raw_hi")]))
    d = d.join(truth, on=["sample_id", "locus_id"]).join(L, on="locus_id").filter(pl.col("spread").is_not_null())
    new = next(s for s in sg.SETTINGS["settings"] if s["label"] == depth)
    prev = {k: v for k, v in new.items() if k != "dial_stable"}
    keep = ["sample_id", "locus_id", "spread", "truth", "baseline", "bp_per_unit", "cov_panel_p5_units",
            "cov_panel_p95_units"]
    out = d.select(keep + [pl.col("est_units").alias("est_off"), pl.col("ci90_lo_units").alias("lo_off"),
                           pl.col("ci90_hi_units").alias("hi_off"), pl.lit(False).alias("held_off")])
    for name, s in (("prev", prev), ("new", new)):
        a = depthcheck.apply(d, s)
        out = out.with_columns(**{f"est_{name}": a["est_units"], f"lo_{name}": a["ci90_lo_units"],
                                  f"hi_{name}": a["ci90_hi_units"], f"held_{name}": a["held_at_usual"]})
    return out


def main() -> None:
    truth = pl.read_parquet(sg.PKG, columns=["sample_id", "locus_id", "combined_units"]).rename(
        {"combined_units": "truth"}).with_columns(pl.col("truth").cast(pl.Float64))
    L = loci()
    unusual = (pl.col("truth") < pl.col("cov_panel_p5_units")) | (pl.col("truth") > pl.col("cov_panel_p95_units"))
    rows = []
    for depth in ["full", "20", "15", "10", "5"]:
        d = calls(depth, truth, L)
        for v in V:
            m = gm.score(d, f"est_{v}", lo=f"lo_{v}", hi=f"hi_{v}").select(
                "spread", "n_calls", "improvement", "repeat_r", "mean_abs_err_bp", "coverage90", "ci90_width")
            x = d.with_columns(u=unusual, c=sg.caught(d, f"est_{v}") & unusual, h=pl.col(f"held_{v}"))
            agg = dict(moved=pl.col("h").mean(), n_unusual=pl.col("u").sum(), caught=pl.col("c").sum())
            ex = pl.concat([x.group_by("spread").agg(**agg), x.select(spread=pl.lit("all"), **agg)],
                           how="vertical_relaxed")
            rows.append(m.join(ex, on="spread").with_columns(depth=pl.lit(depth), check=pl.lit(v),
                                                             n_people=pl.lit(d["sample_id"].n_unique())))
        print(depth, d["sample_id"].n_unique(), d.height, flush=True)
    r = pl.concat(rows)
    r.write_csv(OUT, separator="\t", float_precision=4)
    print(r.filter(pl.col("spread").is_in(["0", "1-24", "all"])).select(
        "depth", "spread", "check", "improvement", "repeat_r", "coverage90", "moved", "caught", "n_unusual"))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()

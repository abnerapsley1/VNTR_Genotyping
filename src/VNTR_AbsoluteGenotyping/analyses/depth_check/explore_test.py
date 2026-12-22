"""EXPLORATORY ONLY (scored on the test people, so not used to set anything): how much could
the depth-aware check gain?  Rule: widen each call's 90% interval by t on the log1p scale; if
the widened interval overlaps the training people's usual range (P5-P95, units), pull the
estimate to the nearest point of that range (no change when it is already inside).
Uses the existing depth-test outputs (src/vntrlen/validation/work/depth/<depth>/*.tsv).
-> results/explore_test.tsv  (depth, t, spread, improvement, ...; t = -1 means check off)
"""
from __future__ import annotations
import glob, sys
from pathlib import Path
import numpy as np
import polars as pl

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark"))
import group_metrics as gm  # noqa: E402

DEPTH = ROOT / "src/vntrlen/validation/work/depth"
OUT = Path(__file__).parent / "results"; OUT.mkdir(exist_ok=True)
TS = [-1, 0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2]

truth = pl.read_parquet(ROOT / "data/vntrlen_bundle/test_predictions_package.parquet",
                        columns=["sample_id", "locus_id", "combined_units"]).rename({"combined_units": "truth"})
loci = pl.read_parquet(glob.glob(str(ROOT / "data/vntrlen_bundle/*/shipped_GRCh38_v1/loci.parquet"))[0],
                       columns=["locus_id", "cov_mean_combined_units", "bp_per_unit", "cov_panel_p5_units",
                                "cov_panel_p95_units"]).rename({"cov_mean_combined_units": "baseline",
                                                                "cov_panel_p5_units": "p5", "cov_panel_p95_units": "p95"})
loci = gm.add_spread(loci)
rows = []
for dep in ["full", "20", "15", "10", "5"]:
    files = sorted((DEPTH / dep).glob("*.tsv"))
    d = pl.concat([pl.read_csv(f, separator="\t", columns=["sample_id", "locus_id", "est_units", "ci90_lo_units",
                                                            "ci90_hi_units", "tier"],
                               schema_overrides={"sample_id": pl.Utf8}) for f in files])
    d = (d.filter(pl.col("tier") != "NA").join(truth, on=["sample_id", "locus_id"])
         .join(loci, on="locus_id").filter(pl.col("p5").is_not_null() & pl.col("spread").is_not_null()))
    est, lo, hi = (d[c].to_numpy() for c in ("est_units", "ci90_lo_units", "ci90_hi_units"))
    p5, p95, y = d["p5"].to_numpy(), d["p95"].to_numpy(), d["truth"].to_numpy()
    unusual = (y < p5) | (y > p95)
    for t in TS:
        if t < 0:
            new = est
        else:
            a = np.expm1(np.log1p(np.clip(lo, 0, None)) - t); b = np.expm1(np.log1p(hi) + t)
            overlap = (a <= p95 + 0.5) & (b >= p5 - 0.5)
            new = np.where(overlap, np.clip(est, p5, p95), est)
        r = np.round(np.clip(new, 0, None))
        caught = ((y < p5) & (r < p5)) | ((y > p95) & (r > p95))
        s = gm.score(d.with_columns(new=pl.Series(new)), "new")
        catch = pl.DataFrame({"spread": d["spread"], "u": unusual, "c": caught & unusual}).group_by("spread").agg(
            n_unusual=pl.col("u").sum(), caught=pl.col("c").sum())
        catch = pl.concat([catch, pl.DataFrame({"spread": ["all"], "n_unusual": [int(unusual.sum())],
                                                "caught": [int((caught & unusual).sum())]})], how="vertical_relaxed")
        s = s.join(catch, on="spread", how="left").with_columns(depth=pl.lit(dep), t=pl.lit(t))
        rows.append(s)
    print(dep, flush=True)
res = pl.concat(rows, how="diagonal_relaxed")
res.write_csv(OUT / "explore_test.tsv", separator="\t")

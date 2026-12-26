"""Depth section of the robustness scoring again, with vntrlen's depth-aware check ON (its default since
2026-12-23).  score_robustness.py scored vntrlen at 20/15/10/5x from the first depth test
(validation/work/depth/, run 2026-12-10, before the check existed), i.e. with the check off.

Here vntrlen at the thinned depths comes from validation/work/depth_raw/<depth>/ (run_test_depth_raw.py:
same thinning, same models, check off but keeping the raw intervals), with vntrlen.depthcheck.apply and
the shipped settings (depth_check_shipped_GRCh38_v1.json) applied exactly as `vntrlen genotype` does
(setting for the tuned depth = the thinned depth, as in analyses/depth_check/step_g2_test.py).  Full
depth: unchanged (nothing is held at full depth).  danbing-tk and GangSTR: as score_robustness.py.

The original table is left as it is; this writes a separate file.

    python score_robustness_depthcheck.py   -> src/VNTR_Benchmark/figures/robustness_by_group_depthcheck.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import score_robustness as sr  # noqa: E402
from vntrlen import depthcheck  # noqa: E402

RAW = sr.V / "depth_raw"
OUT = sr.BENCH / "figures" / "robustness_by_group_depthcheck.tsv"
SETTINGS = depthcheck.load(Path("/nonexistent"), "shipped_GRCh38_v1")   # falls back to the packaged settings
LCOLS = ["locus_id", "bp_per_unit", "cov_panel_p5_units", "cov_panel_p95_units"]


def vntrlen_checked(depth: str, people: list[str]) -> pl.DataFrame:
    cols = ["sample_id", "model_locus_id", "chrom", "est_units", "ci90_lo_units", "ci90_hi_units", "tier",
            "raw_lp", "raw_lo", "raw_hi", "interval_group"]
    files = [RAW / depth / f"{s}.tsv" for s in people]
    missing = [f for f in files if not f.exists()]
    if missing:
        raise SystemExit(f"{len(missing)} depth_raw files missing at {depth}x, e.g. {missing[0]}")
    d = pl.concat([pl.read_csv(f, separator="\t", columns=cols, infer_schema_length=0) for f in files])
    d = (d.rename({"model_locus_id": "locus_id"})
         .with_columns([pl.col(c).cast(pl.Float64) for c in ("est_units", "ci90_lo_units", "ci90_hi_units",
                                                             "raw_lp", "raw_lo", "raw_hi")])
         .join(pl.read_parquet(sr.LOCI, columns=LCOLS), on="locus_id", how="left"))
    setting = next(s for s in SETTINGS["settings"] if s["label"] == depth)
    a = depthcheck.apply(d, setting)
    print(f"{depth}x: {a['held_at_usual'].mean():.4f} of calls held at the usual range", flush=True)
    return a.select("locus_id", "sample_id", vntrlen=pl.when(pl.col("tier") == "NA").then(None)
                    .otherwise(pl.col("est_units")).cast(pl.Float64))


def depth_section():
    for d, vn, db, gs, people in sr.depth_section():
        if d != "full":
            vn = vntrlen_checked(d, sorted(people))
        yield d, vn, db, gs, people


def main() -> None:
    res = []
    for cond, vn, db, gs, people in depth_section():
        r = sr.score_condition(sr.assemble(vn, db, gs, people), "depth", cond)
        res.append(r)
        print(cond, r.filter((pl.col("tool") == "vntrlen") & (pl.col("scope") == "own")
                             & pl.col("spread").is_in(["0", "1-24", "all"])).select("spread", "improvement").rows(),
              flush=True)
    out = pl.concat(res, how="diagonal_relaxed").with_columns(vntrlen_depth_check=pl.lit("on"))
    out.write_csv(OUT, separator="\t", float_precision=4)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()

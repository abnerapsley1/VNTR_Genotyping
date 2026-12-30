"""Phase 1b step 5: correct the simulated signals repeat by repeat, then let vntrlen's shipped models call again.

Signal-level only (no re-alignment).  Variants written (all from HG00514's attempt-4 signals):
  sim4            unchanged (as phase 1)
  bugfix          every read count and depth divided by the exact NEAT bug factor of the repeat and the number of
                  genome copies the simulation had there (neat_bug.py); ratios between nearby signals unchanged.
                  Nothing learned from the real reads.
  learned_SN      each signal family divided by its predicted real-vs-simulated ratio from the repeat's DNA traits
                  and the bug factor (explain.py, 'S+N'), learned on the other half of the chromosomes
  learned_SNH     the same with the usual real pattern of 7 other real people added ('S+N+H')
  swap_real       the depth and in-repeat signals replaced by the real ones (the phase 1 swap test; the best a
                  depth/in-repeat correction can reach)
Predicted exactly as `vntrlen genotype` (swap_features.predict: shipped models, depth check at the sample depth).

    python correct.py            (vntrlen env python)
-> work/simulation/compare/vntrlen/<variant>/full/HG00514.tsv
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import PKG, WORK  # noqa: E402

os.environ["VNTRLEN_HOME"] = str(WORK / "home")
sys.path.insert(0, str(PKG))
from vntrlen import store  # noqa: E402
import swap_features as swp  # noqa: E402

CMP = WORK / "compare"
SID = "HG00514"
# signal (explain.py) -> the feature columns it scales; *_norm columns are divided by the local flank depth,
# so they are scaled by (signal / flank).
SCALE = {
    "depth20": ["array_depth_d1", "array_depth_d20", "array_depth_d60", "array_reads_d1", "array_reads_d20",
                "array_reads_d60"],
    "depth0": ["array_depth_d0", "array_reads_d0"],
    "flank20": [f"flank_depth_d{t}_w{w}" for t in (0, 1, 20, 60) for w in (500, 1000, 2000, 5000)]
               + ["clip_left_count", "clip_right_count", "discordant_count", "mate_unmapped_count",
                  "n_anchored_pairs", "n_reads_fetched"],
    "inrepeat": ["irr_count"],
    "anchored": ["anchored_irr_count"],
    "partial": ["partial_repeat_count"],
    "spanning": ["n_spanning"],
}
RATIO = {  # column: (numerator signal, denominator signal)
    **{f"depth_ratio_d{t}_w{w}": ("depth0" if t == 0 else "depth20", "flank20") for t in (0, 1, 20, 60)
       for w in (500, 1000, 2000, 5000)},
    "array_depth_d20_norm": ("depth20", "flank20"), "irr_count_norm": ("inrepeat", "flank20"),
    "anchored_irr_count_norm": ("anchored", "flank20"), "n_spanning_norm": ("spanning", "flank20"),
}


def scaled(sim: pl.DataFrame, fac: pl.DataFrame) -> pl.DataFrame:
    """fac: locus_id + one column per signal = multiplicative correction (real / simulated) to apply."""
    d = sim.join(fac, on="locus_id", how="left").with_columns(
        [pl.col(k).fill_null(1.0).alias(f"__{k}") for k in SCALE])
    ex = []
    for k, cols in SCALE.items():
        for c in cols:
            if c in d.columns:
                ex.append((pl.col(c) * pl.col(f"__{k}")).alias(c))
    for c, (a, b) in RATIO.items():
        if c in d.columns:
            ex.append((pl.col(c) * pl.col(f"__{a}") / pl.col(f"__{b}")).alias(c))
    d = d.with_columns(ex)
    return d.select(sim.columns)


def write(name: str, feat: pl.DataFrame, ms, depth: float) -> None:
    out = CMP / "vntrlen" / name / "full" / f"{SID}.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    p = swp.predict(feat, ms, depth).select("locus_id", "est_units", "tier", "ci90_lo_units", "ci90_hi_units")
    p.write_csv(out, separator="\t", float_precision=4)
    print(name, "->", out, flush=True)


def main() -> None:
    ms = [s for s in store.all_sets() if s.source == "shipped"][0]
    fd = WORK / "features"
    real = pl.read_parquet(fd / "real" / f"{SID}.{ms.name}.features.parquet")
    sim = pl.read_parquet(fd / "seq4" / f"{SID}.{ms.name}.features.parquet")
    sim = sim.join(real.select("locus_id"), on="locus_id", how="semi").sort("locus_id")
    real = real.join(sim.select("locus_id"), on="locus_id", how="semi").sort("locus_id")
    depth = float(sim["nuis_depth_median"].drop_nulls().median())
    write("sim4", sim, ms, depth)
    # exact bug factor: simulated depth = intended x factor x copies/2  ->  multiply by 1 / that
    nb = pl.read_parquet(CMP / "neat_bug_factors.parquet").select(
        "locus_id", f=(pl.col("neat_factor") * pl.col("copies_simulated") / 2))
    nb = nb.with_columns(f=pl.when(pl.col("f").is_not_nan() & (pl.col("f") > 0.05)).then(1 / pl.col("f"))
                         .otherwise(1.0))   # no simulated reads there: leave unchanged
    write("bugfix", scaled(sim, nb.select("locus_id", *[pl.col("f").alias(k) for k in SCALE])), ms, depth)
    # learned corrections: predicted y = log(sim / real) centred -> multiply sim by exp(-y)
    pr = pl.read_parquet(CMP / "explain_predictions.parquet").filter(pl.col("comparison") == "sim4")
    for setname, tag in (("S+N", "learned_SN"), ("S+N+H", "learned_SNH"), ("S", "learned_S")):
        w = pr.select("locus_id", "signal", f=(-pl.col(f"pred_{setname}")).exp().fill_nan(1.0)).pivot(
            on="signal", index="locus_id", values="f")
        write(tag, scaled(sim, w), ms, depth)
    fam = [c for c in sim.columns if swp.FAMILIES["depth"](c) or swp.FAMILIES["inrepeat"](c)]
    write("swap_real", sim.with_columns([real[c] for c in fam]), ms, depth)


if __name__ == "__main__":
    main()

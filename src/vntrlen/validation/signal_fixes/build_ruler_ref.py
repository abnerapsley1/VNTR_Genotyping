"""Fix 3 reference: the 212 training people's typical read-loss-sensitive signals at the rulers.

Rulers = the repeats of vntrlen's shipped self-calibration reference (vntrlen/data/selfcal_shipped_GRCh38_v1.parquet:
~18,000 autosomal repeats where every long-read panel person has the same length).  That file holds only two
signals, so this builds a NEW reference with every signal fix 3 corrects: per ruler, median and mean over the 212
training people (their feature tables in src/VNTR_AbsoluteGenotyping/work/features/<id>.parquet, the same columns
and values as vntrlen's own extraction: checked identical for HG00741).

    python build_ruler_ref.py        (vntr_analysis env)
-> work/signal_fixes/ruler_ref.parquet  (locus_id, <signal>_med, <signal>_mean)
"""
from __future__ import annotations

import numpy as np
import polars as pl

import fixes as fx

AG = fx.ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work"


def main():
    rulers = pl.read_parquet(fx.ROOT / "src" / "vntrlen" / "vntrlen" / "data" / "selfcal_shipped_GRCh38_v1.parquet",
                             columns=["locus_id"])
    sp = pl.read_parquet(AG / "model" / "sample_split.parquet")
    train = sorted(sp.filter(pl.col("fold") == "train")["sample_id"])
    cols = fx.RULER_SIGNALS
    stack = []
    for s in train:
        t = (pl.read_parquet(AG / "features" / f"{s}.parquet", columns=["locus_id", "extraction_ok", *cols])
             .join(rulers, on="locus_id", how="semi").filter(pl.col("extraction_ok") == 1.0).drop("extraction_ok"))
        stack.append(t.with_columns(pl.col(cols).cast(pl.Float64)))
    d = pl.concat(stack)
    ref = d.group_by("locus_id").agg([pl.col(c).median().alias(f"{c}_med") for c in cols]
                                     + [pl.col(c).mean().alias(f"{c}_mean") for c in cols] + [pl.len().alias("n_people")])
    fx.SFW.mkdir(parents=True, exist_ok=True)
    ref.sort("locus_id").write_parquet(fx.RULER_REF)
    print(ref.height, "rulers;", len(train), "training people")
    print(ref.select([pl.col(f"{c}_med").median() for c in cols[:6]]))


if __name__ == "__main__":
    main()

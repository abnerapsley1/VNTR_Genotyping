"""Plan 10b-4: turn count_irr / count_multi tables into vntrlen's in-repeat-read model columns for one rule, and put
them into a feature table in place of the shipped rule's columns (same formulas as signals.py).

  irr_count, partial_repeat_count, anchored_irr_count        counts under the rule
  irr_frac, partial_repeat_frac                              / max(1, reads overlapping the repeat)
  irr_count_norm, anchored_irr_count_norm                    / flank depth (MAPQ >= 20, 2 kb), None if 0
  mc_*                                                       motif composition on reads passing the partial cut-off

Rows whose old value is missing stay missing (failed extraction; pair signals of single-end samples).
With tag "kmer" the result equals the saved columns exactly (checked by check()).
"""
from __future__ import annotations

import polars as pl

IRR_COLS = ["irr_count", "irr_frac", "irr_count_norm", "partial_repeat_count", "partial_repeat_frac",
            "anchored_irr_count", "anchored_irr_count_norm"]
MC = ["mc_n_reads_used", "mc_n_motifs_observed", "mc_entropy", "mc_frac_top_motif", "mc_frac_ref_consensus",
      "mc_divergence_from_ref", "mc_mean_unit_mismatch"]
ALL = IRR_COLS + MC
EPS = 1e-6


def columns(counts: pl.DataFrame, flank: pl.DataFrame, tag: str, mc_tag: str | None = None) -> pl.DataFrame:
    """counts: count table; flank: (locus_id, flank) -> locus_id + ALL columns under `tag`."""
    mc_tag = mc_tag or ("kmer" if tag == "kmer" else "kcovq85")
    n = pl.max_horizontal(pl.col("n_arr"), pl.lit(1))
    norm = pl.when(pl.col("flank") > EPS).then(pl.col("flank"))
    d = counts.join(flank, on="locus_id", how="left")
    return d.select(
        "locus_id",
        irr_count=pl.col(f"irr_{tag}"), irr_frac=pl.col(f"irr_{tag}") / n,
        irr_count_norm=pl.col(f"irr_{tag}") / norm,
        partial_repeat_count=pl.col(f"part_{tag}"), partial_repeat_frac=pl.col(f"part_{tag}") / n,
        anchored_irr_count=pl.col(f"anch_{tag}"), anchored_irr_count_norm=pl.col(f"anch_{tag}") / norm,
        **{m: pl.col(f"{m}_{mc_tag}") for m in MC})


def replace(feat: pl.DataFrame, new: pl.DataFrame, on=("locus_id",)) -> pl.DataFrame:
    """feat with ALL columns taken from `new` (keyed by `on`) where feat's old value is present; mc_* where the old
    irr_count is present (they are missing when no read passed the gate, so presence is decided by the new value)."""
    on = list(on)
    nn = new.select(*on, *[pl.col(c).alias(f"__n_{c}") for c in ALL])
    d = feat.join(nn, on=on, how="left")
    ok = pl.col("irr_count").is_not_null() & pl.col("__n_irr_count").is_not_null()
    exprs = []
    for c in ALL:
        dt = feat.schema[c]
        if c in MC:
            e = pl.when(ok).then(pl.col(f"__n_{c}")).otherwise(pl.col(c))
        else:
            e = pl.when(ok & pl.col(c).is_not_null()).then(pl.col(f"__n_{c}")).otherwise(pl.col(c))
        exprs.append(e.cast(dt).alias(c))
    return d.with_columns(exprs).drop([f"__n_{c}" for c in ALL])


def check(feat: pl.DataFrame, counts: pl.DataFrame) -> dict:
    """With the shipped rule the rebuilt columns must equal the saved ones: max abs difference per column."""
    fl = feat.select("locus_id", flank="flank_depth_d20_w2000")
    r = replace(feat, columns(counts, fl, "kmer"))
    j = feat.select("locus_id", *ALL).join(r.select("locus_id", *ALL), on="locus_id", suffix="_r")
    out = {}
    for c in ALL:
        a, b = j[c].cast(pl.Float64), j[f"{c}_r"].cast(pl.Float64)
        out[c] = (int((a.is_null() != b.is_null()).sum()), float((a - b).abs().max() or 0.0))
    return out

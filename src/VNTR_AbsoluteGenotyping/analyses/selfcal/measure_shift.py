"""Idea 2, step 2a: how far each sample's read signals sit from the training people's at the ruler repeats
(0 bp spread: everyone has the same length, so a difference is a measurement shift, not biology).

For non-negative signals the shift is the ratio sum(sample) / sum(training median) over the rulers in a
bin (robust to the many zeros of count signals); for signed signals (fragment-length shift) it is the
median difference.  Bins: repeat GC (array_gc), motif length (period), reference repeat length.

    python measure_shift.py  -> results/shift_overall.tsv, results/shift_by_<covariate>.tsv
"""
from pathlib import Path
import numpy as np
import polars as pl

ROOT = Path(__file__).resolve().parents[4]
HERE = Path(__file__).resolve().parent
FEAT = ROOT / "src/vntrlen/validation/work/selfcal/features"
REF = pl.read_parquet(HERE / "results/reference_medians.parquet")
REF = REF.rename({c: f"{c}_ref" for c in REF.columns if c != "locus_id"})
RUL = pl.read_parquet(HERE / "results/rulers.parquet")
SIGNED = {"spanning_tlen_shift", "spanning_len_gap", "array_depth_end_mid_ratio"}
SHOW = ["depth_ratio_d20_w2000", "depth_ratio_d0_w2000", "depth_ratio_d1_w2000", "array_depth_d20_norm",
        "irr_count_norm", "anchored_irr_count_norm", "n_spanning_norm", "partial_repeat_frac",
        "spanning_tlen_shift", "array_depth_d20", "flank_depth_d20_w2000", "mapq0_frac", "clip_count_norm",
        "discordant_count_norm", "mate_unmapped_count_norm"]


def group_of(name: str) -> str:
    if name.startswith("pi_"):
        return "interval group"
    if name.startswith("test_"):
        return "test"
    return name


def load(name: str) -> pl.DataFrame:
    f = next((FEAT / name).glob("*.features.parquet"))
    d = pl.read_parquet(f).filter(pl.col("extraction_ok") == 1.0)
    return d.with_columns(ds=pl.lit(name))


def shifts(d: pl.DataFrame, by: str | None) -> pl.DataFrame:
    j = d.join(RUL, on="locus_id").join(REF, on="locus_id")
    if by == "gc":
        j = j.with_columns(bin=(pl.col("array_gc") * 10).floor().clip(2, 7) / 10)
    elif by == "period":
        j = j.with_columns(bin=pl.col("period").cut([2.5, 6.5, 15.5, 30.5, 60.5], labels=["1-2", "3-6", "7-15", "16-30", "31-60", ">60"]))
    elif by == "length":
        j = j.with_columns(bin=(pl.col("array_end0") - pl.col("array_start0"))
                           .cut([100, 200, 400, 1000], labels=["<100", "100-199", "200-399", "400-999", ">=1000"]))
    else:
        j = j.with_columns(bin=pl.lit("all"))
    aggs = []
    for s in SHOW:
        if s not in d.columns:
            continue
        x, r = pl.col(s).cast(pl.Float64), pl.col(f"{s}_ref")
        ok = x.is_finite() & r.is_finite()
        if s in SIGNED:
            aggs.append((x - pl.col(f"{s}_med_ref")).filter(ok).median().alias(s))
        else:
            aggs.append((x.filter(ok).sum() / r.filter(ok).sum()).log().alias(s))
    return j.group_by("bin").agg([pl.len().alias("n")] + aggs).with_columns(ds=pl.lit(d["ds"][0]))


names = sorted(p.name for p in FEAT.iterdir() if any(p.glob("*.features.parquet")))
for by in (None, "gc", "period", "length"):
    out = pl.concat([shifts(load(n), by) for n in names], how="diagonal_relaxed").with_columns(
        group=pl.col("ds").map_elements(group_of, return_dtype=pl.Utf8))
    out.write_csv(HERE / f"results/shift_{by or 'overall'}.tsv", separator="\t", float_precision=4)
    if by is None:
        pl.Config.set_tbl_rows(80); pl.Config.set_tbl_cols(20); pl.Config.set_tbl_width_chars(250)
        s = out.group_by("group").agg([pl.col(c).median().round(3) for c in SHOW if c in out.columns]).sort("group")
        sd = out.filter(pl.col("group") == "interval group").select([pl.col(c).std().round(3) for c in SHOW if c in out.columns])
        tr = s.drop("group").transpose(include_header=True, header_name="signal", column_names=s["group"].to_list())
        tr = tr.with_columns(pi_sd=pl.Series(sd.row(0)))
        print(tr)

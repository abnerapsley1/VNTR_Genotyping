"""Paper metrics (src/VNTR_Benchmark/group_metrics.py) for calls from evalcore.genotype_batch.

Truth: vamos combined length.  1000 Genomes people (test, interval group): the vamos column the
research pipeline used (manifest vamos_column), as in validation/score.py; platform people
(HG002, HG005, HG00514): as validation/score_platform.py.  Baseline guess = the long-read
panel's average at the repeat (shipped loci.parquet cov_mean_combined_units), spread groups by bp.
"""
from __future__ import annotations

import polars as pl

import common as c
import group_metrics as gm


def _clean_vamos_col(col: str) -> str:      # as pipeline/model/assemble.py
    left = col.split("/")[0]
    for suf in ("_hap1", "_hap2"):
        if left.endswith(suf):
            left = left[: -len(suf)]
    return left.rstrip("_")


def _vamos_map() -> dict:
    """sample_id -> vamos sample, from the research manifest (config/samples.tsv, column 2)."""
    out = {}
    for line in (c.RESEARCH / "config" / "samples.tsv").read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) > 1 and f[1] and f[0] != "sample_id":
            out[f[0]] = _clean_vamos_col(f[1])
    return out

_T = None
_L = None


def truth() -> pl.DataFrame:
    global _T
    if _T is None:
        smap = _vamos_map()
        g = pl.scan_parquet(c.W / "ground_truth" / "gt_long.parquet").filter(pl.col("n_haps_called") == 2)
        a = (g.join(pl.LazyFrame({"sample_id": list(smap), "vamos_sample": list(smap.values())}), on="vamos_sample")
             .select("sample_id", "locus_id", truth=pl.col("combined_units").cast(pl.Float64)).collect())
        plat = set(c.PLATFORM.values()) - set(a["sample_id"].unique().to_list())
        b = (g.with_columns(sample_id=pl.col("vamos_sample").str.split("__").list.get(1)
                            .str.replace(r"_(mat|pat|h1|h2)$", ""))
             .filter(pl.col("sample_id").is_in(list(plat)))
             .select("sample_id", "locus_id", truth=pl.col("combined_units").cast(pl.Float64)).collect()
             .unique(["sample_id", "locus_id"], keep="first", maintain_order=True))
        _T = pl.concat([a, b])
    return _T


def loci() -> pl.DataFrame:
    global _L
    if _L is None:
        L = pl.read_parquet(c.SHIPPED / "loci.parquet", columns=["locus_id", "cov_mean_combined_units", "bp_per_unit"])
        _L = gm.add_spread(L.rename({"cov_mean_combined_units": "baseline"}))
    return _L


def prepare(calls: pl.DataFrame) -> pl.DataFrame:
    """Scored calls: finite estimate with truth, plus spread and baseline."""
    sid_col = "sample_id"
    d = calls.select(sid_col, "locus_id", "est_units", "ci90_lo_units", "ci90_hi_units", "tier",
                     *[x for x in ("dataset",) if x in calls.columns])
    d = d.join(truth(), on=["sample_id", "locus_id"]).filter(pl.col("est_units").is_finite())
    return d.join(loci(), on="locus_id", how="left")


def score(calls: pl.DataFrame, label: dict) -> pl.DataFrame:
    d = prepare(calls)
    s = gm.score(d, "est_units", "truth", "baseline", "ci90_lo_units", "ci90_hi_units")
    return s.with_columns(n_people=pl.lit(d["sample_id"].n_unique()), **{k: pl.lit(v) for k, v in label.items()})

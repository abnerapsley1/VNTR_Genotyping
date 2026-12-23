"""Idea 2, step 2a: the training people's typical read signals at every repeat (mean, and median as <signal>_med, over the 212
training people), and which repeats are 'rulers' (core spread 0 bp in the long-read panel: everyone
has the same length, so any difference in a sample's signals there is a measurement shift).

    python src/VNTR_AbsoluteGenotyping/analyses/selfcal/make_reference.py
-> results/reference_medians.parquet (all repeats), results/rulers.parquet
"""
from pathlib import Path
import json
import polars as pl

ROOT = Path(__file__).resolve().parents[4]
HERE = Path(__file__).resolve().parent
MT = ROOT / "src/VNTR_AbsoluteGenotyping/work/model/model_table.parquet"
CORE = ROOT / "src/VNTR_AbsoluteGenotyping/work/model/panel_core_bp.parquet"
STACK = ROOT / "src/vntrlen/validation/work/home/models/52ec291b8f70/shipped_GRCh38_v1/stack/stack.json"
feats = [f for f in json.loads(STACK.read_text())["features"]
         if not f.startswith(("cov_", "nuis_", "plc_", "transfer_", "pa_")) and f != "period"]
sch = pl.read_parquet_schema(MT)
feats = [f for f in feats if f in sch]
t = (pl.scan_parquet(MT).filter(pl.col("sample_fold") == "train")
     .select(["locus_id"] + feats).collect())
ref = t.group_by("locus_id").agg([pl.col(f).cast(pl.Float64).mean().alias(f) for f in feats]
                                 + [pl.col(f).cast(pl.Float64).median().alias(f"{f}_med") for f in feats]
                                 + [pl.len().alias("n_train")])
ref.write_parquet(HERE / "results" / "reference_medians.parquet")
core = pl.read_parquet(CORE).select("locus_id", "panel_core90_bp")
rul = core.filter(pl.col("panel_core90_bp") == 0).select("locus_id")
rul.write_parquet(HERE / "results" / "rulers.parquet")
print(f"{ref.height:,} repeats, {len(feats)} signals; {rul.height:,} ruler repeats (0 bp spread)")

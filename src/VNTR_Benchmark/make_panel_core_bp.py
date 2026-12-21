"""Repeat-variability groups in bp: the spread of combined lengths (bp) among the training people
at each repeat, P95 - P5 ("core 90%"), with prediction-interval and test people excluded.
Same definition as cov_panel_core90_units, but in bp, so groups are comparable across motif sizes.

    python src/VNTR_Benchmark/make_panel_core_bp.py  ->  VNTR_AbsoluteGenotyping/work/model/panel_core_bp.parquet
"""
import sys
import polars as pl
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "VNTR_AbsoluteGenotyping"))
from pipeline.model.assemble import _clean_vamos_col
from pipeline.paths import load_config
from pipeline.run.manifest import load_samples
cfg = load_config(None)
mdir = cfg.path("outputs.model_dir")
smap = {s["sample_id"]: _clean_vamos_col(s["vamos_column"]) for s in load_samples(cfg) if s.get("vamos_column")}
sp = pl.read_parquet(mdir / "sample_split.parquet")
held = {smap[s] for s in sp.filter(pl.col("fold") != "train")["sample_id"] if s in smap}
gt = pl.read_parquet(cfg.path("outputs.ground_truth_dir") / "gt_long.parquet",
                     columns=["locus_id", "vamos_sample", "combined_bp"])
g = gt.filter(~pl.col("vamos_sample").is_in(list(held)) & pl.col("combined_bp").is_not_null())
out = g.group_by("locus_id").agg(panel_p5_bp=pl.col("combined_bp").quantile(0.05, "nearest"),
                                 panel_p95_bp=pl.col("combined_bp").quantile(0.95, "nearest")
                                 ).with_columns(panel_core90_bp=pl.col("panel_p95_bp") - pl.col("panel_p5_bp"))
out.write_parquet(mdir / "panel_core_bp.parquet")
print(f"{len(held)} held-out people excluded; {out.height} loci")

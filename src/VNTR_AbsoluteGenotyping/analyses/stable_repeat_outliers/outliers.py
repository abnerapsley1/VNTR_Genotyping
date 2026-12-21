"""At low-variability repeats (0 and 1-24 bp spread among training people), does vntrlen get the
rare person whose length is unusual?

Usual range = the central 90% of combined lengths (units) among training people at the repeat
(P5..P95, the same quantiles that define the spread groups); at 0-spread repeats it is a single
length. A test person is 'unusual' at the repeat if their long-read truth lies outside it;
deviation = distance (bp) to the nearest edge of the range.
For each test call, with the estimate rounded to whole units as vntrlen reports it:
  exact          estimate == truth
  moved          estimate lies outside the usual range on the same side as the truth
  called_unusual estimate lies outside the usual range (for usual people: a false alarm)
  flag90         the 90% interval lies entirely outside the usual range
"""
import sys, glob
from pathlib import Path
import polars as pl
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(HERE.parents[1]))
from pipeline.paths import load_config
from pipeline.model.assemble import _clean_vamos_col
from pipeline.run.manifest import load_samples

cfg = load_config(None)
smap = {s["sample_id"]: _clean_vamos_col(s["vamos_column"]) for s in load_samples(cfg) if s.get("vamos_column")}
sp = pl.read_parquet(cfg.path("outputs.model_dir") / "sample_split.parquet")
train = [smap[s] for s in sp.filter(pl.col("fold") == "train")["sample_id"] if s in smap]
gt = pl.read_parquet(cfg.path("outputs.ground_truth_dir") / "gt_long.parquet",
                     columns=["locus_id", "vamos_sample", "combined_units", "combined_bp"])
core = pl.read_parquet(cfg.path("outputs.model_dir") / "panel_core_bp.parquet")
core = core.with_columns(group=pl.when(pl.col("panel_core90_bp") == 0).then(pl.lit("0 bp"))
                         .when(pl.col("panel_core90_bp") < 25).then(pl.lit("1-24 bp")))
stable = core.filter(pl.col("group").is_not_null()).select("locus_id", "group")

tr = gt.filter(pl.col("vamos_sample").is_in(pl.Series(train).implode()) & pl.col("combined_units").is_not_null()
               & pl.col("locus_id").is_in(stable["locus_id"].implode()))
usual = (tr.group_by("locus_id").agg(lo=pl.col("combined_units").quantile(0.05, "nearest"),
                                     hi=pl.col("combined_units").quantile(0.95, "nearest"), n_train=pl.len())
         .join(stable, on="locus_id"))
train_out = tr.join(usual, on="locus_id").with_columns(o=(pl.col("combined_units") < pl.col("lo")) | (pl.col("combined_units") > pl.col("hi")))

loci = pl.read_parquet(glob.glob(str(ROOT / "data/vntrlen_bundle/*/shipped_GRCh38_v1/loci.parquet"))[0],
                       columns=["locus_id", "bp_per_unit", "cov_mean_combined_units"]).rename({"cov_mean_combined_units": "baseline"})
pred = pl.read_parquet(ROOT / "data/vntrlen_bundle/test_predictions_package.parquet")
d = (pred.join(usual, on="locus_id").join(loci, on="locus_id", how="left")
     .filter(pl.col("est_units").is_finite() & pl.col("combined_units").is_not_null())
     .with_columns(est=pl.col("est_units").round().clip(lower_bound=0), truth=pl.col("combined_units"))
     .with_columns(dev=pl.when(pl.col("truth") > pl.col("hi")).then(pl.col("truth") - pl.col("hi"))
                   .when(pl.col("truth") < pl.col("lo")).then(pl.col("truth") - pl.col("lo")).otherwise(0),
                   side_est=pl.when(pl.col("est") > pl.col("hi")).then(1).when(pl.col("est") < pl.col("lo")).then(-1).otherwise(0))
     .with_columns(dev_bp=(pl.col("dev").abs() * pl.col("bp_per_unit")),
                   outlier=pl.col("dev") != 0,
                   exact=pl.col("est") == pl.col("truth"),
                   moved=pl.col("side_est") == pl.col("dev").sign(),
                   off=pl.col("side_est") != 0,
                   flag90=(pl.col("ci90_lo_units") > pl.col("hi")) | (pl.col("ci90_hi_units") < pl.col("lo")),
                   err=(pl.col("est") - pl.col("truth")).abs(),
                   err_guess=(pl.col("baseline").round() - pl.col("truth")).abs()))

print(f"repeats: {stable.group_by('group').len().rows()}  training outlier share: {train_out['o'].mean():.3%}")
print(f"test calls at stable repeats: {d.height:,}  people {d['sample_id'].n_unique()}  repeats {d['locus_id'].n_unique():,}")
print(f"test outlier calls: {d['outlier'].sum():,} ({d['outlier'].mean():.2%}); repeats with >=1 test outlier: "
      f"{d.filter('outlier')['locus_id'].n_unique():,}")
d = d.with_columns(size=pl.when(~pl.col("outlier")).then(pl.lit("usual"))
                   .when(pl.col("dev_bp") < 10).then(pl.lit("1-9 bp"))
                   .when(pl.col("dev_bp") < 50).then(pl.lit("10-49 bp"))
                   .when(pl.col("dev_bp") < 200).then(pl.lit("50-199 bp"))
                   .otherwise(pl.lit(">=200 bp")))
order = ["usual", "1-9 bp", "10-49 bp", "50-199 bp", ">=200 bp"]
t = (d.group_by("group", "size").agg(n=pl.len(), exact=pl.col("exact").mean(), moved_right_way=pl.col("moved").mean(),
                            called_unusual=pl.col("off").mean(), interval_flags=pl.col("flag90").mean(),
                            err_bp=(pl.col("err") * pl.col("bp_per_unit")).mean(),
                            guess_err_bp=(pl.col("err_guess") * pl.col("bp_per_unit")).mean())
     .with_columns(pl.col("size").replace_strict({k: i for i, k in enumerate(order)}).alias("_o")).sort("group", "_o").drop("_o"))
pl.Config.set_tbl_cols(20); pl.Config.set_tbl_width_chars(200); pl.Config.set_float_precision(3)
print(t)
t.write_csv(HERE / "by_deviation.tsv", separator="\t")
# direction: expansions vs contractions
print(d.filter("outlier").group_by("group", pl.col("dev") > 0).agg(n=pl.len(), moved=pl.col("moved").mean(), exact=pl.col("exact").mean()))
# are outliers concentrated in a few people?
print(d.group_by("group").agg(pl.len(), pl.col("outlier").mean(), pl.col("locus_id").filter("outlier").n_unique().alias("rep_w_outlier"), pl.col("locus_id").n_unique()))
print(d.filter("outlier").group_by("sample_id").len().describe())
d.filter("outlier").write_parquet(HERE / "test_outlier_calls.parquet")

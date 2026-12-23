"""Idea 6: the mismatch score (vntrlen.selfcal.score) for every sample with saved signals.
    python mismatch_scores.py -> results/mismatch_scores.tsv"""
import sys
from pathlib import Path
import polars as pl
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "src/vntrlen"))
from vntrlen import selfcal  # noqa: E402
FEAT = ROOT / "src/vntrlen/validation/work/selfcal/features"
s = selfcal.load(Path("/nonexistent"), "shipped_GRCh38_v1")
rows = []
for p in sorted(FEAT.iterdir()):
    fs = list(p.glob("*.features.parquet"))
    if not fs:
        continue
    feat = pl.read_parquet(fs[0])
    r = dict(dataset=p.name, score=selfcal.score(feat, s))
    for fam in selfcal.FAMILIES:
        g = selfcal.gaps(feat, s["reference"], fam)
        r[f"{fam}_overall_gap"] = g["overall"]
    rows.append(r)
t = pl.DataFrame(rows).with_columns(flagged=pl.col("score") > s["warn_score"])
t.write_csv(HERE / "results/mismatch_scores.tsv", separator="\t", float_precision=4)
pl.Config.set_tbl_rows(100)
grp = pl.when(pl.col("dataset").str.starts_with("pi_")).then(pl.lit("interval group")).when(
    pl.col("dataset").str.starts_with("test_")).then(pl.lit("test")).otherwise(pl.col("dataset"))
print(t.with_columns(g=grp).group_by("g").agg(n=pl.len(), score_max=pl.col("score").max().round(2),
      score_med=pl.col("score").median().round(2), flagged=pl.col("flagged").sum()).sort("g"))
print("warn_score", s["warn_score"])

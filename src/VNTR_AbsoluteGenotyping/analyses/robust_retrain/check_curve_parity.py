"""Check: stage-1 out-of-fold curve estimates refitted here equal the research pipeline's (plc_predictions.parquet)."""
import retrain as R, polars as pl, numpy as np
from vntrlen import curves
cv = R.fit_curves(curves.SIGNAL_SHORTLIST, jobs=10)
ref = pl.read_parquet(R.c.W/"model"/"plc_predictions.parquet", columns=["locus_id","sample_id","plc_pred","quadrant"]).filter(pl.col("quadrant")=="train")
j = ref.join(cv["oof"], on=["locus_id","sample_id"], suffix="_new")
d = (j["plc_pred"]-j["plc_pred_new"]).abs()
print("rows", j.height, "both finite", (j["plc_pred"].is_finite() & j["plc_pred_new"].is_finite()).sum(), "max diff", d.max(), "mean", d.mean(), "n>1e-6", (d>1e-6).sum())

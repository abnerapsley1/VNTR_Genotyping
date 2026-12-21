"""Prototype: per-sample self-calibration of vntrlen's ESTIMATES using stable repeats.

Idea. At 'stable' repeats (every training person had the same combined length: training P5 = P95,
0 bp spread) the answer for a new sample is almost certainly that usual length. So the sample's
estimates there show how this sample's data are off, with no truth needed. We learn that offset as a
smooth function of repeat features and remove it from every estimate in the sample.

  offset r = log(1 + estimate) - log(1 + usual length)                   at stable repeats only
  model    r ~ f(features); features from the reference/catalogue only (motif GC, flank-region GC,
           motif length, log usual/mean length, segmental duplication, reference copies)
  correct  estimate' = exp(log(1 + estimate) - f(features)) - 1, floored at 0, for every repeat

Variants: none | const (median offset) | gbm (small, heavily regularised gradient boosting).
Stable repeats are cross-fitted (2 halves by repeat) so they are never corrected with a model that
saw their own offsets. The sample's long-read truth is used ONLY to score.

This works on estimates only (the reads/signals of the platform runs were not kept); a
signal-level version is the next step.

Datasets: Test 2 platforms (HG002, HG005, HG00514), Test 1 depths (52 test people; 20/15/10/5x and
full), single-end, minimap2. Scored with src/VNTR_Benchmark/group_metrics.py (bp spread groups).

    python src/VNTR_AbsoluteGenotyping/analyses/self_calibration/estimate_level.py
-> results/estimate_level_by_group.tsv, printed summary
"""
from __future__ import annotations

import hashlib
import sys
import warnings
from pathlib import Path

import numpy as np
import polars as pl
from sklearn.ensemble import HistGradientBoostingRegressor

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "src" / "VNTR_Benchmark"))
sys.path.insert(0, str(REPO / "src" / "vntrlen" / "validation"))
import group_metrics as gm  # noqa: E402
from score_platform import calls, truth  # noqa: E402

V = REPO / "src" / "vntrlen" / "validation" / "work"
LOCI = REPO / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
FEATS = ["cov_consensus_gc", "cov_mr_all_gc", "cov_mr_cons_gc", "log_period", "log_usual", "cov_is_segdup",
         "log_ref_units"]

loci = (pl.read_parquet(LOCI, columns=["locus_id", "period", "bp_per_unit", "cov_mean_combined_units",
                                       "cov_panel_p5_units", "cov_panel_p95_units", "cov_consensus_gc",
                                       "cov_mr_all_gc", "cov_mr_cons_gc", "cov_is_segdup", "cov_ref_units_est"])
        .pipe(gm.add_spread)
        .with_columns(baseline=pl.col("cov_mean_combined_units"),
                      stable=(pl.col("panel_core90_bp") == 0) & (pl.col("cov_panel_p5_units") == pl.col("cov_panel_p95_units")),
                      usual=pl.col("cov_panel_p5_units").cast(pl.Float64),
                      log_period=pl.col("period").cast(pl.Float64).log1p(),
                      log_usual=pl.col("cov_mean_combined_units").log1p(),
                      log_ref_units=pl.col("cov_ref_units_est").cast(pl.Float64).log1p(),
                      half=pl.col("locus_id").map_elements(lambda s: hashlib.sha1(s.encode()).digest()[0] % 2,
                                                           return_dtype=pl.Int64)))


def correct(d: pl.DataFrame, how: str) -> np.ndarray:
    """Corrected estimates for one sample's calls (d joined to loci)."""
    est = d["est_units"].to_numpy()
    if how == "none":
        return est
    st = d.filter(pl.col("stable").fill_null(False) & pl.col("est_units").is_finite())
    r = np.log1p(st["est_units"].to_numpy()) - np.log1p(st["usual"].to_numpy())
    off = np.zeros(d.height)
    if how == "const":
        off[:] = np.median(r)
    else:
        X, Xs = d.select(FEATS).to_numpy().astype(float), st.select(FEATS).to_numpy().astype(float)
        halves, sh = d["half"].to_numpy(), st["half"].to_numpy()
        stable = d["stable"].fill_null(False).to_numpy().astype(bool)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            full = HistGradientBoostingRegressor(max_iter=150, learning_rate=0.05, max_leaf_nodes=8,
                                                 min_samples_leaf=300, l2_regularization=1.0, loss="absolute_error",
                                                 random_state=0).fit(Xs, r)
            off = full.predict(X)
            for h in (0, 1):            # stable repeats: model fitted on the other half only
                m = HistGradientBoostingRegressor(max_iter=150, learning_rate=0.05, max_leaf_nodes=8,
                                                  min_samples_leaf=300, l2_regularization=1.0,
                                                  loss="absolute_error", random_state=0).fit(Xs[sh != h], r[sh != h])
                rows = stable & (halves == h)
                off[rows] = m.predict(X[rows])
    return np.clip(np.expm1(np.log1p(np.clip(est, 0, None)) - off), 0, None)


def datasets():
    for k in ["A0", "A1", "A2", "A3", "C0", "C1", "C2", "C3", "D", "E", "F", "G"]:
        yield "platform", k, [V / "platform" / f"{k}.tsv"]
    yield "single-end", "HG00099 single-end", [V / "singleend" / "HG00099.tsv"]
    for p in ("HG00099", "HG02011"):
        yield "aligner", f"{p} minimap2", [V / "aligners" / "minimap2" / f"{p}.tsv"]
    for dep in ("full", "20", "15", "10", "5"):
        yield "depth", f"{dep}x" if dep != "full" else "full depth", sorted((V / "depth" / dep).glob("*.tsv"))


rows = []
for section, name, files in datasets():
    parts = [calls(f) for f in files if f.exists()]
    if not parts:
        print("missing", name)
        continue
    c = pl.concat(parts)
    t = truth(set(c["sample_id"].unique().to_list()))
    for how in ("none", "const", "gbm"):
        out = []
        for _, g in c.group_by("sample_id"):          # calibration is per sample
            g = g.join(loci, on="locus_id", how="inner").filter(pl.col("est_units").is_finite())
            out.append(g.with_columns(est_cal=pl.Series(correct(g, how))))
        d = pl.concat(out).join(t, on=["sample_id", "locus_id"], how="inner")
        sc = gm.score(d, "est_cal", truth="truth", base="baseline")
        rows.append(sc.with_columns(section=pl.lit(section), dataset=pl.lit(name), method=pl.lit(how),
                                    n_people=pl.lit(d["sample_id"].n_unique())))
    print(f"{name:22s} done")

res = pl.concat(rows, how="diagonal_relaxed").select("section", "dataset", "method", "n_people", pl.exclude(
    "section", "dataset", "method", "n_people"))
(HERE / "results").mkdir(exist_ok=True)
res.write_csv(HERE / "results" / "estimate_level_by_group.tsv", separator="\t", float_precision=4)
wide = (res.select("dataset", "method", "spread", "improvement")
        .pivot(on="spread", index=["dataset", "method"], values="improvement"))
with pl.Config(tbl_rows=200, tbl_cols=12, tbl_width_chars=200, float_precision=2):
    print(wide.select("dataset", "method", *[s for s in gm.LABELS + ["all"] if s in wide.columns]))

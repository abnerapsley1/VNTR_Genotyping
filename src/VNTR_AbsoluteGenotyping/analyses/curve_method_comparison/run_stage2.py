"""Stage 2 of the method comparison (PLAN.md): the global model retrained on each candidate's
stage-1 estimates, scored end to end on the test people.

    python run_stage1.py oof --methods ridge_iso rf ...      # first: stage-1 inputs
    python run_stage2.py fit ridge_iso rf ...                # global model per method
    python run_stage2.py score                               # -> results/stage2_metrics.tsv (+ by spread)

Each method gets its own folder (work_stage2/<method>/) holding links to the pipeline's
model_table and transfer predictions plus its own plc_predictions.parquet, and a copy of the
pipeline config pointing there; pipeline/model/global_residual.py then runs unchanged.
plc_resid_sd (a stage-2 input: how well the repeat's stage-1 model fits) is, for every method
including ridge_iso, the SD of the repeat's out-of-fold residuals on training people, so all
methods are treated alike. The production pipeline's own results (work/model/predictions.parquet,
in-sample residual SD) are scored too, as `production`.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]                                 # src/VNTR_AbsoluteGenotyping
REPO = ROOT.parents[1]
sys.path.insert(0, str(ROOT))
RES, FIG, W2 = HERE / "results", HERE / "figures", HERE / "work_stage2"
MDIR = ROOT / "work" / "model"
sys.path.insert(0, str(HERE))
from evaluate_stage1 import EDGES, LABELS, LOCI, within_locus_r  # noqa: E402


def fit(methods: list[str]) -> None:
    from pipeline.model import global_residual
    from pipeline.paths import load_config
    base_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    truth = pl.read_parquet(MDIR / "model_table.parquet", columns=["locus_id", "sample_id", "sample_fold",
                                                                    "combined_units"])
    for m in methods:
        t0 = time.time()
        d = W2 / m
        d.mkdir(parents=True, exist_ok=True)
        for f in ("model_table.parquet", "transfer_predictions.parquet"):
            link = d / f
            if not link.exists():
                link.symlink_to(MDIR / f)
        oof = pl.read_parquet(RES / f"stage1_oof_{m}.parquet")
        rsd = (oof.join(truth, on=["locus_id", "sample_id"])
               .filter(pl.col("sample_fold") == "train")
               .group_by("locus_id").agg(plc_resid_sd=(pl.col("plc_pred") - pl.col("combined_units")).std()))
        oof.join(rsd, on="locus_id", how="left").write_parquet(d / "plc_predictions.parquet")
        cfg = dict(base_cfg)
        cfg["outputs"] = dict(base_cfg["outputs"], model_dir=str(d.relative_to(REPO)))
        (d / "config.yaml").write_text(yaml.safe_dump(cfg))
        print(f"[{m}] global model ...", flush=True)
        global_residual.build(load_config(str(d / "config.yaml")))
        print(f"[{m}] done ({time.time() - t0:.0f}s)", flush=True)


def _metrics(d: pl.DataFrame) -> dict:
    err = (d["y_pred"] - d["combined_units"]).abs()
    cover = (d["combined_units"] >= d["y_lo"]) & (d["combined_units"] <= d["y_hi"])
    r = within_locus_r(d.rename({"y_pred": "est"}).rename({"combined_units": "truth"}), "est")
    return dict(n_calls=d.height, mean_abs_err=err.mean(), median_abs_err=err.median(),
                within_1=(err <= 1).mean(), within_locus_r=r, coverage90=cover.mean(),
                ci90_width=(d["y_hi"] - d["y_lo"]).mean(), pass_rate=(d["tier"] == "PASS").mean())


def score() -> None:
    loci = pl.read_parquet(LOCI, columns=["locus_id", "cov_panel_core90_units"]).with_columns(
        spread=pl.col("cov_panel_core90_units").cut(EDGES, labels=LABELS, left_closed=True).cast(pl.Utf8))
    runs = {"production": MDIR / "predictions.parquet"}
    runs.update({p.name: p / "predictions.parquet" for p in sorted(W2.iterdir())
                 if (p / "predictions.parquet").exists()})
    cols = ["locus_id", "sample_id", "sample_fold", "path", "combined_units", "y_pred", "y_lo", "y_hi", "tier"]
    data = {k: pl.read_parquet(f, columns=cols).filter((pl.col("path") == "known") & (pl.col("sample_fold") == "test")
                                                      & pl.col("y_pred").is_finite() & pl.col("combined_units").is_finite())
            for k, f in runs.items()}
    common = None                                        # same calls for every method
    for d in data.values():
        keys = d.select("locus_id", "sample_id")
        common = keys if common is None else common.join(keys, on=["locus_id", "sample_id"])
    rows, rows_s = [], []
    for k, d in data.items():
        d = d.join(common, on=["locus_id", "sample_id"]).join(loci.select("locus_id", "spread"), on="locus_id",
                                                              how="left")
        rows.append(dict(method=k, **_metrics(d)))
        for g in LABELS:
            sub = d.filter(pl.col("spread") == g)
            if sub.height:
                rows_s.append(dict(method=k, spread=g, **_metrics(sub)))
    tab, tab_s = pl.DataFrame(rows), pl.DataFrame(rows_s)
    tab.write_csv(RES / "stage2_metrics.tsv", separator="\t", float_precision=4)
    tab_s.write_csv(RES / "stage2_by_spread.tsv", separator="\t", float_precision=4)
    pl.Config.set_tbl_rows(100)
    pl.Config.set_tbl_width_chars(200)
    pl.Config.set_tbl_cols(20)
    print(tab.with_columns(pl.col(pl.Float64).round(3)))
    print(tab_s.pivot(on="method", index="spread", values="mean_abs_err").with_columns(pl.col(pl.Float64).round(3)))
    print(tab_s.pivot(on="method", index="spread", values="coverage90").with_columns(pl.col(pl.Float64).round(3)))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["fit", "score"])
    ap.add_argument("methods", nargs="*")
    a = ap.parse_args()
    fit(a.methods) if a.mode == "fit" else score()


if __name__ == "__main__":
    main()

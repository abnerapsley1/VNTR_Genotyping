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
from evaluate_stage1 import EDGES, LABELS, LOCI, N_BOOT, within_locus_r  # noqa: E402
from scipy.stats import wilcoxon  # noqa: E402

BASE = "ridge_iso"            # the current method, retrained the same way as the others
OUTLIER_LOCUS = "chr9:94312723-94313525"   # REPORT.md: one call that dominates the pooled r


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


def _package_interval(d: pl.DataFrame) -> pl.DataFrame:
    """The research pipeline's stored intervals can cross (lower bound above upper) where the
    calibration shift narrows a very narrow interval; vntrlen's stack.interval widens each interval to
    contain the rounded estimate.  The same rule is applied here to every method alike."""
    pt = pl.col("y_pred").round(0)
    return d.with_columns(y_lo=pl.min_horizontal("y_lo", pt), y_hi=pl.max_horizontal("y_hi", pt))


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
    for k, d in data.items():
        print(f"{k}: {(d['y_lo'] > d['y_hi']).sum():,} of {d.height:,} stored intervals crossed")
    data = {k: _package_interval(d) for k, d in data.items()}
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
    paired(data, common)
    figure(tab_s)
    tab.write_csv(RES / "stage2_metrics.tsv", separator="\t", float_precision=4)
    tab_s.write_csv(RES / "stage2_by_spread.tsv", separator="\t", float_precision=4)
    pl.Config.set_tbl_rows(100)
    pl.Config.set_tbl_width_chars(200)
    pl.Config.set_tbl_cols(20)
    print(tab.with_columns(pl.col(pl.Float64).round(3)))
    print(tab_s.pivot(on="method", index="spread", values="mean_abs_err").with_columns(pl.col(pl.Float64).round(3)))
    print(tab_s.pivot(on="method", index="spread", values="coverage90").with_columns(pl.col(pl.Float64).round(3)))


def paired(data: dict, common: pl.DataFrame) -> None:
    """Per-person difference in mean absolute error against BASE (negative = better), with a
    bootstrap CI over people, a Wilcoxon signed-rank test, and the pooled r with and without the
    one repeat whose single extreme call dominates it."""
    err = None
    for k, d in data.items():
        e = d.join(common, on=["locus_id", "sample_id"]).select(
            "locus_id", "sample_id", (pl.col("y_pred") - pl.col("combined_units")).abs().alias(k))
        err = e if err is None else err.join(e, on=["locus_id", "sample_id"])
    per = err.group_by("sample_id").agg(pl.exclude("locus_id").mean()).sort("sample_id")
    per_locus = err.group_by("locus_id").agg(pl.exclude("sample_id").mean())
    rng = np.random.default_rng(0)
    rows = []
    for k, d in data.items():
        d = d.join(common, on=["locus_id", "sample_id"]).rename({"y_pred": "est", "combined_units": "truth"})
        row = dict(method=k, within_locus_r=within_locus_r(d, "est"),
                   within_locus_r_without_outlier=within_locus_r(
                       d.filter(pl.col("locus_id") != OUTLIER_LOCUS), "est"))
        if k != BASE:
            diff = (per[k] - per[BASE]).to_numpy()
            boot = [diff[rng.integers(0, diff.size, diff.size)].mean() for _ in range(N_BOOT)]
            lo, hi = np.percentile(boot, [2.5, 97.5])
            dl = per_locus[k] - per_locus[BASE]
            row.update(n_people=diff.size, mean_err_diff=diff.mean(), ci95_lo=lo, ci95_hi=hi,
                       people_better=(diff < 0).mean(), wilcoxon_p=wilcoxon(diff).pvalue,
                       repeats_better=(dl < 0).mean(), repeats_worse=(dl > 0).mean())
        rows.append(row)
    tab = pl.DataFrame(rows)
    tab.write_csv(RES / "stage2_paired.tsv", separator="\t", float_precision=6)
    print(tab.with_columns(pl.col(pl.Float64).round(4)))


def figure(tab_s: pl.DataFrame) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    FIG.mkdir(exist_ok=True)
    base = tab_s.filter(pl.col("method") == BASE).select("spread", b="mean_abs_err")
    fig, ax = plt.subplots(figsize=(6, 4))
    x = np.arange(len(LABELS))
    for m in tab_s["method"].unique(maintain_order=True):
        r = tab_s.filter(pl.col("method") == m).join(base, on="spread").with_columns(
            rel=pl.col("mean_abs_err") / pl.col("b"))
        vals = [r.filter(pl.col("spread") == g)["rel"].item() if g in r["spread"].to_list() else np.nan
                for g in LABELS]
        ax.plot(x, vals, marker="o", lw=2.5 if m == BASE else 1.2, label=m,
                color="black" if m == BASE else None, ls="--" if m == "production" else "-")
    ax.set_xticks(x, LABELS)
    ax.set_xlabel("spread of lengths among training people (units)")
    ax.set_ylabel(f"mean absolute error relative to {BASE}")
    ax.set_title("end to end (stage 1 + global model), test people")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "stage2_error_by_spread.png", dpi=200)
    print(f"wrote {FIG / 'stage2_error_by_spread.png'}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["fit", "score"])
    ap.add_argument("methods", nargs="*")
    a = ap.parse_args()
    fit(a.methods) if a.mode == "fit" else score()


if __name__ == "__main__":
    main()

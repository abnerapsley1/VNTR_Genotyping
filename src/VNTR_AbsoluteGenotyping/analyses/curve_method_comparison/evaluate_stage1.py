"""Score stage 1 of the method comparison (PLAN.md) from results/stage1_predictions.parquet.

    python evaluate_stage1.py
-> results/stage1_metrics.tsv     method x people (val/test): accuracy over all repeats
   results/stage1_by_spread.tsv   the same by repeat variability
   results/stage1_paired.tsv      each method vs ridge_iso, per person (test and val)
   figures/stage1_error_by_spread.png

All methods are scored on the same rows: repeats x people where every method gave an estimate.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
RES, FIG = HERE / "results", HERE / "figures"
sys.path.insert(0, str(HERE))
from run_stage1 import METHODS  # noqa: E402

LOCI = next((HERE.parents[2] / "vntrlen" / "validation" / "work" / "home" / "models").glob(
    "*/shipped_GRCh38_v1/loci.parquet"))
EDGES, LABELS = [1, 2, 5, 20, 100], ["0", "1", "2-4", "5-19", "20-99", ">=100"]
BASE = "ridge_iso"
N_BOOT = 2000


def within_locus_r(d: pl.DataFrame, m: str) -> float:
    d = d.filter(pl.len().over("locus_id") >= 5).with_columns(
        e=pl.col(m) - pl.col(m).mean().over("locus_id"), t=pl.col("truth") - pl.col("truth").mean().over("locus_id"))
    e, t = d["e"].to_numpy(), d["t"].to_numpy()
    den = np.sqrt((e * e).sum() * (t * t).sum())
    return float((e * t).sum() / den) if den > 0 else float("nan")


def metrics(d: pl.DataFrame, m: str) -> dict:
    err = (d[m] - d["truth"]).abs()
    return dict(n_calls=d.height, mean_abs_err=err.mean(), median_abs_err=err.median(),
                within_1=(err <= 1).mean(), within_locus_r=within_locus_r(d, m))


def main() -> None:
    p = pl.read_parquet(RES / "stage1_predictions.parquet")
    methods = [m for m in METHODS if m in p.columns]
    n0 = p.height
    p = p.filter(pl.all_horizontal([pl.col(m).is_finite() for m in methods]))
    print(f"{p.height:,} of {n0:,} calls have an estimate from every method")
    loci = pl.read_parquet(LOCI, columns=["locus_id", "cov_panel_core90_units"]).with_columns(
        spread=pl.col("cov_panel_core90_units").cut(EDGES, labels=LABELS, left_closed=True).cast(pl.Utf8))
    p = p.join(loci.select("locus_id", "spread"), on="locus_id", how="left")

    rows, rows_s, rows_p = [], [], []
    for fold in ("val", "test"):
        d = p.filter(pl.col("sample_fold") == fold)
        err = {m: (d[m] - d["truth"]).abs() for m in methods}
        d = d.with_columns([err[m].alias(f"e_{m}") for m in methods])
        per = d.group_by("sample_id").agg([pl.col(f"e_{m}").mean() for m in methods]).sort("sample_id")
        per_locus = d.group_by("locus_id").agg([pl.col(f"e_{m}").mean() for m in methods])
        rng = np.random.default_rng(0)
        for m in methods:
            rows.append(dict(people=fold, method=m, **metrics(d, m)))
            for g in LABELS:
                sub = d.filter(pl.col("spread") == g)
                if sub.height:
                    rows_s.append(dict(people=fold, method=m, spread=g, **metrics(sub, m)))
            if m == BASE:
                continue
            diff = (per[f"e_{m}"] - per[f"e_{BASE}"]).to_numpy()          # per-person, negative = better
            boot = [diff[rng.integers(0, diff.size, diff.size)].mean() for _ in range(N_BOOT)]
            lo, hi = np.percentile(boot, [2.5, 97.5])
            pv = wilcoxon(diff).pvalue if np.any(diff != 0) else 1.0
            dl = per_locus[f"e_{m}"] - per_locus[f"e_{BASE}"]
            rows_p.append(dict(people=fold, method=m, n_people=diff.size,
                               mean_err_diff=diff.mean(), ci95_lo=lo, ci95_hi=hi,
                               people_better=(diff < 0).mean(), wilcoxon_p=pv,
                               repeats_better=(dl < 0).mean(), repeats_worse=(dl > 0).mean()))
    RES.mkdir(exist_ok=True)
    tab = pl.DataFrame(rows)
    tab.write_csv(RES / "stage1_metrics.tsv", separator="\t", float_precision=4)
    tab_s = pl.DataFrame(rows_s)
    tab_s.write_csv(RES / "stage1_by_spread.tsv", separator="\t", float_precision=4)
    tab_p = pl.DataFrame(rows_p)
    tab_p.write_csv(RES / "stage1_paired.tsv", separator="\t", float_precision=6)
    pl.Config.set_tbl_rows(100)
    pl.Config.set_tbl_width_chars(200)
    pl.Config.set_tbl_cols(20)
    print(tab.with_columns(pl.col(pl.Float64).round(3)))
    print(tab_p.with_columns(pl.col(pl.Float64).round(4)))
    print(tab_s.filter(pl.col("people") == "val").pivot(on="method", index="spread", values="mean_abs_err")
          .with_columns(pl.col(pl.Float64).round(3)))
    figure(tab_s, methods)


def figure(tab_s: pl.DataFrame, methods: list[str]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    FIG.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, fold in zip(axes, ("val", "test")):
        d = tab_s.filter(pl.col("people") == fold)
        base = d.filter(pl.col("method") == BASE).select("spread", b="mean_abs_err")
        x = np.arange(len(LABELS))
        for m in methods:
            if m == "mean":
                continue
            r = d.filter(pl.col("method") == m).join(base, on="spread")
            r = r.with_columns(rel=pl.col("mean_abs_err") / pl.col("b"))
            vals = [r.filter(pl.col("spread") == g)["rel"].item() if g in r["spread"].to_list() else np.nan
                    for g in LABELS]
            ax.plot(x, vals, marker="o", lw=2.5 if m == BASE else 1.2, label=m, color="black" if m == BASE else None)
        ax.set_xticks(x, LABELS)
        ax.set_xlabel("spread of lengths among training people (units)")
        ax.set_title(f"{'validation' if fold == 'val' else 'test'} people")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel(f"mean absolute error relative to {BASE}")
    axes[1].legend(fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / "stage1_error_by_spread.png", dpi=200)
    print(f"wrote {FIG / 'stage1_error_by_spread.png'}")


if __name__ == "__main__":
    main()

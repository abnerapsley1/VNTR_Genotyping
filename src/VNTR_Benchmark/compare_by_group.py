"""vntrlen vs danbing-tk vs GangSTR on the 52 test people, with the paper's metrics
(group_metrics.py): per repeat-variability group, estimates rounded to whole repeat units.

  vntrlen     the shipped package's estimates and 90% intervals on the test people
              (data/vntrlen_bundle/test_predictions_package.parquet)
  danbing-tk  combined length in bp from its per-repeat length model (fit_danbing_length.py)
  GangSTR     combined length in bp (compare_tools.py: 2 x reference span + allele changes)

danbing-tk and GangSTR lengths are converted to repeat units with the repeat's bp-per-unit from
the shipped bundle (training people's mean bp / mean units), the same conversion for both.
Baseline = training people's mean length at the repeat (bundle cov_mean_combined_units).

Scopes:
  common     calls every tool made (like-for-like; the main comparison)
  own        each tool on all of its own calls, with its call rate (share of the test calls
             with long-read truth that it called)

Writes work/compare/by_group.tsv (copy: figures/compare_by_group.tsv) and figures/compare_by_group.{png,pdf}.

    python src/VNTR_Benchmark/compare_tools.py      # builds work/compare/calls.parquet
    python src/VNTR_Benchmark/compare_by_group.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from group_metrics import LABELS, PRETTY, add_spread, score  # noqa: E402

OUT = HERE / "work" / "compare"
BUNDLE = ROOT / "data" / "vntrlen_bundle"
LOCI = BUNDLE / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
TOOLS = {"vntrlen": "vntrlen", "danbing": "danbing-tk", "gangstr": "GangSTR"}
COLORS = {"vntrlen": "#257de0", "danbing": "#f47230", "gangstr": "#00b894"}


def load() -> pl.DataFrame:
    pkg = pl.read_parquet(BUNDLE / "test_predictions_package.parquet").filter(pl.col("combined_units").is_not_null())
    calls = pl.read_parquet(OUT / "calls.parquet", columns=["locus_id", "sample_id", "gangstr_bp", "danbing_bp"])
    loci = pl.read_parquet(LOCI, columns=["locus_id", "bp_per_unit", "cov_mean_combined_units",
                                          "cov_panel_core90_units"])
    d = (pkg.join(calls, on=["locus_id", "sample_id"], how="left").join(loci, on="locus_id", how="left")
         .with_columns(truth=pl.col("combined_units").cast(pl.Float64), baseline=pl.col("cov_mean_combined_units"),
                       vntrlen=pl.col("est_units"),
                       # vntrlen's interval ends are whole units already
                       lo=pl.col("ci90_lo_units"), hi=pl.col("ci90_hi_units"),
                       danbing=pl.col("danbing_bp") / pl.col("bp_per_unit"),
                       gangstr=pl.col("gangstr_bp") / pl.col("bp_per_unit")))
    return add_spread(d)


def main() -> None:
    d = load()
    print(f"{d.height:,} test calls with long-read truth; {d['sample_id'].n_unique()} people; "
          f"{d['locus_id'].n_unique():,} repeats")
    out = []
    common = d.filter(pl.all_horizontal([pl.col(t).is_finite() for t in TOOLS]))
    print(f"common calls: {common.height:,} at {common['locus_id'].n_unique():,} repeats")
    for t in TOOLS:
        kw = dict(lo="lo", hi="hi") if t == "vntrlen" else {}
        out.append(score(common, t, **kw).with_columns(scope=pl.lit("common"), tool=pl.lit(t)))
        own = score(d, t, **kw)
        rate = (d.group_by("spread").agg(call_rate=pl.col(t).is_finite().fill_null(False).mean())
                .vstack(d.select(spread=pl.lit("all"), call_rate=pl.col(t).is_finite().fill_null(False).mean())))
        out.append(own.join(rate, on="spread").with_columns(scope=pl.lit("own"), tool=pl.lit(t)))
    res = pl.concat(out, how="diagonal_relaxed").select("scope", "tool", pl.exclude("scope", "tool"))
    res.write_csv(OUT / "by_group.tsv", separator="\t", float_precision=4)
    (HERE / "figures").mkdir(exist_ok=True)
    res.write_csv(HERE / "figures" / "compare_by_group.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=100, tbl_cols=20, tbl_width_chars=250, float_precision=3):
        print(res.drop("n_repeats_r"))
    figure(res.filter(pl.col("scope") == "common"), common.height)


def figure(res: pl.DataFrame, n_common: int) -> None:
    INK, INK2 = "#191919", "#666666"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": "#bdbdbd",
                         "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK,
                         "ytick.color": INK2})
    panels = [("improvement", "Improvement over guessing the average", (-1.0, 1.0)),
              ("repeat_r", "Ranking of people within a repeat (r)", (0, 1.0)),
              ("rel_err", "Relative error (|error| ÷ true length)", None)]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.1),
                             gridspec_kw=dict(left=0.05, right=0.99, top=0.80, bottom=0.2, wspace=0.22))
    x = np.arange(len(LABELS))
    w = 0.26
    for ax, (metric, title, ylim), letter in zip(axes, panels, "ABC"):
        for k, t in enumerate(TOOLS):
            v = [res.filter((pl.col("tool") == t) & (pl.col("spread") == s))[metric].item() for s in LABELS]
            vb = [max(u, ylim[0]) if ylim else u for u in v]
            ax.bar(x + (k - 1) * w, vb, width=w - 0.03, color=COLORS[t], label=TOOLS[t])
            if metric == "improvement":   # bars cut at the axis floor: print the true value
                for xi, u in zip(x + (k - 1) * w, v):
                    if u < ylim[0]:
                        ax.text(xi, ylim[0] + 0.03, f"{u:.0f}" if u < -9.5 else f"{u:.1f}", rotation=90,
                                ha="center", va="bottom", fontsize=6.5, color="white" if t != "gangstr" else INK)
        ax.axhline(0, color="#9a9a9a", lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels([PRETTY[s] for s in LABELS])
        ax.set_xlabel("spread of lengths among training people (units)")
        if ylim:
            ax.set_ylim(*ylim)
        if metric == "rel_err":
            ax.set_yscale("symlog", linthresh=0.01)
            ax.set_yticks([0, 0.01, 0.1, 1, 10])
            ax.set_yticklabels(["0", "1%", "10%", "100%", "1,000%"])
        ax.grid(axis="y", color="#ececec", lw=0.8)
        ax.set_axisbelow(True)
        ax.text(0.0, 1.04, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom")
        ax.text(0.06, 1.045, title, transform=ax.transAxes, fontsize=9.5, va="bottom", color=INK)
    axes[2].text(0.02, 0.97, "lower is better", transform=axes[2].transAxes, ha="left", va="top",
                 fontsize=7.5, color=INK2)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=3, frameon=False,
               bbox_to_anchor=(0.5, 0.995), fontsize=9)
    fig.text(0.5, 0.015, f"52 test people; {n_common:,} calls made by all three tools; estimates rounded "
             "to whole repeat units", ha="center", fontsize=8, color=INK2)
    (HERE / "figures").mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(HERE / "figures" / f"compare_by_group.{ext}", dpi=300, facecolor="white")


if __name__ == "__main__":
    main()

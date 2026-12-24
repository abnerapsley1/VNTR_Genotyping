"""Collect per-set scores (<WORK>/scores/<set>/<eval>.tsv) into small comparison tables in results/.

    python summarize.py --evals design [test held] --sets shipped R0 drop_frag ...   [--md]
-> results/scores_<eval>.tsv (long: set, condition, spread, metrics) and, with --md, markdown tables
   of improvement / mean bp error / repeat_r (rows: condition x spread, columns: sets).
"""
from __future__ import annotations

import argparse

import polars as pl

import common as c
from evaluate import SCORES

SPREADS = ["0", "1-24", "25-99", "100-299", "300-999", ">=1000", "all"]
METRICS = ["improvement", "mean_abs_err", "mean_abs_err_bp", "repeat_r", "coverage90", "pass_rate"]


def load(evals: list[str], sets: list[str]) -> pl.DataFrame:
    parts = []
    for s in sets:
        for e in evals:
            f = SCORES / s / f"{e}.tsv"
            if f.exists():
                parts.append(pl.read_csv(f, separator="\t", schema_overrides={"spread": pl.Utf8}))
    return pl.concat(parts, how="diagonal_relaxed")


def platform_pool(d: pl.DataFrame, ids: list[str], label: str) -> pl.DataFrame:
    """Mean over platform datasets (each one person) of each metric, per set and spread."""
    sub = d.filter(pl.col("condition").is_in(ids))
    if sub.height == 0:
        return sub
    return (sub.group_by("model_set", "eval_set", "spread")
            .agg([pl.col(m).mean() for m in METRICS if m in sub.columns])
            .with_columns(condition=pl.lit(label)))


def wide(d: pl.DataFrame, metric: str, sets: list[str]) -> pl.DataFrame:
    w = d.pivot(on="model_set", index=["condition", "spread"], values=metric)
    order = {s: i for i, s in enumerate(SPREADS)}
    w = w.with_columns(_o=pl.col("spread").replace_strict(order, default=99)).sort("condition", "_o").drop("_o")
    return w.select(["condition", "spread"] + [s for s in sets if s in w.columns])


def md(w: pl.DataFrame, digits: int = 3) -> str:
    cols = w.columns
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in w.iter_rows():
        lines.append("| " + " | ".join(f"{v:.{digits}f}" if isinstance(v, float) else str(v) for v in r) + " |")
    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--evals", nargs="+", default=["design"])
    ap.add_argument("--sets", nargs="+", required=True)
    ap.add_argument("--metrics", nargs="+", default=["improvement", "mean_abs_err_bp", "repeat_r"])
    ap.add_argument("--spreads", nargs="+", default=SPREADS)
    ap.add_argument("--conditions", nargs="+")
    ap.add_argument("--md", action="store_true")
    ap.add_argument("--tag", default=None)
    a = ap.parse_args()
    d = load(a.evals, a.sets)
    extra = []
    if "design" in a.evals:
        extra.append(platform_pool(d, c.DESIGN_PLATFORMS, "platforms A0-A3,G (mean)"))
    if "held" in a.evals:
        extra.append(platform_pool(d, c.HELD_PLATFORMS, "platforms C0-C3,D,E,F (mean)"))
    d = pl.concat([d] + [e for e in extra if e.height], how="diagonal_relaxed")
    tag = a.tag or "_".join(a.evals)
    d.write_csv(c.RESULTS / f"scores_{tag}.tsv", separator="\t", float_precision=4)
    d = d.filter(pl.col("spread").is_in(a.spreads))
    if a.conditions:
        d = d.filter(pl.col("condition").is_in(a.conditions))
    pl.Config.set_tbl_rows(500)
    pl.Config.set_tbl_cols(30)
    pl.Config.set_tbl_width_chars(250)
    for m in a.metrics:
        w = wide(d, m, a.sets)
        print(f"\n### {m}\n")
        print(md(w, 1 if m == "mean_abs_err_bp" else 3) if a.md else w.with_columns(pl.col(pl.Float64).round(3)))


if __name__ == "__main__":
    main()

"""Score validation calls against long-read truth (vamos combined length, test people).

Reads every <condition>/<sample>.tsv under a test's work folder (vntrlen genotypes.tsv
columns), joins the truth, and reports per condition, overall and by how variable the
repeat is between people (core spread: middle-90% range of the training panel, units):

  n_people, n_calls   scored calls (calls with truth and a finite estimate)
  mean_abs_err        mean |estimate - truth|, units
  within_1            share of calls within 1 unit of the truth
  coverage90          share of calls whose 90% interval contains the truth
  ci90_width          mean interval width, units
  within_locus_r      tracks person-to-person differences: correlation of estimate and truth
                      after removing each repeat's mean (repeats with >= 5 people)
  pass_rate           share of calls with tier PASS;  pass_mean_abs_err: their error

"reference" is the shipped bundle's own test scoring (package models on the research
pipeline's full-depth features), for comparison with the package's full-depth run.

    python src/vntrlen/validation/score.py depth [--conditions full 20 15 10 5]
-> validation/work/<test>/scores.tsv (+ printed table)
"""
from __future__ import annotations

import argparse
import glob
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WORK = HERE / "work"
BUNDLE_PRED = ROOT / "data" / "vntrlen_bundle" / "test_predictions_package.parquet"
EDGES, LABELS = [1, 2, 5, 20, 100], ["0", "1", "2-4", "5-19", "20-99", ">=100"]


def truth_and_loci() -> tuple[pl.DataFrame, pl.DataFrame]:
    ref = pl.read_parquet(BUNDLE_PRED)
    loci = pl.read_parquet(glob.glob(str(WORK / "home" / "models" / "*" / "shipped_GRCh38_v1" / "loci.parquet"))[0],
                           columns=["locus_id", "cov_panel_core90_units"])
    loci = loci.with_columns(spread=pl.col("cov_panel_core90_units").cut(EDGES, labels=LABELS, left_closed=True)
                             .cast(pl.Utf8))
    return ref, loci


def within_locus_r(df: pl.DataFrame) -> float:
    d = df.filter(pl.len().over("locus_id") >= 5).with_columns(
        e=pl.col("est_units") - pl.col("est_units").mean().over("locus_id"),
        t=pl.col("truth") - pl.col("truth").mean().over("locus_id"))
    e, t = d["e"].to_numpy(), d["t"].to_numpy()
    den = np.sqrt((e * e).sum() * (t * t).sum())
    return float((e * t).sum() / den) if den > 0 else float("nan")


def metrics(df: pl.DataFrame) -> dict:
    err = (df["est_units"] - df["truth"]).abs()
    cover = ((df["truth"] >= df["ci90_lo_units"]) & (df["truth"] <= df["ci90_hi_units"]))
    p = df.filter(pl.col("tier") == "PASS")
    return dict(n_people=df["sample_id"].n_unique(), n_calls=df.height, mean_abs_err=err.mean(),
                within_1=(err <= 1).mean(), coverage90=cover.mean(),
                ci90_width=(df["ci90_hi_units"] - df["ci90_lo_units"]).mean(), within_locus_r=within_locus_r(df),
                pass_rate=p.height / max(df.height, 1),
                pass_mean_abs_err=(p["est_units"] - p["truth"]).abs().mean() if p.height else None)


def load_condition(test_dir: Path, cond: str) -> pl.DataFrame | None:
    files = sorted((test_dir / cond).glob("*.tsv"))
    if not files:
        return None
    cols = ["sample_id", "locus_id", "est_units", "ci90_lo_units", "ci90_hi_units", "tier"]
    df = pl.concat([pl.read_csv(f, separator="\t", columns=cols, schema_overrides={"sample_id": pl.Utf8})
                    for f in files])
    # NA calls (no reads) have no estimate; runs made before 2026-12-11 still carried a model value
    return df.with_columns([pl.when(pl.col("tier") == "NA").then(None).otherwise(pl.col(c)).alias(c)
                            for c in ("est_units", "ci90_lo_units", "ci90_hi_units")])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("test", help="test folder under validation/work, e.g. depth")
    ap.add_argument("--conditions", nargs="+")
    ap.add_argument("--same-people", action="store_true",
                    help="score every condition on the people present in all of them")
    a = ap.parse_args()
    test_dir = WORK / a.test
    conds = a.conditions or sorted(p.name for p in test_dir.iterdir() if p.is_dir() and not p.name.startswith("_"))
    ref, loci = truth_and_loci()
    truth = ref.select("sample_id", "locus_id", truth=pl.col("combined_units").cast(pl.Float64))

    data = {"reference": ref.select("sample_id", "locus_id", "est_units", "ci90_lo_units", "ci90_hi_units", "tier")}
    for c in conds:
        d = load_condition(test_dir, c)
        if d is not None:
            data[c] = d
    if a.same_people:
        common = set.intersection(*(set(d["sample_id"].unique()) for k, d in data.items() if k != "reference"))
        data = {k: d.filter(pl.col("sample_id").is_in(list(common))) for k, d in data.items()}

    rows = []
    for c, d in data.items():
        d = d.join(truth, on=["sample_id", "locus_id"]).filter(pl.col("est_units").is_finite()).join(
            loci, on="locus_id", how="left")
        rows.append(dict(condition=c, spread="all", **metrics(d)))
        for g in LABELS:
            sub = d.filter(pl.col("spread") == g)
            if sub.height:
                rows.append(dict(condition=c, spread=g, **metrics(sub)))
    out = pl.DataFrame(rows)
    out.write_csv(test_dir / "scores.tsv", separator="\t", float_precision=4)
    pl.Config.set_tbl_rows(200)
    pl.Config.set_tbl_width_chars(220)
    print(out.with_columns(pl.col(pl.Float64).round(3)))


if __name__ == "__main__":
    main()

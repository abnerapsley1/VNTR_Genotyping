"""Plan 10b-4 step 3: per-spread-group tables for the in-repeat-read retrain.

Reads <robust_retrain WORK>/scores_irr/<arm>/<eval>.tsv (from irr_eval.py) and writes
  src/VNTR_Benchmark/figures/irr_rule_retrain_scores.tsv  one row per eval set x condition x spread group:
        improvement over guessing, mean error (bp) and 90% interval coverage for every arm, and the
        new-rule arm minus the retrain control (fragR0)
  src/VNTR_Benchmark/figures/irr_rule_retrain_gaps.tsv    the same pairs as the step 2 counts (errors vs
        error-free twin, PCR-plus vs PCR-free, Element vs NovaSeq, platform vs its same-lab reference, lower
        depth vs full depth): the gap in improvement for every arm; a smaller gap = more stable

    python retrain_tables.py irr_kcovq85 --control irr_kmer
    (irr_kmer = old rule, retrained by the same code with the curves refitted: the fair control; fragR0 and
    shipped keep the shipped curves and are listed too; "change" and "gap_shrink" compare ARM with --control)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORK = ROOT / "src" / "vntrlen" / "validation" / "work" / "robust_retrain" / "scores_irr"
FIG = ROOT / "src" / "VNTR_Benchmark" / "figures"
GROUPS = ["0", "1-24", "25-99", "100-299", "300-999", ">=1000", "all"]
EVALS = ["design", "test", "held", "copies"]
METRICS = ["improvement", "mean_abs_err_bp", "coverage90"]

sys.path.insert(0, str(HERE))
import jobs as J  # noqa: E402

GAPS = ([(f"errors {lv}, {p}", f"{s}.err_{lv}", f"{s}.err_none")
         for s, p in (("N2", "HG002"), ("N5", "HG005")) for lv in J.LEVELS[1:]]
        + [("noise floor: other half, HG002", "N2.orig_f49_s2", "N2.orig_f49"),
           ("noise floor: other half, HG005", "N5.orig_f49_s2", "N5.orig_f49"),
           ("PCR-plus vs PCR-free, HG002", "P2.orig_f49", "N2.orig_f49"),
           ("PCR-plus vs PCR-free, HG005", "P5.orig_f49", "N5.orig_f49"),
           ("Element vs NovaSeq, HG002", "ES2.eq", "N2.orig_f49"),
           ("Element vs NovaSeq, HG005", "ES5.eq", "N5.orig_f49"),
           ("Element long vs standard insert, HG002", "EL2.eq", "ES2.eq"),
           ("Element long vs standard insert, HG005", "EL5.eq", "ES5.eq"),
           ("A1 PCR-plus vs A0", "A1", "A0"), ("A2 HiSeq X vs A0", "A2", "A0"),
           ("A3 HiSeq X PCR-plus vs A0", "A3", "A0"),
           ("C1 PCR-plus vs C0", "C1", "C0"), ("C2 HiSeq X vs C0", "C2", "C0"),
           ("C3 HiSeq X PCR-plus vs C0", "C3", "C0"),
           ("D Ultima vs A0", "D", "A0"), ("E Element vs C0", "E", "C0"), ("F MGI vs A0", "F", "A0")]
        + [(f"interval group {d}x vs full", f"pi@{d}", "pi@full") for d in (20, 15, 10, 5)]
        + [(f"test people {d}x vs full", f"test@{d}", "test@full") for d in (20, 15, 10, 5)])


def load(arms: list[str]) -> pl.DataFrame:
    parts = []
    for arm in arms:
        for e in EVALS:
            p = WORK / arm / f"{e}.tsv"
            if p.exists():
                parts.append(pl.read_csv(p, separator="\t", infer_schema_length=0)
                             .select(["eval_set", "condition", "spread", *METRICS, "n_people", "n_repeats"])
                             .with_columns([pl.col(m).cast(pl.Float64) for m in METRICS])
                             .with_columns(pl.lit(arm).alias("arm")))
    return pl.concat(parts)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("arm")
    ap.add_argument("--control", default="fragR0")
    a = ap.parse_args()
    arms = list(dict.fromkeys(["shipped", "fragR0", a.control, a.arm]))
    d = load(arms)
    wide = None
    for arm in arms:
        x = d.filter(pl.col("arm") == arm).select(
            ["eval_set", "condition", "spread", "n_people", "n_repeats",
             *[pl.col(m).alias(f"{m}_{arm}") for m in METRICS]])
        wide = x if wide is None else wide.join(x.drop(["n_people", "n_repeats"]),
                                                on=["eval_set", "condition", "spread"], how="left")
    wide = wide.with_columns([(pl.col(f"{m}_{a.arm}") - pl.col(f"{m}_{a.control}")).round(3).alias(f"{m}_change")
                              for m in METRICS])
    order = {g: i for i, g in enumerate(GROUPS)}
    wide = (wide.with_columns(pl.col("spread").replace_strict(order, default=99).alias("_o"))
            .sort(["eval_set", "condition", "_o"]).drop("_o"))
    wide = wide.with_columns([pl.col(c).round(3) for c in wide.columns if c.startswith(tuple(METRICS))])
    FIG.mkdir(parents=True, exist_ok=True)
    wide.write_csv(FIG / "irr_rule_retrain_scores.tsv", separator="\t")

    imp = {arm: {(r["condition"], r["spread"]): r["improvement"]
                 for r in d.filter(pl.col("arm") == arm).iter_rows(named=True)} for arm in arms}
    rows = []
    for label, x, y in GAPS:
        for g in GROUPS:
            row = {"pair": label, "x": x, "y": y, "spread": g}
            ok = True
            for arm in arms:
                vx, vy = imp[arm].get((x, g)), imp[arm].get((y, g))
                if vx is None or vy is None:
                    ok = False
                    break
                row[f"gap_{arm}"] = round(vx - vy, 3)
            if ok:
                row["gap_shrink"] = round(abs(row[f"gap_{a.control}"]) - abs(row[f"gap_{a.arm}"]), 3)
                rows.append(row)
    pl.DataFrame(rows).write_csv(FIG / "irr_rule_retrain_gaps.tsv", separator="\t")
    print(FIG / "irr_rule_retrain_scores.tsv", FIG / "irr_rule_retrain_gaps.tsv", len(wide), len(rows))


if __name__ == "__main__":
    main()

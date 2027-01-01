"""Correlation stand-in for the one- and two-person robustness sections (platform, aligners, single-end).

The paper's correlation (repeat_r) is the mean, over repeats, of the Pearson r between estimate and truth
across people at one repeat.  It needs many people per repeat, so it is empty for sections with one or two
people.  Stand-in used here: pooled over the repeats (and people) of a spread group, the Pearson r between the
estimate's departure from the long-read panel average and the truth's departure from it:

    r( round(est) - baseline ,  truth - baseline )

Like repeat_r, this asks whether the tool follows how this person differs from the usual length at each
repeat; unlike a plain across-repeat r of estimate vs truth, it is not inflated by repeats simply having
different lengths.  Each tool on all its own calls (scope 'own'), as in figure 2.

    python src/VNTR_Benchmark/robustness/score_robustness_corr.py
    -> src/VNTR_Benchmark/figures/robustness_corr_deviation.tsv   (new file; nothing else is written)
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import score_robustness as sr  # noqa: E402

OUT = sr.BENCH / "figures" / "robustness_corr_deviation.tsv"
LABELS = ["0", "1-24", "25-99", "100-299", "300-999", ">=1000"]


def dev_r(g: pl.DataFrame, t: str) -> float | None:
    x = g.select((pl.col(t).round().clip(lower_bound=0) - pl.col("baseline")).alias("x"),
                 (pl.col("truth") - pl.col("baseline")).alias("y"))
    if x.height < 3 or x["x"].std() == 0 or x["y"].std() == 0:
        return None
    return float(x.select(pl.corr("x", "y")).item())


def main() -> None:
    rows = []
    for sec in ("platform", "aligners", "singleend"):
        for cond, vn, db, gs, people in sr.SECTIONS[sec]():
            d = sr.assemble(vn, db, gs, people)
            for t in [t for t in sr.TOOLS if t in d.columns]:
                own = d.filter(pl.col(t).is_finite().fill_null(False) & pl.col("truth").is_not_null())
                for lab in LABELS + ["all"]:
                    g = own if lab == "all" else own.filter(pl.col("spread") == lab)
                    rows.append(dict(section=sec, condition=cond, scope="own", tool=t, spread=lab,
                                     n_calls=g.height, dev_r=dev_r(g, t), n_people=own["sample_id"].n_unique()))
            print(sec, cond, flush=True)
    out = pl.DataFrame(rows, infer_schema_length=None)
    out.write_csv(OUT, separator="\t", float_precision=4)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()

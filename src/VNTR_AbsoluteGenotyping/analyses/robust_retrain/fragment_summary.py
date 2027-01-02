"""Tables for section 10a step 3b (fragment retrain).

    python fragment_summary.py
-> src/VNTR_Benchmark/figures/fragment_retrain_scores.tsv        every arm x set x condition x spread group
   src/VNTR_Benchmark/figures/fragment_retrain_test_people.tsv   52 test people at full depth, one row per person
   (prints improvement-over-guessing pivots per spread group)
"""
from __future__ import annotations

import numpy as np
import polars as pl

import common as c
import fragadj as fa
import fragment_eval as F

FIG = c.ROOT / "src" / "VNTR_Benchmark" / "figures"
ARMS = list(F.ARMS)
SPREADS = ["0", "1-24", "25-99", "100-299", "300-999", ">=1000", "all"]


def main() -> None:
    parts = [pl.read_csv(f, separator="\t", infer_schema_length=10000).with_columns(arm=pl.lit(a)) for a in ARMS
             for f in sorted((F.OUT / a).glob("*.tsv")) if f.stem in ("design", "test", "held", "phase3")]
    d = pl.concat(parts, how="diagonal_relaxed")
    d.write_csv(FIG / "fragment_retrain_scores.tsv", separator="\t", float_precision=4)
    pd = [pl.read_csv(F.OUT / a / "test_people_full.tsv", separator="\t") for a in ARMS
          if (F.OUT / a / "test_people_full.tsv").exists()]
    if pd:
        p = pl.concat(pd, how="diagonal_relaxed").pivot(on="arm", index="person", values="improvement")
        H = fa.hists()
        med = {s: fa.ft.median_of(*H[s]) for s in p["person"]}
        p = p.with_columns(fragment_median_bp=pl.col("person").replace_strict(med, return_dtype=pl.Float64))
        p.sort("fragment_median_bp").write_csv(FIG / "fragment_retrain_test_people.tsv", separator="\t",
                                                float_precision=4)
        print(p.sort("fragment_median_bp").head(8))
        for a in ARMS[1:]:
            if a in p.columns and "shipped" in p.columns:
                x = (p[a] - p["shipped"]).to_numpy()
                r = np.corrcoef(p["fragment_median_bp"].to_numpy(), x)[0, 1]
                print(f"{a} - shipped per person: mean {x.mean():+.4f}, worst {x.min():+.4f}, "
                      f"corr with fragment median {r:+.2f}")
    for s in SPREADS:
        t = (d.filter(pl.col("spread") == s).pivot(on="arm", index=["eval_set", "condition"], values="improvement",
                                                   aggregate_function="first"))
        print(f"\n== spread {s} ==")
        with pl.Config(tbl_rows=80, float_precision=3, tbl_width_chars=200):
            print(t.select(["eval_set", "condition"] + [a for a in ARMS if a in t.columns]))


if __name__ == "__main__":
    main()

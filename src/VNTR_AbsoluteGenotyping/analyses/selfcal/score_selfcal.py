"""Idea 2, step 2c: score vntrlen with self-calibration off vs on (paper metrics, group_metrics.py).

Platform datasets: one person each (improvement over guessing; within-repeat correlation needs several
people, so it is reported for the 52 test people only).  52 test people: pooled over people.

    python score_selfcal.py [ARM ...]   (arms = folders under validation/work/selfcal/, default off on)
-> results/scores.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "src/VNTR_Benchmark/robustness"))
import score_robustness as sr  # noqa: E402

gm = sr.gm
S = ROOT / "src/vntrlen/validation/work/selfcal"
PLATFORM = {"A0": "HG002", "A1": "HG002", "A2": "HG002", "A3": "HG002", "C0": "HG005", "C1": "HG005",
            "C2": "HG005", "C3": "HG005", "D": "HG002", "E": "HG002", "F": "HG002", "G": "HG00514"}


def score(files: dict[str, Path], label: str, arm: str) -> pl.DataFrame | None:
    if not files:
        return None
    vn = sr.vntrlen_calls(files)
    d = sr.assemble(vn, None, None, set(files)).filter(pl.col("vntrlen").is_finite())
    return gm.score(d, "vntrlen", pooled=True).with_columns(dataset=pl.lit(label), arm=pl.lit(arm),
                                                            n_people=pl.lit(len(files)))


def main() -> None:
    arms = sys.argv[1:] or ["off", "on"]
    out = []
    for arm in arms:
        for did, person in PLATFORM.items():
            f = S / arm / f"{did}.tsv"
            if f.exists():
                out.append(score({person: f}, did, arm))
        for kind, label in (("test", "52 test people"), ("pi", "26 interval-group people")):
            fs = {p.stem.split("_", 1)[1]: p for p in sorted((S / arm).glob(f"{kind}_*.tsv"))}
            r = score(fs, label, arm)
            if r is not None:
                out.append(r)
    res = pl.concat([r for r in out if r is not None], how="diagonal_relaxed")
    res.write_csv(HERE / "results" / "scores.tsv", separator="\t", float_precision=4)
    pl.Config.set_tbl_rows(200); pl.Config.set_tbl_cols(20); pl.Config.set_tbl_width_chars(200)
    w = res.pivot(on="arm", index=["dataset", "spread"], values="improvement")
    print(w.with_columns(pl.col(pl.Float64).round(3)))


if __name__ == "__main__":
    main()

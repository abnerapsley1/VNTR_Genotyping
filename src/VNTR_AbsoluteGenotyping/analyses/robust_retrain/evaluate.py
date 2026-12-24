"""Score model sets on cached read signals (no re-extraction), with vntrlen's default behaviour
(depth-aware check from the set's own settings, mismatch warning, estimate cap).

Evaluation sets:
  design   26 interval-group people at full/20/15/10/5x + platform datasets A0-A3, G  (used to choose designs)
  test     52 test people at full/20/15/10/5x                                      (scored only)
  held     platform datasets C0-C3, D, E, F                                         (scored only, after the design is fixed)

    python evaluate.py SET [SET ...] --sets design [test held]
        SET: 'shipped' or the name of a model set built by retrain.py
-> <WORK>/scores/<SET>/<eval set>.tsv   (per condition x spread group)
"""
from __future__ import annotations

import argparse
import time

import polars as pl

import common as c
import evalcore as ev
import scoring

SCORES = c.WORK / "scores"


def set_dir(name: str):
    return c.SHIPPED if name == "shipped" else c.WORK / "home" / "models" / "52ec291b8f70" / name


def conditions(which: str) -> list[tuple[str, list[str], str, str]]:
    """(kind, ids, depth, label) groups."""
    if which == "design":
        return ([("pi", c.people("val"), d, f"pi@{d}") for d in c.DEPTHS]
                + [("platform", [p], "full", p) for p in c.DESIGN_PLATFORMS])
    if which == "test":
        return [("test", c.people("test"), d, f"test@{d}") for d in c.DEPTHS]
    if which == "held":
        return [("platform", [p], "full", p) for p in c.HELD_PLATFORMS]
    raise ValueError(which)


def run(name: str, which: str, save_calls: bool = False) -> pl.DataFrame:
    ms = ev.model_set(set_dir(name))
    out = []
    for kind, ids, depth, label in conditions(which):
        t0 = time.time()
        calls = ev.genotype_batch(ev.load_items(kind, ids, depth), ms)
        if save_calls:
            cd = c.WORK / "calls" / name
            cd.mkdir(parents=True, exist_ok=True)
            calls.select("sample_id", "locus_id", "est_units", "est_units_unadjusted", "ci90_lo_units",
                         "ci90_hi_units", "tier", "held_at_usual").write_parquet(cd / f"{label}.parquet")
        s = scoring.score(calls, dict(model_set=name, eval_set=which, condition=label))
        pass_rate = calls.filter(pl.col("tier") != "NA").select((pl.col("tier") == "PASS").mean()).item()
        out.append(s.with_columns(pass_rate=pl.lit(pass_rate)))
        a = s.filter(pl.col("spread") == "all").row(0, named=True)
        print(f"{name} {label}: improvement {a['improvement']:.3f}, mean error {a['mean_abs_err']:.3f} units "
              f"({a['mean_abs_err_bp']:.1f} bp), repeat_r {a['repeat_r']:.3f} [{time.time() - t0:.0f}s]", flush=True)
    res = pl.concat(out, how="diagonal_relaxed")
    d = SCORES / name
    d.mkdir(parents=True, exist_ok=True)
    res.write_csv(d / f"{which}.tsv", separator="\t", float_precision=5)
    return res


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("sets", nargs="+")
    ap.add_argument("--evals", nargs="+", default=["design"])
    ap.add_argument("--save-calls", action="store_true")
    a = ap.parse_args()
    for s in a.sets:
        for w in a.evals:
            if (SCORES / s / f"{w}.tsv").exists():
                print(f"{s} {w}: already scored")
                continue
            run(s, w, a.save_calls)


if __name__ == "__main__":
    main()

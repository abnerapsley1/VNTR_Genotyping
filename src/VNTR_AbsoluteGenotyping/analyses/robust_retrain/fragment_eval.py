"""Section 10a retrain: score the fragment arms with the paper metrics (scoring.py -> group_metrics.py), per
spread group, with vntrlen's default behaviour (evalcore.genotype_batch).

Arms: shipped (no adjustment), shipped_adj (shipped models, every sample adjusted; no retrain),
      fragR0 (retrain, no adjustment), fragADJ2 (retrain on adjusted counts, every sample adjusted; factor cap 2).
      Side arms with the first factor cap (4): shipped_adj4, fragADJ.
Evaluation sets (same fairness order as evaluate.py):
  design   26 interval-group people at full/20/15/10/5x + A0-A3, G
  test     52 test people at full/20/15/10/5x
  held     C0-C3, D (single-end: nothing to adjust), E, F
  phase3   HG002/HG005 copies of the variable plan: Element standard/long insert, Google PCR-free 25x (N),
           PCR-plus 25x (P), chosen-pairs 450/520 bp copies and their same-depth twins (fix_test.py's list)

    python fragment_eval.py ARM [ARM ...] --evals design [test held phase3]
-> <WORK>/scores_fragment/<arm>/<eval>.tsv ; <WORK>/scores_fragment/<arm>/test_people_full.tsv (per person)
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import polars as pl

import common as c
import evalcore as ev
import evaluate as E
import fragadj as fa
import scoring

OUT = c.WORK / "scores_fragment"
ARMS = {"shipped": ("shipped", False, None), "shipped_adj": ("shipped", True, 2.0),
        "fragR0": ("fragR0", False, None), "fragADJ2": ("fragADJ2", True, 2.0),
        "fragADJ": ("fragADJ", True, 4.0), "shipped_adj4": ("shipped", True, 4.0)}   # last two: R_MAX 4 side arms


def phase3_items(adjust: bool) -> list[tuple[str, list[tuple]]]:
    H = fa.hists()
    out = []
    for lab, person, path, fw in fa.ft.samples(H):
        if lab.startswith("1000G test") or "30x" in lab:      # scored in test / design / held with measured hists
            continue
        feat = pl.read_parquet(path).with_columns(sample_id=pl.lit(person))
        nuis = json.loads(Path(str(path).replace(".features.parquet", ".nuisance.json")).read_text())
        if adjust:
            feat = fa.adjust(feat, fw)
        out.append((lab, [("extra", person, feat, nuis)]))
    return out


def run(arm: str, which: str) -> pl.DataFrame:
    set_name, adj, rmax = ARMS[arm]
    if rmax:
        fa.R_MAX = rmax
    ms = ev.model_set(E.set_dir(set_name))
    fa.enable(adj)
    res = []
    try:
        if which == "phase3":
            groups = phase3_items(adj)
        else:
            groups = [(label, (kind, ids, depth)) for kind, ids, depth, label in E.conditions(which)]
        for label, spec in groups:
            t0 = time.time()
            items = spec if which == "phase3" else ev.load_items(*spec)
            calls = ev.genotype_batch(items, ms)
            s = scoring.score(calls, dict(arm=arm, eval_set=which, condition=label))
            res.append(s)
            if label == "test@full":
                per = [scoring.score(calls.filter(pl.col("sample_id") == p), dict(arm=arm, person=p))
                       .filter(pl.col("spread") == "all") for p in calls["sample_id"].unique().sort()]
                pl.concat(per, how="diagonal_relaxed").write_csv(OUT / arm / "test_people_full.tsv", separator="\t",
                                                                 float_precision=5)
            a = s.filter(pl.col("spread") == "all").row(0, named=True)
            print(f"{arm} {label}: improvement {a['improvement']:.3f}, mean error {a['mean_abs_err_bp']:.1f} bp "
                  f"[{time.time() - t0:.0f}s]", flush=True)
    finally:
        fa.enable(False)
    out = pl.concat(res, how="diagonal_relaxed")
    out.write_csv(OUT / arm / f"{which}.tsv", separator="\t", float_precision=5)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("arms", nargs="+")
    ap.add_argument("--evals", nargs="+", default=["design"])
    a = ap.parse_args()
    for arm in a.arms:
        (OUT / arm).mkdir(parents=True, exist_ok=True)
        for w in a.evals:
            if (OUT / arm / f"{w}.tsv").exists():
                print(f"{arm} {w}: already scored")
                continue
            run(arm, w)


if __name__ == "__main__":
    main()

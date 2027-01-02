"""Plan 10b-4 step 3: score the error-tolerant in-repeat-read retrain with the paper metrics (robust_retrain
scoring.py -> group_metrics.py), per spread group, with vntrlen's default behaviour (evalcore.genotype_batch).

Arms: shipped; fragR0 (10a's retrain with every signal, old rule, built 2027-01-02 by the same code: the retrain
      control; robust_retrain's older R0 of 2026-12-24 no longer matches the current package: improvement -4.3);
      irr_<tag> (retrained with the new rule; every scored read set gets its in-repeat columns from the new rule).
Evaluation sets (same fairness order as robust_retrain/evaluate.py):
  design   26 interval-group people at full/20/15/10/5x + A0-A3, G
  test     52 test people at full/20/15/10/5x
  held     C0-C3, D, E, F
  copies   HG002/HG005 copies: error copies (section 8 step 2) and their twin, the lab's own alignment and a second
           random half, PCR-plus, Element standard and long insert

    python irr_eval.py ARM [ARM ...] --evals design test held copies     (GPU: wait for other retrains)
-> <robust_retrain WORK>/scores_irr/<arm>/<eval>.tsv
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import irr_retrain as IR  # noqa: E402  (puts robust_retrain on the path)
import jobs as J  # noqa: E402

import polars as pl  # noqa: E402

import common as c  # noqa: E402
import evalcore as ev  # noqa: E402
import evaluate as E  # noqa: E402
import scoring  # noqa: E402

OUT = c.WORK / "scores_irr"
COPIES = ([f"{s}.err_{lv}" for s in ("N2", "N5") for lv in J.LEVELS]
          + ["N2.orig_f49", "N5.orig_f49", "N2.orig_f49_s2", "N5.orig_f49_s2", "P2.orig_f49", "P5.orig_f49",
             "ES2.eq", "ES5.eq", "EL2.eq", "EL5.eq"])


def arm_setup(arm: str) -> tuple[str, str | None]:
    """-> (model set name, in-repeat rule tag or None)"""
    if arm in ("shipped", "R0", "fragR0"):
        return arm, None
    if arm.startswith("irr_"):
        return arm, arm[4:]
    raise SystemExit(f"unknown arm {arm}")


def copy_items(tag: str | None) -> list[tuple[str, list[tuple]]]:
    allj = {x["tag"]: x for g in J.jobs().values() for x in g}
    out = []
    for t in COPIES:
        j = allj[t]
        fp = J.feat_path(j)
        if fp is None:
            continue
        feat = pl.read_parquet(fp).with_columns(sample_id=pl.lit(j["person"]))
        nuis = json.loads(Path(str(fp).replace(".features.parquet", ".nuisance.json")).read_text())
        if tag:
            cp = J.OUT / f"{t}.parquet"
            if not cp.exists():
                raise SystemExit(f"no in-repeat counts for {t}")
            feat = IR.adjust_feat(feat, cp, tag)
        out.append((t, [("extra", j["person"], feat, nuis)]))
    return out


def run(arm: str, which: str) -> pl.DataFrame:
    name, tag = arm_setup(arm)
    ms = ev.model_set(E.set_dir(name))
    IR.enable(tag)
    res = []
    try:
        if which == "copies":
            groups = copy_items(tag)
        else:
            groups = [(label, (kind, ids, depth)) for kind, ids, depth, label in E.conditions(which)]
        for label, spec in groups:
            t0 = time.time()
            items = spec if which == "copies" else ev.load_items(*spec)
            calls = ev.genotype_batch(items, ms)
            s = scoring.score(calls, dict(arm=arm, eval_set=which, condition=label))
            res.append(s)
            a = s.filter(pl.col("spread") == "all").row(0, named=True)
            print(f"{arm} {label}: improvement {a['improvement']:.3f}, mean error {a['mean_abs_err_bp']:.1f} bp "
                  f"[{time.time() - t0:.0f}s]", flush=True)
    finally:
        IR.enable(None)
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

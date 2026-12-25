"""Idea 3, round 2: train stages 2-3 on the originals plus round-2 copies of many training people
(extract_train_copies.py: thinned 20/10/5x, short library at ~12x and 5x, milder short library at
~18x and 10x), so depth and library are no longer tied together.

As in round 1 (idea3_augment.py): stage-1 curves stay fitted on the original full-depth people; a
copy's curve estimate is out-of-fold (curve fitted without the person's fold); a copy keeps its
person's fold.  New here: copy rows can be thinned at random (`share`) so the training set does not
grow beyond a chosen size (fixed seed per arm), and the copies can come from a second set made with
other hash seeds (`seedset`, for the repeat-retrain noise check).

    python idea3_round2.py ARM [ARM ...]
ARM names: r2_<base>_<copies>[_s<share%>][_g<gbm seed>][_set<seedset>]
  <base>   'all' or an idea3_augment.BASES name (I4, I4d, A, Ad)
  <copies> '+'-joined copy names (t20, t10, t5, s12, s5, m18, m10) or 'every'
  e.g. r2_all_every_s35, r2_all_t20+t10+t5+s12+s5_s50, r2_I4d_every_s35
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np
import polars as pl

import common as c
import retrain as R
from extract_train_copies import COPIES
from idea3_augment import BASES, oof_curve
from vntrlen import curves

COPY_ROOT = {1: c.WORK / "home" / "cache" / "copies", 2: c.WORK / "home" / "cache" / "copies_set2"}


def snapshot() -> set | None:
    """$RR2_PEOPLE: a file of person ids -- every arm of one comparison uses the same people even while
    more copies are still being extracted."""
    f = os.environ.get("RR2_PEOPLE")
    return set(open(f).read().split()) if f else None


def available(copy: str, seedset: int = 1) -> list[str]:
    d = COPY_ROOT[seedset] / copy
    snap = snapshot()
    got = sorted(p.name.split(".")[0] for p in d.glob("*.features.parquet")) if d.exists() else []
    return [s for s in got if snap is None or s in snap]


def copy_rows(cv: dict, copies: list[str], share: float = 1.0, seedset: int = 1, seed: int = 11,
              people: list[str] | None = None) -> pl.DataFrame:
    t0 = time.time()
    base = R.train_table().filter(pl.col("locus_fold") == "train")
    sigcols = [x for x in dict.fromkeys(R.READ_FEATURES + cv["shortlist"]) if x in base.columns]
    train = set(c.people("train"))
    rng = np.random.default_rng(seed)
    by = {k[0]: v.drop(sigcols) for k, v in base.partition_by("sample_id", as_dict=True).items()}
    parts, n_people = [], {}
    for cp in copies:
        ppl = [s for s in available(cp, seedset) if s in train and (people is None or s in people)]
        n_people[cp] = len(ppl)
        for sid in ppl:
            b = by[sid]
            ft = pl.read_parquet(COPY_ROOT[seedset] / cp / f"{sid}.features.parquet").filter(
                pl.col("extraction_ok") == 1.0)
            ft = ft.select("locus_id", *[pl.col(x).cast(pl.Float64 if x in curves.SIGNAL_SHORTLIST else pl.Float32)
                                         for x in sigcols if x in ft.columns])
            r = b.join(ft, on="locus_id")
            if share < 1.0:
                r = r.filter(pl.Series(rng.random(r.height) < share))
            parts.append(r.with_columns(copy=pl.lit(cp)))
    rows = pl.concat(parts, how="diagonal_relaxed")
    rows = rows.drop("plc_pred", strict=False).with_columns(plc_pred=pl.Series(oof_curve(rows, cv)))
    print(f"round-2 copies (set {seedset}, share {share}): {rows.height:,} rows; people per copy {n_people} "
          f"in {time.time() - t0:.0f}s", flush=True)
    return rows


def parse(name: str) -> dict:
    p = name.split("_")
    assert p[0] == "r2", name
    out = dict(base=p[1], copies=list(COPIES) if p[2] == "every" else p[2].split("+"), share=1.0, gseed=None,
               seedset=1)
    for t in p[3:]:
        if t.startswith("set"):
            out["seedset"] = int(t[3:])
        elif t.startswith("s"):
            out["share"] = int(t[1:]) / 100
        elif t.startswith("g"):
            out["gseed"] = int(t[1:])
    return out


def arm(name: str):
    a = parse(name)
    if a["gseed"] is not None:
        R.GBM_SEED = a["gseed"]     # boosting seed only (folds stay as shipped)
    fn = (lambda cv: copy_rows(cv, a["copies"], a["share"], a["seedset"], seed=11 + (a["gseed"] or 0)))
    # the transfer-model cache is keyed by `augment`: include which copy files exist, so a rebuild with
    # more people never reuses a model trained on fewer
    files = sorted(f"{cp}/{s}" for cp in a["copies"] for s in available(cp, a["seedset"]))
    fp = R._h(*files)
    return R.build(name, BASES[a["base"]], extra_fn=fn,
                   info=dict(idea=3, round=2, what=f"base {a['base']} + round-2 copies {a['copies']}",
                             augment=f"{name}|{fp}", n_copy_files=len(files), share=a["share"],
                             seedset=a["seedset"], gbm_seed=a["gseed"]))


if __name__ == "__main__":
    for x in sys.argv[1:]:
        arm(x)

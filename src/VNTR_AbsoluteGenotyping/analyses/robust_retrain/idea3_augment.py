"""Idea 3: train stages 2-3 on varied copies of the training data as well as the originals.

Copies (rows of training repeats x training people, added to the originals):
  thin     real thinned copies: the 35 training people whose full CRAMs are held locally, read
           signals re-extracted by vntrlen at 20x, 10x and 5x (extract_train_thinned.py, thinning
           seed 2).  The other 177 training people's reads are not held locally (only their
           research feature tables are), so they get no thinned copy.
  short    real shorter-fragment copies of the same 35 people (extract_train_thinned.py "shortlib":
           pairs kept with a probability falling with insert size; median insert ~440 -> ~375 bp, ~13x)
  frag     feature-space "other library" copies of all 212 training people: one random fragment-
           length offset per copy, added to every spanning-pair insert-size signal and the sample's
           insert-size profile (sizes seen across platforms in idea 2: -20 .. +100 bp).

Stage-1 curves stay fitted on the original full-depth people only.  A copy's curve estimate is
out-of-fold: the curve used was fitted without that person's fold, exactly like the original
rows.  The copy keeps its person's fold, so stage 2's out-of-fold predictions stay honest.

    python idea3_augment.py ARM [ARM ...]
        ARM = aug_<base>_<copies>, e.g. aug_all_thin, aug_all_frag, aug_all_thin+frag
        <base>: 'all' (every signal) or the idea-4 drop list name defined in BASES
"""
from __future__ import annotations

import sys
import time

import numpy as np
import polars as pl

import common as c
import retrain as R
from vntrlen import curves

THIN_DEPTHS = ["10", "5"]       # 20x dropped 2026-12-24 (see extract_train_thinned.py)
FRAG_COPIES = 1
FRAG_RANGE = (-20.0, 100.0)
FRAG_COLS = ["spanning_tlen_median", "spanning_tlen_p10", "spanning_tlen_p90", "spanning_tlen_shift",
             "nuis_insert_median", "nuis_insert_p10", "nuis_insert_p90"]
from idea4_drop import members  # noqa: E402

# signal sets the copies are added to: every signal, or the idea-4 design (no absolute depth/counts,
# no fragment length), or the idea-4 design keeping the sample's measured depth as an input (so the
# models can tell a thinned copy from a full-depth person)
BASES: dict[str, list[str]] = {"all": [], "I4": members("abs+frag"),
                               "I4d": [x for x in members("abs+frag") if x != "nuis_depth_median"],
                               # added 2026-12-24 after aug_all_frag: fragment copies instead of dropping fragment signals
                               "A": members("abs"),
                               "Ad": [x for x in members("abs") if x != "nuis_depth_median"]}


def local_people() -> list[str]:
    return [s for s in c.people("train") if (c.CRAM / f"{s}.cram").exists()]


def oof_curve(rows: pl.DataFrame, cv: dict) -> np.ndarray:
    """Curve estimates for copy rows with the curve fitted without the person's fold."""
    shortlist = cv["shortlist"]
    rows = rows.with_row_index("_i").sort("locus_id")
    lids = rows["locus_id"].to_numpy()
    folds = rows["fold"].to_numpy()
    idx = rows["_i"].to_numpy()
    sig = {k: rows[k].cast(pl.Float64).to_numpy() for k in shortlist}
    out = np.full(rows.height, np.nan)
    brk = np.flatnonzero(lids[1:] != lids[:-1]) + 1
    for a, b in zip(np.concatenate([[0], brk]), np.concatenate([brk, [len(lids)]])):
        pf = cv["per_fold"].get(lids[a]) or {}
        for f in np.unique(folds[a:b]):
            e = pf.get(int(f))
            if e is None:
                continue
            m = np.flatnonzero(folds[a:b] == f) + a
            out[idx[m]] = curves.predict_entry(e, {k: v[m] for k, v in sig.items()})[0]
    return out


def thin_copies(cv: dict, depths=THIN_DEPTHS, label: str = "thin") -> pl.DataFrame:
    t0 = time.time()
    base = R.train_table().filter(pl.col("locus_fold") == "train")
    sigcols = [x for x in dict.fromkeys(R.READ_FEATURES + cv["shortlist"]) if x in base.columns]
    parts, missing = [], []
    for sid in local_people():
        b = base.filter(pl.col("sample_id") == sid).drop(sigcols)
        for d in depths:
            f = c.thinned_train_file(sid, d)
            if f is None:
                missing.append(f"{sid}@{d}")
                continue
            ft = pl.read_parquet(f).filter(pl.col("extraction_ok") == 1.0)
            ft = ft.select("locus_id", *[pl.col(x).cast(pl.Float64 if x in curves.SIGNAL_SHORTLIST else pl.Float32)
                                         for x in sigcols if x in ft.columns])
            parts.append(b.join(ft, on="locus_id").with_columns(copy=pl.lit(f"{label}{d}")))
    rows = pl.concat(parts, how="diagonal_relaxed")
    rows = rows.with_columns(plc_pred=pl.Series(oof_curve(rows, cv)))
    print(f"thinned copies: {rows.height:,} rows from {len(parts)} person x depth copies "
          f"({len(missing)} not available: {missing[:5]}) in {time.time() - t0:.0f}s", flush=True)
    return rows


def frag_copies(cv: dict, n: int = FRAG_COPIES, seed: int = 7) -> pl.DataFrame:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    base = R.train_table().filter(pl.col("locus_fold") == "train")
    ppl = base["sample_id"].unique().sort().to_list()
    parts = []
    for k in range(n):
        off = dict(zip(ppl, rng.uniform(*FRAG_RANGE, size=len(ppl))))
        o = pl.col("sample_id").replace_strict(off, return_dtype=pl.Float64)
        cols = [x for x in FRAG_COLS if x in base.columns]
        # the shift signal is (spanning-pair median - sample insert median): in idea 2 it moved with
        # the library, so it gets the offset too (the sample insert profile moves by the same amount)
        parts.append(base.with_columns([(pl.col(x).cast(pl.Float64) + o).cast(base.schema[x]) for x in cols])
                     .with_columns(copy=pl.lit(f"frag{k}")))
    rows = pl.concat(parts)
    rows = rows.drop("plc_pred", strict=False).with_columns(plc_pred=pl.Series(oof_curve(rows, cv)))
    print(f"fragment-offset copies: {rows.height:,} rows in {time.time() - t0:.0f}s", flush=True)
    return rows


def extra_for(kinds: list[str]):
    def fn(cv):
        parts = []
        if "thin" in kinds:
            parts.append(thin_copies(cv))
        if "short" in kinds:
            parts.append(thin_copies(cv, ["shortlib"], label="short"))
        if "frag" in kinds:
            parts.append(frag_copies(cv))
        return pl.concat(parts, how="diagonal_relaxed") if parts else None
    return fn


def arm(name: str):
    _, base, kinds = name.split("_", 2)
    kinds = kinds.split("+")
    return R.build(name, BASES[base], extra_fn=extra_for(kinds),
                   info=dict(idea=3, what=f"base {base} + copies {kinds}", augment=name))


if __name__ == "__main__":
    for a in sys.argv[1:]:
        arm(a)

"""Plan 10b-4 step 3: retrain vntrlen with the error-tolerant in-repeat-read rule (experimental; nothing shipped).

Same machinery, split and settings as robust_retrain (retrain.py: stages 1-3, interval and depth-check calibration on
the 26 interval-group people).  The only change: every in-repeat-read column (irr_count, irr_frac, irr_count_norm,
partial_repeat_*, anchored_irr_count*, mc_*) is recomputed with the new rule -- for the 212 training people, the 26
interval-group people (all depths) and every scored read set -- from step3_counts.py / jobs.py count tables
(irr_cols.py; with the shipped rule the rebuilt columns equal the saved ones exactly).

Arm irr_<tag> (tag: a count_multi rule tag, e.g. kcovq85).  Control: 10a's fragR0 (every signal, retrained by
the same code on the same people; shipped rule).

    python irr_retrain.py build kcovq90          (GPU: wait until no other retrain uses it)
    python irr_retrain.py check                  (shipped rule -> training table and cached signals unchanged)
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import irr_cols as I  # noqa: E402
import jobs as J  # noqa: E402

RR = J.ROOT / "src" / "VNTR_AbsoluteGenotyping" / "analyses" / "robust_retrain"
sys.path.insert(0, str(RR))
import polars as pl  # noqa: E402

import common as c  # noqa: E402
import retrain as R  # noqa: E402
from vntrlen import curves  # noqa: E402

STEP3 = J.VAL / "work" / "irr_rule" / "step3"
TAG = None                      # set by enable()
_orig_load = c.load_condition


def counts_path(kind: str, sid: str, depth: str = "full") -> Path | None:
    cands = []
    if kind == "train":
        cands = [STEP3 / "train" / f"{sid}.full.parquet", J.OUT / f"{sid}.parquet"]
    elif kind in ("pi", "test"):
        cands = [STEP3 / kind / f"{sid}.{depth}.parquet"]
        if kind == "test" and depth == "full" and sid == "HG00514":
            cands.append(J.OUT / "HG00514.parquet")
    elif kind == "platform" and depth == "full":
        cands = [J.OUT / f"{sid}.parquet"]
    else:                           # phase3 read sets: jobs.py tag
        cands = [J.OUT / f"{sid}.parquet"]
    return next((p for p in cands if p.exists()), None)


def new_columns(counts: pl.DataFrame, feat: pl.DataFrame, tag: str) -> pl.DataFrame:
    fl = feat.select("locus_id", flank="flank_depth_d20_w2000")
    return I.columns(counts, fl, tag)


def adjust_feat(feat: pl.DataFrame, counts_file: Path, tag: str) -> pl.DataFrame:
    return I.replace(feat, new_columns(pl.read_parquet(counts_file), feat, tag))


def _load_new(kind, sid, depth="full"):
    r = _orig_load(kind, sid, depth)
    if r is None:
        return None
    p = counts_path(kind, sid, depth)
    if p is None:
        raise SystemExit(f"10b-4: no in-repeat counts for {kind}:{sid}@{depth}")
    return adjust_feat(r[0], p, TAG), r[1]


def enable(tag: str | None) -> None:
    global TAG
    TAG = tag
    c.load_condition = _load_new if tag else _orig_load


def adjust_train_table(tbl: pl.DataFrame, tag: str) -> pl.DataFrame:
    parts = []
    for (sid,), g in tbl.group_by(["sample_id"], maintain_order=True):
        p = counts_path("train", sid)
        if p is None:
            raise SystemExit(f"10b-4: no in-repeat counts for training person {sid}")
        fl = pl.read_parquet(J.ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work" / "features" / f"{sid}.parquet",
                             columns=["locus_id", "flank_depth_d20_w2000"])
        new = new_columns(pl.read_parquet(p), fl, tag).with_columns(sample_id=pl.lit(sid))
        parts.append(I.replace(g, new, on=("sample_id", "locus_id")))
    return pl.concat(parts)


_orig_write_set = R.write_set


def _write_set(name, cv, *a, **k):
    """retrain.write_set keeps the shipped curves when the signal list is unchanged (refitted = shipped there).
    Here the signals themselves change, so the refitted curves are always written."""
    d = _orig_write_set(name, cv, *a, **k)
    L = pl.read_parquet(d / "loci.parquet")
    full = cv["full"]
    L = L.with_columns(curves=pl.Series([full.get(l) for l in L["locus_id"].to_list()], dtype=pl.Utf8))
    L = L.with_columns(curve_signal=pl.col("curves").map_elements(
        lambda s: (lambda x: (x["pe"] or x["se"] or [None])[0])(curves.loads(s)), return_dtype=pl.Utf8))
    L.write_parquet(d / "loci.parquet")
    return d


def build(tag: str) -> Path:
    name = f"irr_{tag}"
    R.write_set = _write_set
    _fc = R.fit_curves
    R.fit_curves = lambda shortlist, jobs=14: _fc(shortlist, jobs)      # shared machine
    R.CACHE = c.WORK / "cache_irr" / name
    R.CACHE.mkdir(parents=True, exist_ok=True)
    R._TBL = adjust_train_table(R.train_table(), tag)
    enable(tag)
    try:
        return R.build(name, [], info=dict(idea="10b-4 error-tolerant in-repeat reads", irr_rule=tag,
                                           what="in-repeat-read columns recomputed with the kcov rule for every "
                                                "person (training, calibration, scoring)"))
    finally:
        enable(None)
        R.write_set = _orig_write_set


def check() -> None:
    """Shipped rule through the same path must leave the training table and cached signals unchanged."""
    tbl = R.train_table()
    have = [s for s in tbl["sample_id"].unique().to_list() if counts_path("train", s)]
    t = tbl.filter(pl.col("sample_id").is_in(have))
    a = adjust_train_table(t, "kmer").select("sample_id", "locus_id", *I.ALL)
    j = t.select("sample_id", "locus_id", *I.ALL).join(a, on=["sample_id", "locus_id"], suffix="_a")
    assert j.height == t.height == a.height
    bad = {x: int(((j[x].cast(pl.Float64) - j[f"{x}_a"].cast(pl.Float64)).abs()
                   > 1e-4 * (1 + j[x].cast(pl.Float64).abs())).sum())
           + int((j[x].is_null() != j[f"{x}_a"].is_null()).sum()) for x in I.ALL}
    print(f"training table, {len(have)} people with counts, shipped rule rebuilt: differences {bad}")
    enable("kmer")
    try:
        for kind, sid in (("platform", "A0"), ("platform", "G")):
            f0 = _orig_load(kind, sid)[0]
            f1 = c.load_condition(kind, sid)[0]
            print(kind, sid, "identical" if f0.select(I.ALL).equals(f1.select(I.ALL)) else "DIFFERENT")
    finally:
        enable(None)


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    elif sys.argv[1] == "build":
        for t in sys.argv[2:]:
            build(t)

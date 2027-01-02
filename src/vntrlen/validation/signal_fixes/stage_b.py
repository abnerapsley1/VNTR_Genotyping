"""Section 10b stage (b): retrain with the signal fixes that helped in stage (a), the same way as section 10a's
fragment retrain (src/VNTR_AbsoluteGenotyping/analyses/robust_retrain/fragment_retrain.py: same code, data split,
settings, interval calibration), in NEW model folders; nothing is shipped and the other agent's files are only
imported, never changed.

Arms (model folders <robust_retrain WORK>/home/models/52ec291b8f70/<arm>/, caches <WORK>/cache_signal_fixes/<arm>/):
  sfLEN    10a's fragADJ2 (crossing-pair count on the training fragment scale, factor cap R_MAX 2; the other agent's
           fragadj.adjust / adjust_table, imported unchanged) + fix 2 (the crossing pairs' lengths quantile-mapped to
           the training fragment spread, fixes.map_lengths; replaces fragADJ2's shift), for every person: 212
           training people, the 26 interval-group people (interval calibration) and every evaluated sample; panel L*.
Fix 5 needs no retrain: every training person has 150-base reads, where it changes nothing; it is applied at
evaluation only.  Fix 1r is applied at evaluation only (it needs a first-pass call; see the plan doc).

    python stage_b.py train sfLEN
    python stage_b.py eval  [--procs 5]      -> work/signal_fixes/stage_b_{design,held}.parquet
    python stage_b.py table                  -> src/VNTR_Benchmark/figures/signal_fixes_stage_b*.tsv (new)
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import polars as pl

import fixes as fx

RR = fx.ROOT / "src" / "VNTR_AbsoluteGenotyping" / "analyses" / "robust_retrain"
MODELS = fx.WORK / "robust_retrain" / "home" / "models" / "52ec291b8f70"
SHIPPED = fx.ROOT / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1"


# ------------------------------------------------------------------------------------------------ training
def train(arm: str):
    sys.path.insert(0, str(RR))
    import common as c
    import fragadj as fa
    import retrain as R
    _fit = R.fit_curves
    R.fit_curves = lambda shortlist, jobs=14: _fit(shortlist, jobs)        # shared machine: 14 processes
    if arm != "sfLEN":
        raise SystemExit(f"unknown arm {arm}")
    loci = pl.read_parquet(SHIPPED / "loci.parquet", columns=["locus_id", "start", "end", "cov_mean_combined_units",
                                                              "bp_per_unit"])
    H = fa.hists()
    R.CACHE = c.WORK / "cache_signal_fixes" / arm
    R.CACHE.mkdir(parents=True, exist_ok=True)
    R._TBL = None
    t0 = time.time()
    tbl = fa.adjust_table(R.train_table(), shift=False)                       # fragADJ2's count (R_MAX 2)
    R._TBL = fx.lengths_table(tbl, fa.hist_for, H["REF"], loci, count=False)  # + fix 2
    print(f"training table adjusted ({time.time() - t0:.0f}s), R_MAX {fa.R_MAX}", flush=True)
    orig = c.load_condition

    def load_adj(kind, sid, depth="full"):
        r = orig(kind, sid, depth)
        if r is None or not fx.has_pairs(r[0]):
            return r
        f = fa.adjust(r[0], fa.hist_for(sid), shift=False)
        geo = fx.Geometry(fa.hist_for(sid), H["REF"], fx.read_length(f))
        return fx.map_lengths(f, geo, fx.lstar_panel(f, loci)), r[1]

    c.load_condition = load_adj
    try:
        d = R.build(arm, [], info=dict(idea="signal fixes 10b", what="fragADJ2 count (R_MAX 2) + fix 2 lengths "
                                       "(quantile map)", r_max=fa.R_MAX, margin_bp=fx.C_MARGIN, l_cap_bp=fx.L_CAP,
                                       reference="pooled T_* (10 people)"))
    finally:
        c.load_condition = orig
    print("built", d, flush=True)


# ------------------------------------------------------------------------------------------------ evaluation
# (model folder, variant name, transform at evaluation)
#   base: "none" | "adj" (fragADJ2's count+shift, fragadj.adjust) | "adj+2" (fragADJ2's count + fix 2 lengths)
#   extras: "+5" read-length conversion first; "+1r" own-length loop (2 iterations; count factor capped at 2)
EVAL = {
    "shipped": [("shipped", "none"), ("shipped+5", "none+5")],
    "fragR0": [("fragR0", "none"), ("fragR0+5", "none+5")],
    "fragADJ2": [("fragADJ2", "adj"), ("fragADJ2+5", "adj+5"), ("fragADJ2+5+1r", "adj+5+1r")],
    "sfLEN": [("sfLEN", "adj+2"), ("sfLEN+5", "adj+2+5"), ("sfLEN+5+1r", "adj+2+5+1r")],
}


def run_sample(job):
    import stage_a as A
    from vntrlen import store
    sys.path.insert(0, str(RR))
    import fragadj as fa
    smp, arms = job
    t0 = time.time()
    feat0 = pl.read_parquet(smp["path"]).sort("locus_id")
    loci = A._W["ship"].loci
    rows = []
    pairs = fx.has_pairs(feat0) and smp["hist"] is not None and float(np.sum(smp["hist"][1])) > 0
    geo = fx.Geometry(smp["hist"], A._W["H"]["REF"], fx.read_length(feat0)) if pairs else None
    Lp = fx.lstar_panel(feat0, loci)
    for arm in arms:
        d = SHIPPED if arm == "shipped" else MODELS / arm
        if not (d / "manifest.json").exists():
            continue
        A._W["ms"] = A._W["ship"] if arm == "shipped" else store.ModelSet(d)
        for name, how in EVAL[arm]:
            f = fx.readlen_fix(feat0, loci) if "+5" in how else feat0
            lengths = how.startswith("adj+2")
            if how.startswith("adj") and pairs and "+1r" in how:
                seen = []

                def predfn(t):
                    e, c = A.predict(t)
                    seen.append(c)
                    return e
                fx.iterate_own_length(f, geo, loci, predfn, n_iter=2, lengths=lengths, cap=fx.COUNT_CAP)
                calls = seen[-1]
            else:
                if how.startswith("adj") and pairs:
                    f = fa.adjust(f, smp["hist"], shift=not lengths)
                    if lengths:
                        f = fx.map_lengths(f, geo, Lp)
                calls = A.predict(f)[1]
            for r in A.score_calls(calls, smp["person"]).iter_rows(named=True):
                rows.append(dict(sample=smp["label"], person=smp["person"], group=smp["group"], kind=smp["kind"],
                                 variant=name, **r))
    A._W["ms"] = A._W["ship"]
    print(smp["label"], round(time.time() - t0), "s", [(r["variant"], round(r["improvement"], 3)) for r in rows
                                                       if r["spread"] == "all"], flush=True)
    return rows


def _init():
    import stage_a as A
    A._init()                          # shipped models from the phase 3 home (set before robust_retrain/common.py
    A._W["ship"] = A._W["ms"]          # changes VNTRLEN_HOME; model folders below are opened by path)


def evaluate(procs: int, arms: list[str], group: str | None):
    import multiprocessing as mp
    import stage_a as A
    for g in ([group] if group else ["design", "held"]):
        S = [s for s in A.samples() if s["group"] == g]
        out = fx.SFW / f"stage_b_{g}.parquet"
        rows = pl.read_parquet(out).to_dicts() if out.exists() else []
        done = {(r["sample"], r["variant"]) for r in rows}
        want = [v for a in arms for v, _ in EVAL[a]]
        S = [s for s in S if not all((s["label"], v) in done for v in want)]
        print(len(S), "samples to score in", g, flush=True)
        jobs = [(s, arms) for s in S]
        with mp.get_context("spawn").Pool(procs, initializer=_init) as pool:
            for i, r in enumerate(pool.imap_unordered(run_sample, jobs)):
                rows += r
                if i % 5 == 4 or i == len(jobs) - 1:
                    pl.DataFrame(rows).write_parquet(out)


def table():
    import stage_a as A
    parts = [pl.read_parquet(fx.SFW / f"stage_b_{g}.parquet") for g in ("design", "held")
             if (fx.SFW / f"stage_b_{g}.parquet").exists()]
    d = pl.concat(parts, how="diagonal_relaxed").unique(["sample", "variant", "spread"], keep="last")
    d.write_csv(A.FIG / "signal_fixes_stage_b.tsv", separator="\t", float_precision=4)
    base = d.filter(pl.col("variant") == "shipped").select("sample", "spread", shipped=pl.col("improvement"))
    d = d.join(base, on=["sample", "spread"]).with_columns(change=pl.col("improvement") - pl.col("shipped"),
                                                           set=pl.col("sample").map_elements(A.setname, pl.Utf8))
    s = (d.group_by("set", "group", "variant", "spread")
         .agg(n_samples=pl.len(), improvement=pl.col("improvement").mean(), change=pl.col("change").mean(),
              worst_change=pl.col("change").min())
         .sort("set", "variant", pl.col("spread").replace_strict(A.SPREADS, list(range(7)))))
    s.write_csv(A.FIG / "signal_fixes_stage_b_summary.tsv", separator="\t", float_precision=4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["train", "eval", "table"])
    ap.add_argument("arm", nargs="?")
    ap.add_argument("--procs", type=int, default=5)
    ap.add_argument("--arms", default="shipped,fragR0,fragADJ2,sfLEN")
    ap.add_argument("--group")
    x = ap.parse_args()
    if x.what == "train":
        train(x.arm)
    elif x.what == "eval":
        evaluate(x.procs, x.arms.split(","), x.group)
    else:
        table()


if __name__ == "__main__":
    main()

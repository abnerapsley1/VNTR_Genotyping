"""Diagnosis for tuning attempt 4: real vs simulated fragment counts by fragment GC, including the extreme-GC
fragments the GC model learned from random windows hardly sees (the learned weights are only filled in
beyond ~80% GC).  The real and simulated data come from the same genome, so the real/simulated ratio of
fragments per GC level is directly the correction the simulator's GC weights need.

Fragments = properly paired, primary, non-duplicate pairs, counted once (at the read with positive TLEN),
GC over the reference span.  Windows: random autosomal windows plus every catalogue repeat +/- 1 kb.

    python frag_gc.py HG00514 [--tag standard]                         (vntrlen env)
-> work/simulation/scores/frag_gc_<sid>_<tag>.tsv  (gc percent, real, sim, ratio scaled to the totals)
"""
from __future__ import annotations

import argparse
import random
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import polars as pl
import pysam

from common import CRAM, REF, WORK

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def _count(args):
    path, wins = args
    ref = pysam.FastaFile(str(REF))
    out = np.zeros(101, dtype=np.int64)
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a:
        for c, s, e in wins:
            seq = ref.fetch(c, max(0, s - 1500), e + 1500).upper()
            off = max(0, s - 1500)
            gcc = np.concatenate([[0], np.cumsum([ch in "GC" for ch in seq])])
            for r in a.fetch(c, s, e):
                if (not r.is_proper_pair or r.is_secondary or r.is_supplementary or r.is_duplicate
                        or r.template_length <= 0 or not (s <= r.reference_start < e)):
                    continue
                lo, hi = r.reference_start - off, r.reference_start + r.template_length - off
                if hi > len(seq) or hi - lo < 50:
                    continue
                out[int(round(100 * (gcc[hi] - gcc[lo]) / (hi - lo)))] += 1
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("sample")
    ap.add_argument("--tag", default="standard")
    ap.add_argument("--windows", type=int, default=1500)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    ref = pysam.FastaFile(str(REF))
    lens = {c: ref.get_reference_length(c) for c in AUTOSOMES}
    rng = random.Random(31)
    tot = sum(lens.values())
    wins = []
    while len(wins) < a.windows:
        x = rng.randrange(tot)
        for c in AUTOSOMES:
            if x < lens[c]:
                if x + 20_000 < lens[c]:
                    wins.append((c, x, x + 20_000))
                break
            x -= lens[c]
    cat = pl.read_parquet(WORK / "features" / "real" / f"{a.sample}.shipped_GRCh38_v1.features.parquet",
                          columns=["chrom", "array_start0", "array_end0"]).drop_nulls()
    rep = [(c, int(s) - 1000, int(e) + 1000) for c, s, e in cat.filter(pl.col("chrom").is_in(AUTOSOMES)).iter_rows()]
    res = {}
    for kind, ws in (("random", wins), ("repeats", rep)):
        chunks = [ws[i:i + 50] for i in range(0, len(ws), 50)]
        for src, p in (("real", CRAM / f"{a.sample}.cram"), ("sim", WORK / "cram" / a.tag / f"{a.sample}.cram")):
            with ProcessPoolExecutor(a.workers) as ex:
                res[(kind, src)] = sum(ex.map(_count, [(str(p), ch) for ch in chunks]))
    rows = []
    for kind in ("random", "repeats"):
        r, s = res[(kind, "real")], res[(kind, "sim")]
        for g in range(101):
            rows.append(dict(windows=kind, gc=g, real=int(r[g]), sim=int(s[g]),
                             ratio=(r[g] / r.sum()) / (s[g] / s.sum()) if s[g] else None))
    d = pl.DataFrame(rows)
    out = WORK / "scores" / f"frag_gc_{a.sample}_{a.tag}.tsv"
    d.write_csv(out, separator="\t", float_precision=4)
    with pl.Config(tbl_rows=120, float_precision=3):
        print(d.with_columns(b=(pl.col("gc") // 5) * 5).group_by("windows", "b")
              .agg(pl.col("real", "sim").sum()).sort("windows", "b")
              .with_columns(ratio=(pl.col("real") / pl.col("real").sum().over("windows"))
                            / (pl.col("sim") / pl.col("sim").sum().over("windows"))))


if __name__ == "__main__":
    main()

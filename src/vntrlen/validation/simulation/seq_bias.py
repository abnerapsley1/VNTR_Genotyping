"""Diagnosis for tuning attempt 4: how real Illumina coverage depends on the read's own sequence, genome-wide.

Over random autosomal windows, every primary, non-duplicate mapped read of the real and the simulated CRAM is
counted in a cell of features computed from the REFERENCE sequence it covers, in the orientation it was
sequenced (so real and simulated reads are described identically, errors aside):
  gc     G+C share of the 150 bases (10 bins)
  cplx   distinct 4-mers among the 147 in the read (low = low-complexity / tandem repeat) (bins)
  grun   longest run of G in the read as sequenced (2-colour chemistry: G is 'no light')  (bins)
  crun   longest run of C
Also per cell: mismatches per kb (NM minus indel bases), soft-clipped bp per read, MAPQ-0 share.
The real/simulated read ratio per cell (after scaling to the same total) shows where real coverage is lost.

    python seq_bias.py measure HG00514 [--tag standard] [--windows 400] [--wbp 25000]     (vntrlen env)
-> work/simulation/scores/seq_bias_<sid>_<tag>.parquet (cells x source)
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
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
GC_EDGES = np.arange(0.1, 1.0, 0.1)
CPLX_EDGES = [60, 90, 110, 125, 135]
RUN_EDGES = [4, 6, 8, 11]


def maxrun(s: str, b: str) -> int:
    best = cur = 0
    for ch in s:
        cur = cur + 1 if ch == b else 0
        if cur > best:
            best = cur
    return best


def features(seq: str) -> tuple[int, int, int, int]:
    n = len(seq)
    gc = (seq.count("G") + seq.count("C")) / max(1, n)
    k = len({seq[i:i + 4] for i in range(n - 3)})
    return (int(np.searchsorted(GC_EDGES, gc, side="right")), int(np.searchsorted(CPLX_EDGES, k, side="right")),
            int(np.searchsorted(RUN_EDGES, maxrun(seq, "G"), side="right")),
            int(np.searchsorted(RUN_EDGES, maxrun(seq, "C"), side="right")))


def _window(args):
    path, c, s, e = args
    ref = pysam.FastaFile(str(REF))
    rseq = ref.fetch(c, max(0, s - 200), e + 200).upper()
    off = max(0, s - 200)
    acc: dict[tuple, list] = {}
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a:
        for r in a.fetch(c, s, e):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            # count each read once, at its 5' end, if that lies inside the window
            five = r.reference_end - 1 if r.is_reverse else r.reference_start
            if not (s <= five < e):
                continue
            L = r.query_length or 150
            if r.is_reverse:
                lo = five - L + 1
                seq = rseq[lo - off:five + 1 - off].translate(COMP)[::-1]
            else:
                seq = rseq[five - off:five + L - off]
            if len(seq) < L or "N" in seq:
                continue
            key = features(seq)
            ct = r.cigartuples
            ind = sum(n for op, n in ct if op in (1, 2))
            v = acc.setdefault(key, [0, 0, 0, 0, 0])
            v[0] += 1
            v[1] += r.query_alignment_length
            v[2] += r.get_tag("NM") - ind
            v[3] += sum(n for op, n in ct if op == 4)
            v[4] += r.mapping_quality == 0
    return [(*k, *v) for k, v in acc.items()]


def measure(sid: str, tag: str, n_win: int, wbp: int, workers: int) -> None:
    ref = pysam.FastaFile(str(REF))
    lens = {c: ref.get_reference_length(c) for c in AUTOSOMES}
    rng = random.Random(23)
    tot = sum(lens.values())
    wins = []
    while len(wins) < n_win:
        x = rng.randrange(tot)
        for c in AUTOSOMES:
            if x < lens[c]:
                if x + wbp < lens[c]:
                    wins.append((c, x, x + wbp))
                break
            x -= lens[c]
    parts = []
    for src, p in (("real", CRAM / f"{sid}.cram"), ("sim", WORK / "cram" / tag / f"{sid}.cram")):
        with ProcessPoolExecutor(workers) as ex:
            rows = [r for part in ex.map(_window, [(str(p), *w) for w in wins]) for r in part]
        d = pl.DataFrame(rows, schema=["gc", "cplx", "grun", "crun", "reads", "aligned_bp", "mm", "clip_bp", "mq0"],
                         orient="row")
        parts.append(d.group_by("gc", "cplx", "grun", "crun").sum().with_columns(source=pl.lit(src)))
    out = WORK / "scores" / f"seq_bias_{sid}_{tag}.parquet"
    pl.concat(parts).write_parquet(out)
    print("->", out)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["measure"])
    ap.add_argument("sample")
    ap.add_argument("--tag", default="standard")
    ap.add_argument("--windows", type=int, default=400)
    ap.add_argument("--wbp", type=int, default=25_000)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    measure(a.sample, a.tag, a.windows, a.wbp, a.workers)


if __name__ == "__main__":
    main()

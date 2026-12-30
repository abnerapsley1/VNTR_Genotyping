"""Phase 1b: GC content of wide windows around each repeat (+/- 2, 10, 50, 200 kb), from GRCh38 in 1 kb bins.
    python regional_gc.py              (vntr_analysis env)  -> work/simulation/compare/regional_gc.parquet
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl
import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import REF, WORK  # noqa: E402

OUT = WORK / "compare"
HALF = {"gc_2kb": 2, "gc_10kb": 10, "gc_50kb": 50, "gc_200kb": 200}


def main() -> None:
    L = pl.read_parquet(OUT / "repeat_traits.parquet", columns=["locus_id", "chrom", "start", "end"])
    fa = pysam.FastaFile(str(REF))
    parts = []
    for c, g in L.group_by("chrom"):
        c = c[0]
        s = np.frombuffer(fa.fetch(c).upper().encode(), dtype=np.uint8)
        nb = len(s) // 1000 + 1
        pad = np.zeros(nb * 1000, dtype=np.uint8)
        pad[:len(s)] = s
        b = pad.reshape(nb, 1000)
        gcb = ((b == 71) | (b == 67)).sum(1).astype(float)
        acgt = gcb + ((b == 65) | (b == 84)).sum(1)
        cg, ca = np.r_[0, np.cumsum(gcb)], np.r_[0, np.cumsum(acgt)]
        mid = ((g["start"].to_numpy() + g["end"].to_numpy()) // 2000).astype(int)
        cols = {"locus_id": g["locus_id"]}
        for k, h in HALF.items():
            lo, hi = np.clip(mid - h, 0, nb), np.clip(mid + h + 1, 0, nb)
            n = ca[hi] - ca[lo]
            cols[k] = np.where(n > 0, (cg[hi] - cg[lo]) / np.maximum(n, 1), np.nan)
            cols[f"called_{k}"] = n / ((hi - lo) * 1000)
        parts.append(pl.DataFrame(cols))
    d = pl.concat(parts)
    d.write_parquet(OUT / "regional_gc.parquet")
    print(d.describe())


if __name__ == "__main__":
    main()

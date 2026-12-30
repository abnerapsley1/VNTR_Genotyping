"""Phase 1b: how much of a repeat-by-repeat difference is plain counting chance?

For a random sample of catalogue repeats, the reads overlapping the repeat (MAPQ >= 20, primary, not duplicate,
as vntrlen's d20 depth) and the reads lying fully inside it are counted in two halves of the same CRAM, split by
a hash of the read name (both reads of a pair go to the same half, as in real sampling of fragments).  The
spread of log(half A / half B) across repeats, compared with the simple counting-chance (Poisson) value
1/A + 1/B, gives the extra-spread factor to apply to the Poisson noise estimate.

    python noise_check.py [--n 3000]                    (vntr_analysis env python)
-> work/simulation/compare/noise_split_half.tsv  (one row per CRAM x signal: Poisson-predicted and observed spread)
   work/simulation/compare/noise_split_half_by_repeat.parquet
"""
from __future__ import annotations

import argparse
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl
import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import CRAM, REF, WORK  # noqa: E402

OUT = WORK / "compare"
CRAMS = {"real": CRAM / "HG00514.cram", "sim4": WORK / "cram" / "seq4" / "HG00514.cram",
         "sim1": WORK / "cram" / "standard" / "HG00514.cram"}


def count(args):
    path, rows = args
    out = []
    with pysam.AlignmentFile(str(path), reference_filename=str(REF)) as f:
        for lid, c, s, e in rows:
            n = np.zeros((2, 2), dtype=int)      # [half, (overlap, inside)]
            for a in f.fetch(c, s, e):
                if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate or a.mapping_quality < 20:
                    continue
                h = zlib.crc32(a.query_name.encode()) & 1
                n[h, 0] += 1
                if a.reference_start >= s and a.reference_end <= e:
                    n[h, 1] += 1
            out.append((lid, int(n[0, 0]), int(n[1, 0]), int(n[0, 1]), int(n[1, 1])))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=3000)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    L = pl.read_parquet(OUT / "repeat_traits.parquet", columns=["locus_id", "chrom", "start", "end"])
    L = L.filter(pl.col("chrom").str.contains(r"^chr[0-9]+$")).sample(a.n, seed=1).sort("chrom", "start")
    rows = list(L.iter_rows())
    chunks = [rows[i::a.workers] for i in range(a.workers)]
    recs, by = [], []
    for name, path in CRAMS.items():
        if not path.exists():
            continue
        with ProcessPoolExecutor(a.workers) as ex:
            res = [r for part in ex.map(count, [(path, ch) for ch in chunks]) for r in part]
        d = pl.DataFrame(res, schema=["locus_id", "ov_a", "ov_b", "in_a", "in_b"], orient="row")
        by.append(d.with_columns(cram=pl.lit(name)))
        for sig, (x, y) in {"overlapping reads (depth)": ("ov_a", "ov_b"), "reads inside": ("in_a", "in_b")}.items():
            for lo, hi in [(0, 10**9), (5, 20), (20, 50), (50, 200), (200, 10**9)]:
                t = d.filter(((pl.col(x) + pl.col(y)) >= lo) & ((pl.col(x) + pl.col(y)) < hi) & (pl.col(x) + pl.col(y) > 0))
                if t.height < 30:
                    continue
                A, B = t[x].to_numpy() + 1.0, t[y].to_numpy() + 1.0
                lr = np.log(A / B)
                obs = float(np.var(lr))
                pois = float(np.mean(1 / A + 1 / B))
                recs.append(dict(cram=name, signal=sig, total_reads_from=lo, total_reads_to=hi, n_repeats=t.height,
                                 observed_var=obs, poisson_var=pois, extra_spread_factor=obs / pois))
        print(name, "done", flush=True)
    r = pl.DataFrame(recs)
    r.write_csv(OUT / "noise_split_half.tsv", separator="\t", float_precision=4)
    pl.concat(by).write_parquet(OUT / "noise_split_half_by_repeat.parquet")
    with pl.Config(tbl_rows=60, tbl_width_chars=200):
        print(r)


if __name__ == "__main__":
    main()

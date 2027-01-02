"""Section 10a step 2a: each dataset's full fragment-length histogram (5 bp bins, 0-3,000 bp), from read1 of
properly paired, primary, MAPQ >= 30 pairs starting in the same 800 ordinary (non-repeat) windows as
section 8 step 1 (`variables/phase3_errors.py`).  Datasets: the deep region copies on disk (N2, N5, P2, P5,
ES2, EL2, ES5, EL5, W2), the Google 30x A0/C0 (kept platform reads) and the 10 training people of
`training_lab_errors.py` (read remotely).  Random thinning does not change the histogram, so the `eq`/`f49`
copies share their source's histogram; the chosen-pairs copies' histograms are the source histogram times the
pair-keeping weight (plan.json), computed in physics_check.py.

    python fraghist.py [--procs 6]        (vntrlen env python)
-> work/fragment_features/fraghist.parquet   (dataset, bin_lo, n)
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import sys
from pathlib import Path

import numpy as np
import polars as pl
import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "variables"))
import phase3 as p3  # noqa: E402
import phase3_errors as pe  # noqa: E402
import training_lab_errors as tl  # noqa: E402

OUT = HERE.parent / "work" / "fragment_features"
BIN, MAXF = 5, 3000


def sources() -> dict[str, str]:
    d = {}
    for s in ("N2", "N5", "P2", "P5", "ES2", "EL2", "ES5", "EL5", "W2"):
        d[s] = str(p3.orig_path(s))
    for k in ("A0", "C0"):
        d[k] = str(pe.KEEP / f"{k}.cram")
    for r in tl.training_people().iter_rows(named=True):
        d[f"T_{r['sample_id']}"] = r["short_read_url"]
    return d


def hist(item):
    name, path = item
    h = np.zeros(MAXF // BIN + 1, dtype=np.int64)
    mode = "rc" if path.endswith(".cram") else "rb"
    with pysam.AlignmentFile(path, mode, reference_filename=str(p3.REF)) as a:
        for c, s, e in pe.windows():
            for r in a.fetch(c, s, e):
                if (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or not r.is_paired
                        or not r.is_proper_pair or not r.is_read1 or r.mapping_quality < 30
                        or r.reference_start < s):
                    continue
                t = abs(r.template_length or 0)
                if 0 < t <= MAXF:
                    h[t // BIN] += 1
    return name, h


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=6)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    pe.windows()
    items = list(sources().items())
    with mp.get_context("spawn").Pool(a.procs) as pool:
        res = pool.map(hist, items, chunksize=1)
    pl.DataFrame([dict(dataset=n, bin_lo=i * BIN, n=int(v)) for n, h in res for i, v in enumerate(h)]).write_parquet(
        OUT / "fraghist.parquet")
    for n, h in res:
        c = np.cumsum(h) / h.sum()
        print(n, int(h.sum()), "median", BIN * int(np.searchsorted(c, 0.5)))


if __name__ == "__main__":
    main()

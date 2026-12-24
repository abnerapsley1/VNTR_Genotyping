"""Idea 3 inputs: read signals of the training people whose full CRAMs are held locally
(35 of the 212; data/Benchmark/cram), thinned to lower depth.

Thinning is the depth test's (validation/run_depth.py): a hash of the read name keeps a fixed
share of read pairs, share = target depth / the person's measured depth, but with seed 2 (the
test and interval-group runs used seed 1; a different seed keeps the training copies independent
of the evaluation thinning).  Extraction is vntrlen's own (vntrlen.extract), into the isolated
VNTRLEN_HOME of this experiment (src/vntrlen/validation/work/robust_retrain/home).

Depth-major (10x first, then 5x, then 20x); several runners can share the queue (lock files).
(2026-12-24: 20x was dropped -- its lock files were created by hand -- to free the machine for the
"shortlib" copies below; 20x is close to full depth, where the shipped models already work.)

"shortlib" (pseudo-depth): a shorter-fragment library made from the same reads.  A read pair is kept
when the hash of its name (seed 3) falls below w(|insert size|) = min(1, exp(-LAMBDA (|tlen| - TREF))),
so long fragments are kept less often: the library's median insert moves from ~440 bp (1000 Genomes
NYGC) to ~380 bp, as in most of the other-lab datasets (A0 379, C0 365, E 359; A1/A2/F 300-330), and
depth falls to ~13x.  Pairs without an insert size (mate unmapped or on another chromosome) are kept
with the probability of a median-size pair, so their share stays as before.  vntrlen's own extraction
code reads through this filter (the sample profile, e.g. insert size, is measured through it too).

    python extract_train_thinned.py [--workers 12] [--depths 10 5 20 shortlib] [--reverse]
-> <WORK>/home/cache/features[_shortlib]/<sid>.<key>.features.parquet, <WORK>/thinned_log.tsv
"""
from __future__ import annotations

import argparse
import os
import time

import common as c
from vntrlen import extract, paths

SEED = 2
LAMBDA, TREF, SHORT_SEED = 0.006, 250.0, 3
SHORTLIB_DIR = c.WORK / "home" / "cache" / "features_shortlib"


class _ShortLibrary(extract._Downsampled):
    """Keeps a read pair with a probability that falls with its insert size (see module doc)."""

    def fetch(self, *a, **kw):
        import math
        import zlib
        salt = self._salt
        w0 = math.exp(-LAMBDA * (440.0 - TREF))
        for r in self._aln.fetch(*a, **kw):
            t = abs(r.template_length)
            w = w0 if t == 0 else min(1.0, math.exp(-LAMBDA * (t - TREF)))
            if zlib.crc32(salt + r.query_name.encode()) < w * 2 ** 32:
                yield r


def local_train_people() -> list[str]:
    return [s for s in c.people("train") if (c.CRAM / f"{s}.cram").exists()]


def run_shortlib(sid: str, workers: int) -> str:
    extract._Downsampled = _ShortLibrary          # this process (and its forked workers) only
    os.environ[extract.DOWNSAMPLE_ENV] = f"0.5:{SHORT_SEED}"   # any share < 1 switches the filter on
    extract.extract_sample(sid, str(c.CRAM / f"{sid}.cram"), str(c.REF), c.targets(), True, SHORTLIB_DIR, workers)
    return "shortlib"


def run_one(sid: str, depth: str, workers: int) -> str:
    if depth == "shortlib":
        return run_shortlib(sid, workers)
    frac = min(1.0, float(depth) / c.measured_depth(sid))
    os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{SEED}"
    aln = str(c.CRAM / f"{sid}.cram")
    paired = True     # all 1000 Genomes NYGC CRAMs are paired-end
    extract.extract_sample(sid, aln, str(c.REF), c.targets(), paired, paths.cache_dir() / "features", workers)
    return f"{frac:.4f}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--depths", nargs="+", default=["10", "5", "20"])
    ap.add_argument("--reverse", action="store_true")
    a = ap.parse_args()
    lockdir = c.WORK / "thinned_locks"
    lockdir.mkdir(parents=True, exist_ok=True)
    log = c.WORK / "thinned_log.tsv"
    if not log.exists():
        log.write_text("depth\tsample_id\tfraction\tseconds\tstatus\n")
    ppl = local_train_people()
    print(f"{len(ppl)} training people with local CRAMs", flush=True)
    for d in a.depths:
        for sid in (ppl[::-1] if a.reverse else ppl):
            try:
                os.close(os.open(lockdir / f"{d}_{sid}", os.O_CREAT | os.O_EXCL))
            except FileExistsError:
                continue
            t0, status, frac = time.time(), "ok", ""
            try:
                frac = run_one(sid, d, a.workers)
            except Exception as exc:  # noqa: BLE001
                status = f"error:{type(exc).__name__}:{exc}"[:200]
            with open(log, "a") as fh:
                fh.write(f"{d}\t{sid}\t{frac}\t{time.time() - t0:.0f}\t{status}\n")
            print(f"{time.strftime('%F %T')} {d}x {sid} {status}", flush=True)


if __name__ == "__main__":
    main()

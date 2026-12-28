"""Coverage factor k for simulate.py.  NEAT's coverage is raw read coverage over every assembly base;
the person's real depth is vntrlen's / the research pipeline's median MAPQ>=20, non-duplicate depth
over random 2 kb autosomal windows.  To relate the two cheaply, GRCh38 chr20 (one copy) is simulated
with the person's learned models at coverage C = the real median depth, aligned the vntrlen way, and
the same depth measure is taken over 400 random chr20 windows on the simulated CRAM.  NEAT scales the
GC weights to average 1 over the simulated sequence (here chr20 alone), so chr20 here stands for an
average stretch of genome: k = the person's real genome-wide median depth / simulated chr20 median.
(The real chr20 median is also measured, for the record; real chr20 sits ~3% above the genome median
because it is GC-rich, which the whole-genome simulation reproduces through the GC model, so it is not
the right target.)

    python calibrate.py HG00514 [--threads 24]       (vntrlen env python)
-> work/simulation/calibration/<sample>.json
"""
from __future__ import annotations

import argparse
import json
import os
import random
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pysam

from common import CRAM, PKG, REF, SIM, VNTRLEN_ENV, WORK, log, real_depth, sh
from simulate import neat_config

HERE = Path(__file__).resolve().parent
OUT = WORK / "calibration"


def window_depths(path: Path, chrom: str = "chr20", n: int = 400, wbp: int = 2000, seed: int = 7) -> np.ndarray:
    rng = random.Random(seed)
    with pysam.AlignmentFile(str(path), "rc", reference_filename=str(REF)) as a:
        L = a.get_reference_length(chrom)
        wins = sorted(rng.randint(0, L - wbp - 1) for _ in range(n))
        out = []
        for s in wins:
            cov = np.zeros(wbp + 1, dtype=np.int32)
            for r in a.fetch(chrom, s, s + wbp):
                if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                    continue
                if (r.mapping_quality or 0) >= 20:
                    for bs, be in r.get_blocks():
                        lo, hi = max(bs, s) - s, min(be, s + wbp) - s
                        if hi > lo:
                            cov[lo] += 1
                            cov[hi] -= 1
            out.append(np.cumsum(cov[:wbp]).mean())
    return np.array(out)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("sample")
    ap.add_argument("--threads", type=int, default=24)
    a = ap.parse_args()
    sid = a.sample
    OUT.mkdir(parents=True, exist_ok=True)
    run = WORK / "tmp" / f"calib_{sid}"
    run.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    fa = run / "chr20.fa"
    if not fa.exists():
        sh(f"{SIM}/samtools faidx {REF} chr20 > {fa} && {SIM}/samtools faidx {fa}")
    C = real_depth(sid)
    (run / "config.yml").write_text(neat_config(fa, sid, C, 20, a.threads, WORK / "models" / sid))
    if not (run / "out" / "c_r1.fastq.gz").exists():
        env = dict(os.environ, PYTHONPATH=str(HERE), PATH=f"{SIM}:{os.environ['PATH']}")
        sh(f"cd {run} && {SIM}/neat --log-name {run}/neat.log read-simulator -c config.yml -o {run}/out -p c "
           f"> {run}/stdout.log 2>&1", env=env)
    sys.path.insert(0, str(PKG))
    from vntrlen import align as al
    os.environ["PATH"] = f"{VNTRLEN_ENV}:{os.environ['PATH']}"
    cram = run / "c.cram"
    if not cram.exists():
        al._bwa_to_cram(sid, f"{run}/out/c_r1.fastq.gz {run}/out/c_r2.fastq.gz", "", str(REF), cram, a.threads)
    sim = window_depths(cram)
    real = window_depths(CRAM / f"{sid}.cram")
    res = dict(sample_id=sid, neat_coverage=C, real_genome_median=C, real_chr20_median=float(np.median(real)),
               sim_chr20_median=float(np.median(sim)), k=float(C / np.median(sim)),
               seconds=round(time.time() - t0))
    (OUT / f"{sid}.json").write_text(json.dumps(res, indent=1))
    log(json.dumps(res))
    shutil.rmtree(run)


if __name__ == "__main__":
    main()

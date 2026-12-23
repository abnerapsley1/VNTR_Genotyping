"""Test 1 (read depth) for GangSTR and danbing-tk: the 52 test people thinned to 20/15/10/5x with
exactly the read pairs vntrlen kept (src/vntrlen/validation/run_depth.py: fraction = target /
the person's measured median depth, pair kept when crc32("1" + read name) < fraction x 2^32).

  gangstr  region BAM (repeats +/- 5 kb) of the person's CRAM, thinned by crcthin, then GangSTR
           with run_gangstr.py settings.        -> work/robustness/gangstr/depth/<d>/<sample>.tsv
  danbing  the person's CRAM as name-collated FASTQ (as run_danbing_290.py), thinned by crcthin into
           one FIFO per depth, each read by its own danbing-tk align (same flags), so one pass over
           the CRAM serves all depths.      -> work/robustness/danbing/depth/<d>/<sample>.tr.kmers
           + <sample>.depth.json: the research pipeline's genome-wide MAPQ>=20 depth on the thinned reads

`full` (fraction 1) is for the sanity check that reruns reproduce the existing calls.

    python run_depth_tools.py gangstr [--people ...] [--depths 20 15 10 5] [--jobs 8]
    python run_depth_tools.py danbing [--people ...] [--depths 20 15 10 5]
"""
from __future__ import annotations

import argparse
import json
import os
import random
import shutil
import subprocess
import time
from pathlib import Path

import polars as pl

from common import (CRAM, CRCTHIN, DANBING, REF, RPGG, SAMTOOLS, W, genome_depth, infer_sex, log, run_gangstr,
                    sh, thin_to_bams, write_json)

PIPE = Path(__file__).resolve().parents[2] / "VNTR_AbsoluteGenotyping" / "work"
MEMBUF = Path(__file__).resolve().parent / "membuf"   # decouples the depths (see membuf.c)
TMP = Path("/dev/shm/robust_tmp")


def test_people() -> list[str]:
    s = pl.read_parquet(PIPE / "model" / "sample_split.parquet")
    return sorted(s.filter(pl.col("fold") == "test")["sample_id"])


def danbing_people() -> list[str]:
    return sorted(random.Random(1).sample(test_people(), 20))


def fraction(sid: str, d: str) -> float:
    if d == "full":
        return 1.0
    md = json.load(open(PIPE / "features" / f"{sid}.nuisance.json"))["depth_median"]
    return min(1.0, float(d) / md)


def gangstr(sid: str, depths: list[str], jobs: int) -> None:
    out = {d: W / "gangstr" / "depth" / d / f"{sid}.tsv" for d in depths}
    todo = [d for d in depths if not out[d].exists()]
    if not todo:
        return
    tmp = Path("/dev/shm/robust_gs") / f"depth_{sid}"     # in memory: the disk is shared with the platform downloads
    tmp.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    thin_to_bams(str(CRAM / f"{sid}.cram"), {d: fraction(sid, d) for d in todo}, tmp)
    sex = infer_sex(str(CRAM / f"{sid}.cram"))
    for d in todo:
        out[d].parent.mkdir(parents=True, exist_ok=True)
        n = run_gangstr(tmp / f"{d}.bam", sid, sex, out[d], jobs)
        log(f"gangstr depth={d} {sid} sex={sex} {n:,} records")
    shutil.rmtree(tmp)
    log(f"gangstr {sid} done in {time.time() - t0:.0f}s")


THREADS = {"full": 16, "20": 7, "15": 5, "10": 3, "5": 2}


def danbing(sid: str, depths: list[str]) -> None:
    out = {d: W / "danbing" / "depth" / d / sid for d in depths}
    todo = [d for d in depths if not Path(f"{out[d]}.done").exists()]
    if not todo:
        return
    t0 = time.time()
    TMP.mkdir(parents=True, exist_ok=True)
    fifo = {}
    for d in todo:
        out[d].parent.mkdir(parents=True, exist_ok=True)
        fifo[d] = TMP / f"{sid}.{d}.fq"
        if fifo[d].exists():
            fifo[d].unlink()
        os.mkfifo(fifo[d])
    procs = [subprocess.Popen(["bash", "-c", f"{MEMBUF} 4 < {fifo[d]} | {DANBING} -gc 85 3 -kf 4 1 -cth 45 -k 21 -qs {RPGG} -fq /dev/stdin "
                               f"-p {THREADS[d]} -o {out[d]} > /dev/null 2> {out[d]}.log"], start_new_session=True)
             for d in todo]
    args = " ".join(f"{fraction(sid, d)!r} {fifo[d]}" for d in todo)
    try:
        sh(f"{SAMTOOLS} collate -f -r 2000000 -@2 -u -O --reference {REF} {CRAM / (sid + '.cram')} {TMP / sid} | "
           f"{SAMTOOLS} fastq -n - 2>/dev/null | {CRCTHIN} fastq 1 {args}")
        for p in procs:
            if p.wait() != 0:
                raise RuntimeError(f"danbing-tk failed for {sid}")
    except Exception:
        for p in procs:              # no orphaned danbing-tk runs (20 GB each) waiting on a dead FIFO
            try:
                os.killpg(p.pid, 15)
            except ProcessLookupError:
                pass
        for f in TMP.glob(f"{sid}*"):
            f.unlink()
        raise
    for d in todo:
        fifo[d].unlink()
        write_json(Path(f"{out[d]}.depth.json"), dict(fraction=fraction(sid, d),
                                                     **genome_depth(str(CRAM / f"{sid}.cram"), fraction(sid, d))))
        Path(f"{out[d]}.done").write_text(f"{time.time() - t0:.0f}\n")
    log(f"danbing {sid} depths {','.join(todo)} done in {time.time() - t0:.0f}s")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("tool", choices=["gangstr", "danbing"])
    ap.add_argument("--people", nargs="+")
    ap.add_argument("--depths", nargs="+", default=["20", "15", "10", "5"])
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    # GangSTR: danbing-tk's 20 first (the like-for-like set), then the other 32
    people = a.people or ((danbing_people() + [p for p in test_people() if p not in danbing_people()])
                          if a.tool == "gangstr" else danbing_people())
    for sid in people:
        try:
            gangstr(sid, a.depths, a.jobs) if a.tool == "gangstr" else danbing(sid, a.depths)
        except Exception as exc:  # noqa: BLE001
            log(f"{a.tool} {sid} FAILED: {exc}")


if __name__ == "__main__":
    main()

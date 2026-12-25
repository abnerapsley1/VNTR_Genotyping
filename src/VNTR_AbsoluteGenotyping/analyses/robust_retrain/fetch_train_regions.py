"""Idea 3, round 2: repeat-regions-only copies of more training people (1000 Genomes NYGC 30x).

As validation/fetch_pi_regions.py: each person's full CRAM is downloaded from the public AWS mirror
(URL in config/samples.tsv), cut to the catalogue repeats +/- pad plus vntrlen's depth windows (the
same regions file, data/Benchmark/cram_pi/regions.bed, read only), indexed, and the full file
deleted.

The cut copy is kept as BAM (fast level-1 compression), not CRAM: reading many small regions from
BAM was ~20x faster than from CRAM (tested 2026-12-24), and vntrlen reads no tags that CRAM and BAM
could store differently (the reads are the same).  Downloads and cut copies are transient and live
on a fast local disk ($RR_READS; default <WORK>/reads): with many streams at once the /data disk
(a single hard drive) was the bottleneck.  A cut copy is deleted once its signals are extracted
(extract_train_copies.py), so at most --max-pending of them exist at a time.

People: training fold (sample_split 'train') without a local full CRAM (the 35 in data/Benchmark/cram
were used in round 1), in a fixed random order (seed 20261224), so any prefix is a random subset.
--local: the 35 instead, cut from their full CRAMs in data/Benchmark/cram (read only, kept).
Region CRAMs left in <WORK>/reads by the first version of this script are converted and deleted.

    RR_READS=/fast/dir python fetch_train_regions.py [--workers 4] [--max 130] [--local]
-> $RR_READS/<sid>.bam(.bai); <WORK>/reads/fetch_log.tsv
"""
from __future__ import annotations

import argparse
import os
import random
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import common as c

LOGDIR = c.WORK / "reads"                                   # logs, done markers (small)
FAST = Path(os.environ.get("RR_READS", str(LOGDIR)))        # transient reads
BED = c.CRAM_PI / "regions.bed"
SAMPLES = c.RESEARCH / "config" / "samples.tsv"


def order() -> list[str]:
    ppl = [s for s in c.people("train") if not (c.CRAM / f"{s}.cram").exists()]
    random.Random(20261224).shuffle(ppl)
    return ppl


def urls() -> dict[str, str]:
    out = {}
    for line in open(SAMPLES):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) > 3 and f[3].startswith("http"):
            out[f[0]] = f[3]
    return out


def sh(cmd: str) -> None:
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def done_marker(sid: str) -> Path:
    return LOGDIR / "done" / sid          # written by the extractor once all copies are made


def fetch(sid: str, url: str, log: Path, max_pending: int, min_free_tb: float) -> None:
    dest = FAST / f"{sid}.bam"
    if (FAST / f"{sid}.bam.bai").exists() or done_marker(sid).exists():
        return
    while (len(list(FAST.glob("*.bam.bai"))) >= max_pending
           or shutil.disk_usage(FAST).free / 1e12 < min_free_tb):
        time.sleep(30)
    t = time.time()
    tmp = FAST / "tmp" / sid
    tmp.mkdir(parents=True, exist_ok=True)
    old = LOGDIR / f"{sid}.cram"           # a region CRAM from the first version
    try:
        if old.exists() and (LOGDIR / f"{sid}.cram.crai").exists():
            src, region = old, ""
        elif url.startswith("http"):
            sh(f"curl -sS --retry 5 -o {tmp}/full.cram {url} && curl -sS --retry 5 -o {tmp}/full.cram.crai {url}.crai")
            src, region = tmp / "full.cram", f"-M -L {BED}"
        else:                               # --local: full CRAM in data/Benchmark/cram (read only)
            src, region = url, f"-M -L {BED}"
        sh(f"samtools view -@4 -b -1 {region} --reference {c.REF} -o {dest}.part {src}")
        sh(f"samtools index -@4 -b {dest}.part -o {dest}.bai.part")
        (FAST / f"{sid}.bam.part").rename(dest)
        (FAST / f"{sid}.bam.bai.part").rename(FAST / f"{sid}.bam.bai")
        if src == old:
            old.unlink()
            (LOGDIR / f"{sid}.cram.crai").unlink()
        status = "ok"
    except subprocess.CalledProcessError as e:
        status = f"failed:{e.returncode}"
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    with open(log, "a") as fh:
        size = dest.stat().st_size / 1e9 if dest.exists() else 0
        fh.write(f"{sid}\t{status}\t{size:.2f}\t{time.time() - t:.0f}\t{time.strftime('%F %T')}\n")
    print(f"{time.strftime('%F %T')} {sid} {status}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--max", type=int, default=130)
    ap.add_argument("--max-pending", type=int, default=8)
    ap.add_argument("--min-free-tb", type=float, default=0.3)
    ap.add_argument("--local", action="store_true")
    a = ap.parse_args()
    (LOGDIR / "done").mkdir(parents=True, exist_ok=True)
    FAST.mkdir(parents=True, exist_ok=True)
    log = LOGDIR / "fetch_log.tsv"
    if not log.exists():
        log.write_text("sample_id\tstatus\tgb\tseconds\tfinished\n")
    if a.local:
        ppl = [s for s in c.people("train") if (c.CRAM / f"{s}.cram").exists()]
        u = {s: str(c.CRAM / f"{s}.cram") for s in ppl}
    else:
        u = urls()
        ppl = order()[: a.max]
        missing = [p for p in ppl if p not in u]
        if missing:
            raise SystemExit(f"no URL for {missing}")
        # region CRAMs already cut by the first version go first
        ppl = sorted(ppl, key=lambda p: not (LOGDIR / f"{p}.cram").exists())
    with ThreadPoolExecutor(a.workers) as ex:
        list(ex.map(lambda p: fetch(p, u[p], log, a.max_pending, a.min_free_tb), ppl))
    (LOGDIR / ("fetch_finished_local" if a.local else "fetch_finished")).touch()
    print("done", flush=True)


if __name__ == "__main__":
    main()

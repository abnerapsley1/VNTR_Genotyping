"""Test 2 (platform & library) for GangSTR and danbing-tk, on the same datasets and reads as vntrlen
(src/vntrlen/validation/run_platform.py DATASETS; E and F thinned with samtools --subsample <f>
--subsample-seed 1, exactly as vntrlen's reads were).

Per dataset (one whole-genome download at a time, deleted afterwards):
  keep     repeat-regions-only copy, the same regions file and thinning vntrlen used
           (validation/work/platform/reads/<id>.regions.bed) -> validation/work/platform/reads/keep/<id>.cram
           (.bam when the file's contigs differ from our GRCh38 analysis set: E, F), kept for later work
  gangstr  region BAM (repeats +/- 20 kb, see common.PAD), GangSTR with run_gangstr.py settings (64 chunks)
           -> work/robustness/gangstr/platform/<id>/<person>.tsv
  danbing  whole file -> name-collated FASTQ -> danbing-tk align (run_danbing_290.py flags)
           -> work/robustness/danbing/platform/<id>/<person>.tr.kmers (+ .depth.json); paired-end only
           (danbing-tk pairs reads by name and never uses unpaired reads: D is single-end -> n/a)
  depth for danbing-tk: the research pipeline's genome-wide MAPQ>=20 depth on the full file x the
  thinning fraction (samtools' subsampling keeps that share of pairs uniformly).

    python run_platform_tools.py [ids ...] [--threads 20] [--jobs 8] [--prefetch 1]
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

from common import (GANGSTR, REF, ROOT, RPGG, SAMTOOLS, DANBING, W, bam_read_group_sample, genome_depth, infer_sex,
                    log, padded_bed, run_gangstr, sh, write_json)

VAL = ROOT / "src" / "vntrlen" / "validation"
sys.path.insert(0, str(VAL))
sys.path.insert(0, str(ROOT / "src" / "vntrlen"))
from run_platform import DATASETS, remote_sq, regions_bed, same_contigs_as_ref  # noqa: E402
sys.path.insert(0, str(ROOT / "src" / "VNTR_AbsoluteGenotyping"))
from pipeline.run.remote import fetch_parallel  # noqa: E402

DL = W / "download"
KEEP = VAL / "work" / "platform" / "reads" / "keep"
TMP = Path("/dev/shm/robust_tmp")
SINGLE_END = {"D"}
MIN_FREE = 500e9


def local(did: str) -> Path:
    return DL / Path(DATASETS[did][2]).name


def index_of(p: Path) -> Path:
    return Path(f"{p}.{'crai' if p.suffix == '.cram' else 'bai'}")


def download(did: str) -> Path:
    url = DATASETS[did][2]
    p = local(did)
    while shutil.disk_usage(DL.parent).free < MIN_FREE:
        log(f"{did}: waiting for disk space")
        time.sleep(600)
    fetch_parallel(url + (".crai" if url.endswith(".cram") else ".bai"), index_of(p), n_streams=1)
    t0 = time.time()
    fetch_parallel(url, p, n_streams=16)
    os.utime(index_of(p))                      # index newer than the file (htslib warns otherwise)
    log(f"{did}: downloaded {p.stat().st_size / 1e9:.0f} GB in {(time.time() - t0) / 60:.0f} min")
    return p


def sub_args(frac: float) -> str:
    return f"--subsample {frac} --subsample-seed 1" if frac < 1 else ""


def keep_copy(did: str, p: Path, frac: float) -> None:
    sq = remote_sq(str(p))
    cram = same_contigs_as_ref(sq)
    dest = KEEP / f"{did}.{'cram' if cram else 'bam'}"
    if dest.exists():
        return
    KEEP.mkdir(parents=True, exist_ok=True)
    bed = VAL / "work" / "platform" / "reads" / f"{did}.regions.bed"
    if not bed.exists():
        regions_bed(sq, bed)
    fmt = f"-C -T {REF}" if cram else "-b"
    sh(f"{SAMTOOLS} view -@8 -M -L {bed} {sub_args(frac)} {fmt} --reference {REF} -o {dest}.part {p}")
    os.replace(f"{dest}.part", dest)
    sh(f"{SAMTOOLS} index {dest}")
    log(f"{did}: kept regions copy {dest.name} ({dest.stat().st_size / 1e9:.1f} GB)")


def gangstr(did: str, p: Path, frac: float, jobs: int) -> None:
    person = DATASETS[did][0]
    dest = W / "gangstr" / "platform" / did / f"{person}.tsv"
    if dest.exists():
        return
    tmp = TMP.parent / "robust_gs" / f"platform_{did}"     # in memory (the disk is shared with downloads)
    tmp.mkdir(parents=True, exist_ok=True)
    bam = tmp / "regions.bam"
    sh(f"{SAMTOOLS} view -@8 -b -M -L {padded_bed()} {sub_args(frac)} --reference {REF} -o {bam} {p} && "
       f"{SAMTOOLS} index {bam}")
    sex = infer_sex(str(bam))
    dest.parent.mkdir(parents=True, exist_ok=True)
    n = run_gangstr(bam, person, sex, dest, jobs, read_group_sample=bam_read_group_sample(str(bam)) or person,
                    n_chunks=64)
    shutil.rmtree(tmp)
    log(f"{did}: gangstr {n:,} records (sex {sex})")


def danbing(did: str, p: Path, frac: float, threads: int) -> None:
    person = DATASETS[did][0]
    out = W / "danbing" / "platform" / did / person
    if Path(f"{out}.done").exists() or did in SINGLE_END:
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    src = (f"{SAMTOOLS} view -@4 -u {sub_args(frac)} --reference {REF} {p} | " if frac < 1 else "")
    inp = "-" if frac < 1 else str(p)
    sh(f"{src}{SAMTOOLS} collate -f -r 2000000 -@2 -u -O --reference {REF} {inp} {TMP / did} | "
       f"{SAMTOOLS} fastq -n - 2>/dev/null | "
       f"{DANBING} -gc 85 3 -kf 4 1 -cth 45 -k 21 -qs {RPGG} -fq /dev/stdin -p {threads} -o {out} "
       f"> /dev/null 2> {out}.log")
    dep = genome_depth(str(p))
    write_json(Path(f"{out}.depth.json"), dict(fraction=frac, depth_mean_full_file=dep["depth_mean"],
                                               depth_mean=dep["depth_mean"] * frac, depth_median=dep["depth_median"] * frac,
                                               read_length_mode=dep["read_length_mode"],
                                               insert_median=dep["insert_median"]))
    Path(f"{out}.done").write_text(f"{time.time() - t0:.0f}\n")
    log(f"{did}: danbing done in {(time.time() - t0) / 60:.0f} min")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="*")
    ap.add_argument("--threads", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--prefetch", type=int, default=1, help="datasets downloaded ahead of the one being processed")
    ap.add_argument("--download-only", action="store_true")
    a = ap.parse_args()
    ids = a.ids or ["A0", "C0", "A1", "C1", "A2", "C2", "A3", "C3", "G", "D", "E", "F"]
    DL.mkdir(parents=True, exist_ok=True)
    ready: dict[str, Path | Exception] = {}
    consumed: set[str] = set()
    cv = threading.Condition()

    def fetcher():
        for did in ids:
            with cv:       # at most `prefetch` downloaded datasets waiting besides the one in use
                cv.wait_for(lambda: len([k for k in ready if k not in consumed]) <= a.prefetch)
            try:
                r = download(did)
            except Exception as exc:  # noqa: BLE001
                r = exc
            with cv:
                ready[did] = r
                cv.notify_all()

    threading.Thread(target=fetcher, daemon=True).start()
    for did in ids:
        with cv:
            cv.wait_for(lambda: did in ready)
        p = ready[did]
        if isinstance(p, Exception):
            log(f"{did}: download FAILED: {p}")
        elif not a.download_only:
            frac = DATASETS[did][3]
            try:
                keep_copy(did, p, frac)
                gangstr(did, p, frac, a.jobs)
                danbing(did, p, frac, a.threads)
                p.unlink()
                index_of(p).unlink(missing_ok=True)
            except Exception as exc:  # noqa: BLE001
                log(f"{did}: FAILED: {exc}")
        with cv:
            consumed.add(did)
            cv.notify_all()
    log("platform: all datasets processed")


if __name__ == "__main__":
    main()

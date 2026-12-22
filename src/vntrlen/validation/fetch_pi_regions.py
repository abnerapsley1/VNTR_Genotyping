"""Depth-aware check, step A: repeat-regions-only copies of the 26 people in the 90%
prediction-interval group (sample_split fold 'val').

Each full 1000 Genomes CRAM is downloaded from the AWS mirror (config/samples.tsv), cut to
the catalogue repeats +/- pad plus vntrlen's depth windows (run_platform.regions_bed, the
same regions the platform copies use), indexed, and the full file deleted.

    python src/vntrlen/validation/fetch_pi_regions.py [--workers 2]
-> data/Benchmark/cram_pi/<sample>.cram(.crai), data/Benchmark/cram_pi/fetch_log.tsv
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_platform import REF, regions_bed  # noqa: E402

ROOT = HERE.parents[2]
OUT = ROOT / "data" / "Benchmark" / "cram_pi"
SPLIT = ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work" / "model" / "sample_split.parquet"
SAMPLES = ROOT / "src" / "VNTR_AbsoluteGenotyping" / "config" / "samples.tsv"


def people() -> list[str]:
    s = pl.read_parquet(SPLIT)
    return sorted(s.filter(pl.col("fold") == "val")["sample_id"])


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


def fetch(sid: str, url: str, bed: Path, log: Path) -> None:
    dest = OUT / f"{sid}.cram"
    if (OUT / f"{sid}.cram.crai").exists():
        return
    t = time.time()
    tmp = OUT / "tmp" / sid
    tmp.mkdir(parents=True, exist_ok=True)
    try:
        sh(f"curl -sS --retry 5 -o {tmp}/full.cram {url} && curl -sS --retry 5 -o {tmp}/full.cram.crai {url}.crai")
        sh(f"samtools view -@4 -C -M -L {bed} --reference {REF} -o {dest}.part {tmp}/full.cram")
        Path(f"{dest}.part").rename(dest)
        sh(f"samtools index {dest}")
        status = "ok"
    except subprocess.CalledProcessError as e:
        status = f"failed:{e.returncode}"
    finally:
        sh(f"rm -rf {tmp}")
    with open(log, "a") as fh:
        size = dest.stat().st_size / 1e9 if dest.exists() else 0
        fh.write(f"{sid}\t{status}\t{size:.2f}\t{time.time() - t:.0f}\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    sq = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(f"{REF}.fai")]
    bed = OUT / "regions.bed"
    if not bed.exists():
        print(f"regions: {regions_bed(sq, bed) / 1e6:.0f} Mb", flush=True)
    log = OUT / "fetch_log.tsv"
    if not log.exists():
        log.write_text("sample_id\tstatus\tgb\tseconds\n")
    u = urls()
    ppl = people()
    missing = [p for p in ppl if p not in u]
    if missing:
        raise SystemExit(f"no URL for {missing}")
    with ThreadPoolExecutor(a.workers) as ex:
        list(ex.map(lambda p: fetch(p, u[p], bed, log), ppl))
    print("done", flush=True)


if __name__ == "__main__":
    main()

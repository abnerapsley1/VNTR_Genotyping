"""Single-end check: the same reads with the pairing removed.

A test person's 1000 Genomes CRAM (paired, NovaSeq PCR-free) is cut to the regions vntrlen reads
(catalogue repeats +/- padding and the depth-sampling windows, as run_platform.py), and every read
is kept but made unpaired: pairing flags cleared (0x1, 0x2, 0x8, 0x20, 0x40, 0x80), mate fields
blanked, mate tags (MC, MQ) dropped, and the two reads of a pair renamed <name>_1 / <name>_2 so they
are distinct reads.  Depth, read length, alignment and everything else stay the same, so any
change from the original calls is the effect of losing pair information alone.

    python src/vntrlen/validation/run_singleend.py HG00099 [--workers 30]
-> validation/work/singleend/<sample>.tsv (+ .run_info.json), scored with
   score_platform.py singleend
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
ROOT = PKG.parents[1]
WORK = HERE / "work"
os.environ.setdefault("VNTRLEN_HOME", str(WORK / "home"))
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(HERE))
import pysam  # noqa: E402
from run_platform import regions_bed, remote_sq  # noqa: E402

REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
CRAM = ROOT / "data" / "Benchmark" / "cram"
OUT = WORK / "singleend"
PAIR_BITS = 0x1 | 0x2 | 0x8 | 0x20 | 0x40 | 0x80


def unpaired_cram(sample: str, threads: int) -> Path:
    dest = OUT / f"{sample}.se.cram"
    if dest.exists() and Path(f"{dest}.crai").exists():
        return dest
    src = CRAM / f"{sample}.cram"
    bed = OUT / f"{sample}.regions.bed"
    bp = regions_bed(remote_sq(str(src)), bed)
    print(f"{sample}: {bp / 1e6:,.0f} Mb of regions", flush=True)
    sub = OUT / f"{sample}.regions.cram"
    subprocess.run(["samtools", "view", "-@", str(threads), "-M", "-L", str(bed), "-C", "-T", str(REF),
                    "-o", str(sub), str(src)], check=True)
    n = 0
    with pysam.AlignmentFile(str(sub), "rc", reference_filename=str(REF), threads=4) as fin, \
            pysam.AlignmentFile(f"{dest}.part", "wc", template=fin, reference_filename=str(REF), threads=4) as fout:
        for r in fin:
            if r.is_secondary or r.is_supplementary:
                continue
            if r.is_paired:
                r.query_name = f"{r.query_name}_{1 if r.is_read1 else 2}"
            r.flag = r.flag & ~PAIR_BITS
            r.next_reference_id, r.next_reference_start, r.template_length = -1, -1, 0
            for t in ("MC", "MQ", "ms"):
                if r.has_tag(t):
                    r.set_tag(t, None)
            fout.write(r)
            n += 1
    os.replace(f"{dest}.part", dest)
    pysam.index(str(dest))
    sub.unlink()
    print(f"{sample}: {n:,} reads written unpaired", flush=True)
    return dest


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="+")
    ap.add_argument("--workers", type=int, default=30)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    for sid in a.people:
        t0 = time.time()
        cram = unpaired_cram(sid, a.workers)
        t1 = time.time()
        run = OUT / f"_run_{sid}"
        subprocess.run(["vntrlen", "genotype", "--reference", str(REF), "--reads", str(cram), "--out", str(run),
                        "--workers", str(a.workers)], check=True)
        shutil.copy(run / "genotypes.tsv", OUT / f"{sid}.tsv")
        shutil.copy(run / "run_info.json", OUT / f"{sid}.run_info.json")
        print(f"{sid}: made unpaired file in {t1 - t0:.0f}s, genotyped in {time.time() - t1:.0f}s", flush=True)


if __name__ == "__main__":
    main()

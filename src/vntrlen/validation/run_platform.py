"""Test 2 — same person, different sequencing (platform, PCR, read length).

Public whole-genome BAM/CRAMs are indexed, so only the reads vntrlen will look at are
downloaded: every catalogue repeat +/- the extraction padding (11 kb), plus the random
depth windows vntrlen samples for that file (fixed seed, so they can be computed in
advance from the file's header).  Calls on the streamed file are therefore the calls
vntrlen would make on the whole file.

    python src/vntrlen/validation/run_platform.py list
    python src/vntrlen/validation/run_platform.py fetch     A0 A1 ...   # download reads only
    python src/vntrlen/validation/run_platform.py genotype  A0 A1 ...   # genotype (fetches if needed)
        [--workers 30] [--keep-reads]
-> validation/work/platform/<id>.tsv          (one row per repeat: genotypes.tsv columns)
   validation/work/platform/reads/<id>.cram   (deleted after genotyping unless --keep-reads)
   validation/work/platform/run_log.tsv
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
ROOT = PKG.parents[1]
WORK = HERE / "work"
os.environ.setdefault("VNTRLEN_HOME", str(WORK / "home"))
sys.path.insert(0, str(PKG))
from vntrlen import checks, download, genotype, store  # noqa: E402
from vntrlen.features.nuisance import estimate_sample_nuisance  # noqa: E402
from vntrlen.features.signals import _PAD  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
BUNDLE = ROOT / "data" / "vntrlen_bundle" / "vntrlen-shipped-GRCh38-v1.tar.gz"
OUT = WORK / "platform"
GG = "https://storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/bam"
GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data"
EBI = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp"

# id: (person, what differs from training, url, share of read pairs to keep)
# HG002/HG005 were never used in training; their NovaSeq PCR-free sets (A0, C0) are the
# same-lab baselines, so A0->A1 changes only PCR, A0->A2 only the instrument.
DATASETS = {
    "A0": ("HG002", "NovaSeq 6000, PCR-free, 2x151 (baseline)", f"{GG}/novaseq/wgs_pcr_free/30x/HG002.novaseq.pcr-free.30x.dedup.grch38.bam", 1.0),
    "A1": ("HG002", "NovaSeq 6000, PCR-plus", f"{GG}/novaseq/wgs_pcr_plus/30x/HG002.novaseq.pcr-plus.30x.dedup.grch38.bam", 1.0),
    "A2": ("HG002", "HiSeq X, PCR-free", f"{GG}/hiseqx/wgs_pcr_free/30x/HG002.hiseqx.pcr-free.30x.dedup.grch38.bam", 1.0),
    "A3": ("HG002", "HiSeq X, PCR-plus", f"{GG}/hiseqx/wgs_pcr_plus/30x/HG002.hiseqx.pcr-plus.30x.dedup.grch38.bam", 1.0),
    "C0": ("HG005", "NovaSeq 6000, PCR-free, 2x151 (baseline)", f"{GG}/novaseq/wgs_pcr_free/30x/HG005.novaseq.pcr-free.30x.dedup.grch38.bam", 1.0),
    "C1": ("HG005", "NovaSeq 6000, PCR-plus", f"{GG}/novaseq/wgs_pcr_plus/30x/HG005.novaseq.pcr-plus.30x.dedup.grch38.bam", 1.0),
    "C2": ("HG005", "HiSeq X, PCR-free", f"{GG}/hiseqx/wgs_pcr_free/30x/HG005.hiseqx.pcr-free.30x.dedup.grch38.bam", 1.0),
    "C3": ("HG005", "HiSeq X, PCR-plus", f"{GG}/hiseqx/wgs_pcr_plus/30x/HG005.hiseqx.pcr-plus.30x.dedup.grch38.bam", 1.0),
    "D":  ("HG002", "Ultima UG100, single-end, ~40x", "https://ultimagen-feb-2024-giab.s3.amazonaws.com/Crams/NA24385-Z0027.cram", 1.0),
    "E":  ("HG005", "Element AVITI, PCR-free, 78x -> ~30x (GRCh38 GIAB v3 no-alt)", f"{GIAB}/ChineseTrio/HG005_NA24631_son/Element_AVITI_20240920/HG005_Element-StdInsert_78x_GRCh38-GIABv3.bam", 0.4),
    "F":  ("HG002", "MGI/BGI DNBSEQ, PCR, 100x -> ~30x (GRCh38 with alts)", f"{GIAB}/AshkenazimTrio/HG002_NA24385_son/NIST_BGIseq_2x150bp_100x/GRCh38/HG002_GRCh38_BGIseq-2x150-100x_NIST_20211126.bam", 0.3),
    "G":  ("HG00514", "HiSeq 2500, PCR-free, 2x126, ~73x (HGSVC; held-out test person)", f"{EBI}/data_collections/hgsv_sv_discovery/data/CHS/HG00514/high_cov_alignment/HG00514.alt_bwamem_GRCh38DH.20150715.CHS.high_coverage.cram", 1.0),
}


class _HeaderOnly:
    """Stands in for an alignment file so vntrlen's depth-window sampler can be replayed:
    records every window it asks for and returns no reads."""

    def __init__(self, sq: list[tuple[str, int]]):
        self.references = tuple(n for n, _ in sq)
        self._len = dict(sq)
        self.windows: list[tuple[str, int, int]] = []

    def get_reference_length(self, name):
        return self._len[name]

    def fetch(self, chrom, start, end):
        self.windows.append((chrom, start, end))
        return iter(())


def remote_sq(url: str) -> list[tuple[str, int]]:
    h = subprocess.run(["samtools", "view", "-H", url], capture_output=True, text=True, check=True,
                       cwd=OUT).stdout
    sq = []
    for line in h.splitlines():
        if line.startswith("@SQ"):
            f = dict(x.split(":", 1) for x in line.split("\t")[1:])
            sq.append((f["SN"], int(f["LN"])))
    return sq


def depth_windows(sq: list[tuple[str, int]]) -> list[tuple[str, int, int]]:
    stub = _HeaderOnly(sq)
    try:
        estimate_sample_nuisance(stub, "replay")
    except Exception:  # noqa: BLE001 - summary statistics of zero reads may fail; windows are recorded
        pass
    return stub.windows


def regions_bed(sq: list[tuple[str, int]], path: Path) -> int:
    """Catalogue repeats +/- _PAD plus the depth windows, merged; returns total bp."""
    lengths = dict(sq)
    ms = store.all_sets(checks.reference_fingerprint(REF))[0]
    loci = ms.loci.select("chrom", "start", "end").filter(pl.col("chrom").is_in(list(lengths)))
    rows = [(c, max(0, s - _PAD), min(lengths[c], e + _PAD))
            for c, s, e in loci.iter_rows()]
    rows += depth_windows(sq)
    df = pl.DataFrame(rows, schema=["chrom", "start", "end"], orient="row").sort("chrom", "start")
    merged, total = [], 0
    for (c,), g in df.group_by("chrom", maintain_order=True):
        cs = ce = None
        for s, e in g.select("start", "end").iter_rows():
            if ce is None or s > ce:
                if ce is not None:
                    merged.append((c, cs, ce))
                cs, ce = s, e
            else:
                ce = max(ce, e)
        merged.append((c, cs, ce))
    with open(path, "w") as fh:
        for c, s, e in merged:
            fh.write(f"{c}\t{s}\t{e}\n")
            total += e - s
    return total


def same_contigs_as_ref(sq: list[tuple[str, int]]) -> bool:
    fai = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(f"{REF}.fai")]
    return sq == fai


def fetch(did: str) -> Path:
    person, _, url, frac = DATASETS[did]
    reads = OUT / "reads"
    reads.mkdir(parents=True, exist_ok=True)
    local = reads / "full" / Path(url).name     # a whole-file download, for servers that drop range requests
    if local.exists() and any(Path(f"{local}.{x}").exists() for x in ("crai", "bai")):
        url = str(local)
    sq = remote_sq(url)
    cram = same_contigs_as_ref(sq)
    dest = reads / f"{did}.{'cram' if cram else 'bam'}"
    if dest.exists() and Path(f"{dest}.{'crai' if cram else 'bai'}").exists():
        return dest
    bed = reads / f"{did}.regions.bed"
    bp = regions_bed(sq, bed)
    print(f"{did}: {bp / 1e6:,.0f} Mb of regions ({100 * bp / sum(l for _, l in sq):.0f}% of the genome)", flush=True)
    cmd = ["samtools", "view", "-@", "4", "-M", "-L", str(bed), "-o", f"{dest}.part"]
    cmd += ["-C", "-T", str(REF)] if cram else ["-b"]
    if frac < 1.0:
        cmd += ["--subsample", str(frac), "--subsample-seed", "1"]
    if url.endswith(".cram"):                    # remote CRAMs here use the same GRCh38 as REF
        cmd += ["--reference", str(REF)]
    t0 = time.time()
    subprocess.run(cmd + [url], check=True, cwd=reads)   # index files land in cwd; kept out of the repo
    os.replace(f"{dest}.part", dest)
    subprocess.run(["samtools", "index", str(dest)], check=True)
    for f in reads.glob("*.bai"):                # remote index copies downloaded by htslib
        if not f.name.startswith(did + "."):
            f.unlink()
    print(f"{did}: {dest.stat().st_size / 1e9:.1f} GB in {(time.time() - t0) / 60:.0f} min", flush=True)
    return dest


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=["list", "fetch", "genotype"])
    ap.add_argument("ids", nargs="*")
    ap.add_argument("--workers", type=int, default=30)
    ap.add_argument("--keep-reads", action="store_true")
    ap.add_argument("--gc-correct", action="store_true",
                    help="Test 4: genotype with the GC correction; results in work/platform/gc_corrected/")
    a = ap.parse_args()
    if a.action == "list":
        for k, (p, what, url, frac) in DATASETS.items():
            print(f"{k:3} {p:8} {what}")
        return
    OUT.mkdir(parents=True, exist_ok=True)
    if not store.all_sets(checks.reference_fingerprint(REF)):
        download.install_bundle(str(BUNDLE))
    log = OUT / "run_log.tsv"
    if not log.exists():
        log.write_text("id\tperson\taction\tseconds\tstatus\n")
    for did in a.ids or list(DATASETS):
        person = DATASETS[did][0]
        res_dir = OUT / "gc_corrected" if a.gc_correct else OUT
        res_dir.mkdir(exist_ok=True)
        dest = res_dir / f"{did}.tsv"
        if a.action == "genotype" and dest.exists():
            continue
        t0, status = time.time(), "ok"
        try:
            reads = fetch(did)
            if a.action == "genotype":
                run_dir = res_dir / f"_{did}"
                res = genotype.run(str(REF), None, [Sample(person, alignment=str(reads))],
                                   run_dir, None, a.workers, 8, gc_correct=a.gc_correct)
                res.write_csv(dest, separator="\t", float_precision=3)
                (res_dir / f"{did}.run_info.json").write_text((run_dir / "run_info.json").read_text())
                for f in run_dir.iterdir():
                    f.unlink()
                run_dir.rmdir()
                if not a.keep_reads:
                    for f in reads.parent.glob(f"{did}.*"):
                        f.unlink()
        except Exception as exc:  # noqa: BLE001 - log and continue with the next dataset
            status = f"error:{type(exc).__name__}:{exc}"[:300]
        with open(log, "a") as fh:
            fh.write(f"{did}\t{person}\t{a.action}\t{time.time() - t0:.0f}\t{status}\n")
        print(f"{time.strftime('%F %T')} {did} {a.action} {status}", flush=True)


if __name__ == "__main__":
    main()

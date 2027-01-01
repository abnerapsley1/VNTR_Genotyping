"""Phase 3 of docs/variable_decomposition_plan.md: one sequencing variable at a time on REAL reads, using deep
public data where it helps (user request of 2026-12-31).  Shared steps for every variable:

  fetch     only the reads vntrlen looks at (catalogue repeats +/- padding and the depth windows; the same
            regions.bed as read_length.py), plus their mates wherever they map (samtools --fetch-pairs), from a
            deep public file -> work/variables/phase3/reads/<src>/orig.(cram|bam)
  align     the region read pairs aligned again exactly as vntrlen's own --realign does
            (align._bwa_to_cram), optionally cut to L bases from the 3' end first (fqroute)
            -> work/variables/phase3/reads/<src>/rl<L>.cram
  genotype  vntrlen, default settings (depth check and mismatch warning on), optionally on a hash-thinned share
            of the read pairs (vntrlen's own validation thinning, extract.DOWNSAMPLE_ENV, crc32(seed + name):
            with the same seed a smaller share is always a subset of a larger one), with the per-repeat signals
            saved (genotype.DUMP_FEATURES_ENV)
            -> work/variables/<variable>/phase3/vntrlen/<tag>.tsv (+ .run_info.json, features/<tag>/)

Nothing existing is changed: the 1000 Genomes CRAMs, run_platform.py's read copies, the package, the bundle and the
models are only read.  Isolated model store: work/variables/phase3/home.

    python phase3.py fetch N2 N5                       (vntrlen env on PATH; samtools, bwa)
    python phase3.py align N2 --lengths 150 126 100 75 --threads 12
    python phase3.py genotype <variable> <tag> <alignment> <person> [--frac F --seed S --workers W --gc-correct]
"""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
VAL = HERE.parent
PKG = VAL.parent
ROOT = PKG.parents[1]
VARW = VAL / "work" / "variables"
P3 = VARW / "phase3"
os.environ.setdefault("VNTRLEN_HOME", str(P3 / "home"))
sys.path.insert(0, str(PKG))
from vntrlen import align, checks, download, extract, genotype, store  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
BUNDLE = ROOT / "data" / "vntrlen_bundle" / "vntrlen-shipped-GRCh38-v1.tar.gz"
BED = VARW / "read_length" / "regions.bed"          # repeats +/- _PAD + depth windows for REF's header
FQROUTE = VARW / "read_length" / "fqroute"           # built from variables/fqroute.c
SHM = Path("/dev/shm/vntrlen_p3")
SAMTOOLS = shutil.which("samtools") or "samtools"
GG = "https://storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/bam"
GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data"

# id: (person, what it is, url)
SOURCES = {
    "N2": ("HG002", "NovaSeq 6000, PCR-free, 2x151, 50x (Google; same lab and library type as A0)",
           f"{GG}/novaseq/wgs_pcr_free/50x/HG002.novaseq.pcr-free.50x.dedup.grch38.bam"),
    "N5": ("HG005", "NovaSeq 6000, PCR-free, 2x151, 50x (Google; same lab and library type as C0)",
           f"{GG}/novaseq/wgs_pcr_free/50x/HG005.novaseq.pcr-free.50x.dedup.grch38.bam"),
    "P2": ("HG002", "NovaSeq 6000, PCR-plus, 2x151, 50x (Google; same lab as A1)",
           f"{GG}/novaseq/wgs_pcr_plus/50x/HG002.novaseq.pcr-plus.50x.dedup.grch38.bam"),
    "P5": ("HG005", "NovaSeq 6000, PCR-plus, 2x151, 50x (Google; same lab as C1)",
           f"{GG}/novaseq/wgs_pcr_plus/50x/HG005.novaseq.pcr-plus.50x.dedup.grch38.bam"),
    "W2": ("HG002", "HiSeq 2500, PCR-free, 2x250, ~45x, 350 bp insert (NIST; novoalign)",
           f"{GIAB}/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam"),
    "ES2": ("HG002", "Element AVITI, standard insert, 80x (GIAB 2024)",
            f"{GIAB}/AshkenazimTrio/HG002_NA24385_son/Element_AVITI_20240920/HG002_Element-StdInsert_80x_GRCh38-GIABv3.bam"),
    "EL2": ("HG002", "Element AVITI, long insert, 34x (GIAB 2024; same lab and machine as ES2)",
            f"{GIAB}/AshkenazimTrio/HG002_NA24385_son/Element_AVITI_20240920/HG002_Element-LngInsert_34x_GRCh38-GIABv3.bam"),
    "ES5": ("HG005", "Element AVITI, standard insert, 78x (GIAB 2024)",
            f"{GIAB}/ChineseTrio/HG005_NA24631_son/Element_AVITI_20240920/HG005_Element-StdInsert_78x_GRCh38-GIABv3.bam"),
    "EL5": ("HG005", "Element AVITI, long insert, 35x (GIAB 2024; same lab and machine as ES5)",
            f"{GIAB}/ChineseTrio/HG005_NA24631_son/Element_AVITI_20240920/HG005_Element-LngInsert_35x_GRCh38-GIABv3.bam"),
}


def sh(cmd: str, **kw) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, **kw)


def log(msg: str) -> None:
    print(f"{time.strftime('%F %T')} {msg}", flush=True)


def ensure_models() -> None:
    if not store.all_sets(checks.reference_fingerprint(REF)):
        download.install_bundle(str(BUNDLE))


def remote_matches_ref(url: str) -> bool:
    h = subprocess.run([SAMTOOLS, "view", "-H", url], capture_output=True, text=True, check=True,
                       cwd=SHM if SHM.exists() else None).stdout
    sq = [(f["SN"], int(f["LN"])) for f in (dict(x.split(":", 1) for x in l.split("\t")[1:])
                                              for l in h.splitlines() if l.startswith("@SQ"))]
    return sq == [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(f"{REF}.fai")]


def orig_path(src: str) -> Path:
    d = P3 / "reads" / src
    for ext in ("cram", "bam"):
        if Path(f"{d / 'orig'}.{ext}").exists() and (Path(f"{d / 'orig'}.{ext}.crai").exists()
                                                    or Path(f"{d / 'orig'}.{ext}.bai").exists()):
            return d / f"orig.{ext}"
    raise FileNotFoundError(src)


def fetch(src: str) -> Path:
    """Region reads + their mates.  --fetch-pairs over HTTP makes one range request per far-away mate (far too
    slow, tried 2026-12-31), so the whole file is downloaded first (full/, ~60 MB/s), the region reads + mates are
    taken out locally, and the whole file is deleted.
    Same contigs as REF -> CRAM against REF, otherwise BAM (regions.bed uses REF's names; GIAB v3 and novoalign
    GRCh38 files use the same chr names)."""
    try:
        return orig_path(src)
    except FileNotFoundError:
        pass
    person, what, url = SOURCES[src]
    d = P3 / "reads" / src
    d.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    full = d / "full" / Path(url).name
    full.parent.mkdir(exist_ok=True)
    if not full.exists():
        sh(f"curl -sS --retry 20 --retry-delay 30 -C - -o {full}.part {url}")
        sh(f"curl -sS --retry 20 -o {full}.bai {url}.bai")
        os.replace(f"{full}.part", full)
    t_dl = time.time() - t0
    same = remote_matches_ref(str(full))
    dest = d / f"orig.{'cram' if same else 'bam'}"
    fmt = f"-C -T {REF}" if same else "-b"
    # -P (--fetch-pairs) also fetches mates outside the regions, so pairs stay whole; -M: one pass over the BED
    with slot():                                 # 4 threads, inside the shared job slot
        sh(f"{SAMTOOLS} view -@4 -P -M -L {BED} {fmt} -o {dest}.part {full}")
        os.replace(f"{dest}.part", dest)
        sh(f"{SAMTOOLS} index -@4 {dest}")
    for f in d.glob("*.bai"):                    # remote index copies downloaded by htslib (never orig's own index;
        if not f.name.startswith("orig."):       # deleting it was a bug found 2027-01-01)
            f.unlink()
    full_bytes = full.stat().st_size
    shutil.rmtree(full.parent)
    info = dict(source=src, person=person, what=what, url=url, bytes=dest.stat().st_size, full_bytes=full_bytes,
                download_minutes=round(t_dl / 60, 1), minutes=round((time.time() - t0) / 60, 1))
    (d / "fetch.json").write_text(json.dumps(info, indent=1))
    log(f"{src} fetched: {info}")
    return dest


def fastq(src: str, threads: int) -> Path:
    """Interleaved FASTQ (zstd, in memory) of the complete primary pairs of orig (as align.realign_sample)."""
    d = P3 / "reads" / src
    fq = SHM / f"{src}.fq.zst"
    if fq.exists() and (d / "pairs.json").exists():
        return fq
    SHM.mkdir(parents=True, exist_ok=True)
    orig = orig_path(src)
    single = SHM / f"{src}.singletons.fq"
    r = sh(f"{SAMTOOLS} collate -f -r 2000000 -u -O -@{threads} --reference {REF} {orig} {SHM / (src + '.collate')} | "
           f"{SAMTOOLS} fastq -@{threads} -F 0x900 -0 /dev/null -s {single} - | zstd -1 -T8 -q -f -o {fq}.part",
           capture_output=True, text=True)
    os.replace(f"{fq}.part", fq)
    n_single = sum(1 for _ in open(single)) // 4
    single.unlink()
    reads_out = int(sh(f"zstd -dc -q {fq} | wc -l", capture_output=True, text=True).stdout.split()[0]) // 4
    (d / "pairs.json").write_text(json.dumps(dict(reads_in_complete_pairs=reads_out, singletons_dropped=n_single,
                                                  log=r.stderr.strip()[-500:]), indent=1))
    log(f"{src} FASTQ: {reads_out:,} reads in pairs, {n_single:,} without a mate dropped")
    return fq


def align_lengths(src: str, lengths: list[int], threads: int, keep_fastq: bool = False) -> None:
    d = P3 / "reads" / src
    fq = None
    for L in lengths:
        out = d / f"rl{L}.cram"
        if Path(f"{out}.crai").exists():
            continue
        fq = fq or fastq(src, threads)
        t0 = time.time()
        # fqroute SEED LEN FRAC OUT: LEN 0 = uncut; FRAC 1.0 = every pair (thinning happens at genotyping)
        cut = 0 if L >= 250 else L
        align._bwa_to_cram(SOURCES[src][0], "-", f"zstd -dc -q {fq} | {FQROUTE} 1 {cut} 1.0 -", REF, out, threads, "-p ")
        t = json.loads((d / "align_times.json").read_text()) if (d / "align_times.json").exists() else {}
        t[f"rl{L}"] = round((time.time() - t0) / 60, 1)
        (d / "align_times.json").write_text(json.dumps(t, indent=1))
        log(f"{src} aligned rl{L} in {t[f'rl{L}']} min")
    if fq and not keep_fastq:
        fq.unlink(missing_ok=True)


@contextlib.contextmanager
def slot():
    """One shared 4-thread job slot (vntrlen or pair selection) next to BWA's 12 threads: <= 16 threads in all.
    Jobs of different variables queue on this lock."""
    P3.mkdir(parents=True, exist_ok=True)
    with open(P3 / os.environ.get("P3_SLOT", "slot.lock"), "w") as fh:     # P3_SLOT: a second slot when BWA is idle
        fcntl.flock(fh, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)


def run_vntrlen(variable: str, tag: str, aln: Path, person: str, frac: float = 1.0, seed: int = 1,
                workers: int = 8, gc_correct: bool = False) -> Path:
    out = VARW / variable / "phase3" / "vntrlen"
    dest = out / f"{tag}.tsv"
    if dest.exists():
        return dest
    out.mkdir(parents=True, exist_ok=True)
    fdir = out / "features" / tag
    shutil.rmtree(fdir, ignore_errors=True)
    fdir.mkdir(parents=True)
    os.environ[genotype.DUMP_FEATURES_ENV] = str(fdir)
    if frac < 1.0:
        os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{seed}"
    else:
        os.environ.pop(extract.DOWNSAMPLE_ENV, None)
    run_dir = out / f"_{tag}"
    shutil.rmtree(run_dir, ignore_errors=True)
    status = "ok"
    with slot():                                  # whole run incl. cache clean-up inside the shared slot
        t0 = time.time()
        try:
            res = genotype.run(str(REF), None, [Sample(person, alignment=str(aln))], run_dir, None, workers, 8,
                               gc_correct=gc_correct)
            res.write_csv(f"{dest}.part", separator="\t", float_precision=4)
            shutil.copy(run_dir / "run_info.json", out / f"{tag}.run_info.json")
            os.replace(f"{dest}.part", dest)
            shutil.rmtree(run_dir)
        except Exception as exc:  # noqa: BLE001 - logged; the caller sees no .tsv
            status = f"error:{type(exc).__name__}:{exc}"[:300]
        finally:
            os.environ.pop(extract.DOWNSAMPLE_ENV, None)
            os.environ.pop(genotype.DUMP_FEATURES_ENV, None)
            for f in (Path(os.environ["VNTRLEN_HOME"]) / "cache" / "features").glob(f"{person}.*"):
                f.unlink()                        # never reuse cached signals between copies
    runlog = out / "run_log.tsv"
    if not runlog.exists():
        runlog.write_text("tag\talignment\tperson\tfraction\tseed\tgc_correct\tminutes\tstatus\n")
    with open(runlog, "a") as fh:
        fh.write(f"{tag}\t{aln}\t{person}\t{frac}\t{seed}\t{gc_correct}\t{(time.time() - t0) / 60:.1f}\t{status}\n")
    log(f"vntrlen {variable}/{tag} {status} ({(time.time() - t0) / 60:.1f} min)")
    return dest


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["fetch", "align", "genotype"])
    ap.add_argument("args", nargs="+")
    ap.add_argument("--lengths", nargs="+", type=int, default=[150])
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--keep-fastq", action="store_true")
    ap.add_argument("--frac", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--gc-correct", action="store_true")
    a = ap.parse_args()
    ensure_models()
    if a.stage == "fetch":
        for s in a.args:
            fetch(s)
    elif a.stage == "align":
        for s in a.args:
            align_lengths(s, a.lengths, a.threads, a.keep_fastq)
    else:
        variable, tag, aln, person = a.args
        run_vntrlen(variable, tag, Path(aln), person, a.frac, a.seed, a.workers, a.gc_correct)


if __name__ == "__main__":
    main()

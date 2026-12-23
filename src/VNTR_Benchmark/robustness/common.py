"""Shared paths and helpers for running GangSTR and danbing-tk under vntrlen's validation conditions
(src/vntrlen/validation): same reads, same thinning, scored with group_metrics.py.

Layout: src/VNTR_Benchmark/work/robustness/
  gangstr/<section>/<condition>/<sample>.tsv     parsed GangSTR calls (run_gangstr.parse format)
  danbing/<section>/<condition>/<sample>.tr.kmers  danbing-tk k-mer counts (+ .depth.json)
  reads/                                         temporary region BAMs / FIFOs
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ROOT = BENCH.parents[1]
W = BENCH / "work" / "robustness"
REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
CRAM = ROOT / "data" / "Benchmark" / "cram"
BIN = "/data/miniconda3/envs/vntr_benchmark/bin/"
SAMTOOLS = BIN + "samtools"
GANGSTR = BIN + "GangSTR"
# (build all helpers: robustness/build.sh)
# danbing-tk names its process-shared semaphores from srand(time(NULL)): runs that reach that point in
# the same second share them and crash or hang. danbing-tk-uniqsem is the same source (tools/danbing-tk,
# commit e8092ee) with only the seed changed to time ^ pid<<8 (danbing_uniqsem.cpp; build:
#   g++ -pthread -std=c++11 -I tools/danbing-tk/include -I tools/danbing-tk/include/eigen3 -O3 \
#       -o danbing-tk-uniqsem danbing_uniqsem.cpp)
# Verified: identical .tr.kmers to the original binary on the same reads (10M reads, -p 8 and -p 5).
DANBING = HERE / "danbing-tk-uniqsem"
RPGG = BENCH / "work" / "danbing" / "rpgg_290" / "pan"
CRCTHIN = HERE / "crcthin"
CRCTHIN_BAM = HERE / "crcthin_bam"
GS = BENCH / "work" / "gangstr"
PAD = 20000                      # bp around each repeat kept in GangSTR region BAMs: GangSTR estimates coverage from reads up to ~10-20 kb away; 20 kb reproduces the original calls exactly
sys.path.insert(0, str(ROOT / "src" / "VNTR_AbsoluteGenotyping"))
sys.path.insert(0, str(ROOT / "src" / "vntrlen"))


def log(msg: str) -> None:
    print(f"{time.strftime('%F %T')} {msg}", flush=True)


def sh(cmd: str) -> None:
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)


def padded_bed() -> Path:
    p = W / "gangstr_regions_pad.bed"
    if not p.exists():
        W.mkdir(parents=True, exist_ok=True)
        rows = []
        for line in (GS / "regions.bed").read_text().splitlines():
            c, s, e = line.split("\t")[:3]
            rows.append((c, max(0, int(s) - 1 - PAD), int(e) + PAD))
        rows.sort()
        merged = []
        for c, s, e in rows:
            if merged and merged[-1][0] == c and s <= merged[-1][2]:
                merged[-1][2] = max(merged[-1][2], e)
            else:
                merged.append([c, s, e])
        p.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in merged))
    return p


def thin_to_bams(aln: str, fracs: dict[str, float], tmp: Path, ref: str = str(REF), extra: str = "") -> None:
    """Region reads (repeats +/- PAD) of aln, thinned by vntrlen's rule for each fraction, written to
    tmp/<name>.bam (+ .bai). Binary all the way (samtools view -u | crcthin_bam; identical records to
    the SAM-text crcthin route, 5-10x faster)."""
    tmp.mkdir(parents=True, exist_ok=True)
    outs = " ".join(f"{f!r} {tmp / (name + '.bam')}" for name, f in fracs.items())
    sh(f"{SAMTOOLS} view -@6 -u -M -L {padded_bed()} -T {ref} {extra} {aln} | {CRCTHIN_BAM} - 1 8 {outs}")
    for name in fracs:
        sh(f"{SAMTOOLS} index -@4 {tmp / (name + '.bam')}")


# ------------------------------------------------------------------ GangSTR
def original_chunks(sample: str) -> int:
    """GangSTR estimates coverage and insert size per run (= per chunk of regions), so results depend
    on the chunking; the original runs used 32, 48 or 64 chunks (run_gangstr.py --jobs x 4).
    Reuse the person's original count (64 for people without an original run)."""
    n = len(list((GS / "raw" / sample).glob("*.vcf"))) if (GS / "raw" / sample).exists() else 0
    return n or 64


def gangstr_chunks(n: int) -> list[Path]:
    """run_gangstr.split_regions(n), written once per n."""
    rows = (GS / "regions.bed").read_text().splitlines()
    k = -(-len(rows) // n)
    out = []
    for i in range(n):
        p = W / "gangstr_chunks" / str(n) / f"regions.{i:03d}.bed"
        if rows[i * k:(i + 1) * k]:
            if not p.exists():
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("\n".join(rows[i * k:(i + 1) * k]) + "\n")
            out.append(p)
    return out


def infer_sex(aln: str, ref: str = str(REF)) -> str:
    def count(region):
        r = subprocess.run([SAMTOOLS, "view", "-c", "-q", "30", "-T", ref, aln, region],
                           capture_output=True, text=True, check=True)
        return int(r.stdout.strip())
    y, a = count("chrY:2781480-10000000"), count("chr7:30000000-37218520")
    return "M" if a and y / a > 0.10 else "F"


def run_gangstr(bam: Path, sample: str, sex: str, dest: Path, jobs: int, ref: Path = REF,
                read_group_sample: str | None = None, n_chunks: int | None = None, extra: list[str] | None = None) -> int:
    """GangSTR over all bundled repeats (run_gangstr.py settings), parsed to dest (.tsv)."""
    sys.path.insert(0, str(BENCH))
    import run_gangstr as rg
    raw = dest.parent / f"_{dest.stem}"
    raw.mkdir(parents=True, exist_ok=True)

    def one(chunk: Path) -> Path:
        out = raw / chunk.stem
        if not Path(f"{out}.vcf").exists():
            with open(f"{out}.log", "w") as fh:
                subprocess.run([GANGSTR, "--bam", str(bam), "--ref", str(ref), "--regions", str(chunk),
                                "--out", str(out), "--bam-samps", read_group_sample or sample,
                                "--samp-sex", sex, *(extra or [])], stdout=fh, stderr=subprocess.STDOUT, check=False)
        return Path(f"{out}.vcf")

    with ThreadPoolExecutor(jobs) as ex:
        vcfs = list(ex.map(one, gangstr_chunks(n_chunks or original_chunks(sample))))
    missing = [v for v in vcfs if not v.exists()]
    if missing:      # keep the logs of chunks GangSTR failed on (their repeats then have no call)
        log(f"gangstr {sample} -> {dest}: {len(missing)} of {len(vcfs)} chunks produced no VCF")
        with open(dest.parent / f"{dest.stem}.failed_chunks.log", "w") as fo:
            for v in missing:
                lg = Path(str(v)[:-4] + ".log")
                fo.write(f"== {v.stem}\n" + (lg.read_text()[-3000:] if lg.exists() else "(no log)\n"))
    # reuse run_gangstr.parse, writing to dest
    old = rg.WORK
    tmp = dest.parent / f"_parse_{dest.stem}"
    rg.WORK = tmp
    (tmp / "calls").mkdir(parents=True, exist_ok=True)
    (tmp / "regions_index.tsv").write_text((GS / "regions_index.tsv").read_text())
    n = rg.parse(sample, vcfs)
    (tmp / "calls" / f"{sample}.tsv").replace(dest)
    rg.WORK = old
    for f in list(tmp.rglob("*"))[::-1]:
        f.unlink() if f.is_file() else f.rmdir()
    tmp.rmdir()
    for f in raw.iterdir():
        f.unlink()
    raw.rmdir()
    return n


def bam_read_group_sample(bam: str) -> str | None:
    with pysam.AlignmentFile(bam, "rb" if bam.endswith(".bam") else "rc", reference_filename=str(REF)) as a:
        rg = a.header.to_dict().get("RG", [])
    return rg[0].get("SM") if rg else None


# ------------------------------------------------------------------ depth (danbing-tk normalisation)
class Thinned:
    """pysam AlignmentFile whose fetch keeps vntrlen's thinned read pairs (crc32 of seed + name)."""

    def __init__(self, aln, frac: float, seed: int = 1):
        self._aln, self._cut, self._salt = aln, int(frac * 2 ** 32), str(seed).encode()

    def fetch(self, *a, **kw):
        for r in self._aln.fetch(*a, **kw):
            if zlib.crc32(self._salt + r.query_name.encode()) < self._cut:
                yield r

    def __getattr__(self, name):
        return getattr(self._aln, name)


def genome_depth(aln_path: str, frac: float = 1.0, ref: str = str(REF)) -> dict:
    """The research pipeline's genome-wide MAPQ>=20 depth (nuisance.estimate_sample_nuisance:
    3,000 random 2 kb autosomal windows, fixed seed), on the thinned reads."""
    from pipeline.features.nuisance import estimate_sample_nuisance
    mode = "rc" if aln_path.endswith(".cram") else "rb"
    with pysam.AlignmentFile(aln_path, mode, reference_filename=ref) as a:
        src = Thinned(a, frac) if frac < 1 else a
        n = estimate_sample_nuisance(src, "x")
    return {k: n[k] for k in ("depth_mean", "depth_median", "read_length_mode", "insert_median")}


def write_json(p: Path, d: dict) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(d, indent=1))


# GangSTR cannot estimate read length / fragment size from single-end or variable-length reads
# ("Error extracting read length", "Not enough reads ... Please set insert size distribution
# manually") and then makes no calls. A user would supply them; we use the read length vntrlen
# measured for the file and a typical whole-genome fragment size (mean 400, sd 100).
SE_FRAGMENT = ["--insertmean", "400", "--insertsdev", "100"]


def run_gangstr_fallback(bam: Path, sample: str, sex: str, dest: Path, jobs: int, read_length: int | None = None,
                         **kw) -> tuple[int, str]:
    """run_gangstr as is; if it makes no calls, keep that result as <dest>.default_settings.tsv and rerun
    with the read length and fragment size given by hand. Returns (records, 'default' | 'manual')."""
    n = run_gangstr(bam, sample, sex, dest, jobs, **kw)
    if n:
        return n, "default"
    dest.replace(dest.with_suffix(".default_settings.tsv"))
    extra = (["--readlength", str(read_length)] if read_length else []) + SE_FRAGMENT
    log(f"gangstr {sample}: no calls with default settings; rerunning with {' '.join(extra)}")
    return run_gangstr(bam, sample, sex, dest, jobs, extra=extra, **kw), "manual: " + " ".join(extra)

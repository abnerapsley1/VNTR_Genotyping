"""Align FASTQ input to the reference (BWA-MEM, as the 1000 Genomes NYGC data were).

Requires `bwa` and `samtools` on PATH (both in the conda environment).  The BWA index
(~1 h, ~5 GB for GRCh38) is built next to the reference the first time it is needed.
The 1000 Genomes data were aligned ALT-aware: BWA reads <reference>.alt, which tells it that the
reference's `_alt` contigs are alternative copies of primary-chromosome regions, so reads there
keep their primary-chromosome placement and mapping quality.  Without that file, reads in those
regions are split between the two copies with mapping quality 0, which changes the read signals
at hundreds of repeats (found in Test 3: errors several times larger at the most variable repeats).
Output: <workdir>/<sample>.cram (+ .crai), coordinate-sorted, duplicates marked.
BAM/CRAM files aligned to another build can be realigned the same way (realign_sample).
"""
from __future__ import annotations

import hashlib
import shutil
import subprocess
from pathlib import Path

from .checks import InputError


def _need(tool: str) -> str:
    p = shutil.which(tool)
    if not p:
        raise InputError(f"'{tool}' not found on PATH; it is needed to align FASTQ input "
                         "(install with: conda install -c bioconda bwa samtools)")
    return p


def ensure_alt_file(fasta: str | Path) -> None:
    """Refuse to align to a reference with _alt contigs unless BWA's .alt file is next to it."""
    fai = Path(f"{fasta}.fai")
    has_alt = fai.exists() and any(line.split("\t", 1)[0].endswith("_alt") for line in fai.open())
    if not has_alt or Path(f"{fasta}.alt").exists():
        return
    from . import download
    for info in download.registry()["references"].values():
        if Path(info["fasta_url"]).name == Path(fasta).name and info.get("alt_url"):
            print(f"downloading {Path(fasta).name}.alt (BWA's ALT-contig map) ...", flush=True)
            download.fetch_parallel(info["alt_url"], Path(f"{fasta}.alt"), n_streams=1)
            return
    raise InputError(f"{fasta} has ALT contigs but no {Path(fasta).name}.alt file next to it. BWA needs it to "
                     "align as the training data were (ALT-aware); without it reads in ALT regions get "
                     "mapping quality 0 and many repeats are miscalled. Put the reference's .alt file there.")


def ensure_bwa_index(fasta: str | Path) -> None:
    ensure_alt_file(fasta)
    if all(Path(f"{fasta}.{ext}").exists() for ext in ("bwt", "pac", "sa", "ann", "amb")):
        return
    print(f"building BWA index for {fasta} (one-time, about an hour for a human genome) ...", flush=True)
    subprocess.run([_need("bwa"), "index", str(fasta)], check=True)


def align_sample(sample, fasta: str | Path, workdir: Path, threads: int = 8) -> str:
    ensure_bwa_index(fasta)
    workdir.mkdir(parents=True, exist_ok=True)
    out = workdir / f"{sample.sample_id}.cram"
    if out.exists() and Path(f"{out}.crai").exists():
        return str(out)
    reads = f"{sample.fastq1}" + (f" {sample.fastq2}" if sample.fastq2 else "")
    print(f"[{sample.sample_id}] aligning {'paired' if sample.fastq2 else 'single'}-end FASTQ ...", flush=True)
    _bwa_to_cram(sample.sample_id, reads, "", fasta, out, threads)
    return str(out)


def _bwa_to_cram(sample_id: str, reads: str, source_cmd: str, fasta, out: Path, threads: int,
                 bwa_opts: str = "") -> None:
    """BWA-MEM -> fixmate -> sort -> markdup -> CRAM, as for the 1000 Genomes data.
    `source_cmd` (optional) is a shell pipeline whose output BWA reads ('-' in `reads`)."""
    bwa, samtools = _need("bwa"), _need("samtools")
    rg = f"@RG\\tID:{sample_id}\\tSM:{sample_id}\\tPL:ILLUMINA"
    tmp = out.with_suffix(".tmp")
    cmd = (f"{source_cmd + ' | ' if source_cmd else ''}"
           f"{bwa} mem -t {threads} -K 100000000 -Y {bwa_opts}-R '{rg}' {fasta} {reads} | "
           f"{samtools} fixmate -m -u -@ {threads} - - | "
           f"{samtools} sort -l 1 -m 2G -@ {threads} -T {tmp} - | "   # compressed temp files
           f"{samtools} markdup -@ {threads} --reference {fasta} -O cram - {out}.part")
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)
    Path(f"{out}.part").rename(out)
    subprocess.run([samtools, "index", str(out)], check=True)


def realign_sample(sample, fasta: str | Path, workdir: Path, threads: int = 8, paired: bool = True,
                   source_reference: str | None = None) -> str:
    """Realign a BAM/CRAM from another build (hg19, CHM13, ...) to `fasta`.  The primary reads are
    taken out of the file in name order (no FASTQ written) and aligned like FASTQ input.  A CRAM
    needs the FASTA it was made with (`source_reference`).  Result cached in `workdir`."""
    samtools = _need("samtools")
    ensure_bwa_index(fasta)
    workdir.mkdir(parents=True, exist_ok=True)
    src = Path(sample.alignment)
    tag = hashlib.sha1(f"{src.resolve()}|{src.stat().st_mtime_ns if src.exists() else 0}".encode()).hexdigest()[:8]
    out = workdir / f"{sample.sample_id}.{tag}.realigned.cram"
    if out.exists() and Path(f"{out}.crai").exists():
        return str(out)
    if str(src).endswith(".cram") and not source_reference:
        raise InputError(f"{src}: realigning a CRAM needs the FASTA it was made with; give it with "
                         "--cram-reference (or give a BAM or the FASTQ files)")
    ref = f"--reference {source_reference} " if source_reference else ""
    # 0x900: drop secondary/supplementary records so each read is given to BWA once
    if paired:
        # -f: mates are paired in memory as they come (little temporary disk); primary records only
        source = (f"{samtools} collate -f -r 2000000 -u -O -@ {threads} {ref}{src} {out}.collate | "
                  f"{samtools} fastq -@ {threads} -F 0x900 -0 /dev/null -s /dev/null -")
        opts = "-p "        # interleaved pairs
    else:
        source = f"{samtools} fastq -@ {threads} -F 0x900 {ref}{src}"
        opts = ""
    print(f"[{sample.sample_id}] realigning {src.name} to GRCh38 (about 4 hours for a 30x genome "
          f"with {threads} threads; result kept in {workdir}) ...", flush=True)
    _bwa_to_cram(sample.sample_id, "-", source, fasta, out, threads, opts)
    return str(out)

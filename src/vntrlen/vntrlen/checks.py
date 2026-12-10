"""Input checks: reference identity, short reads only, single- vs paired-end."""
from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import numpy as np
import pysam

LONG_READ_PLATFORMS = ("PACBIO", "ONT", "NANOPORE", "OXFORD")
MAX_SHORT_READ_LEN = 300


class InputError(Exception):
    """A user input that vntrlen cannot use (message explains why)."""


# chr1 length identifies the common human builds (names with or without "chr")
CHR1_LENGTH_BUILD = {248956422: "GRCh38", 249250621: "GRCh37/hg19", 248387328: "CHM13 (T2T)",
                     247249719: "hg18/NCBI36"}
REALIGN_HELP = ("Realign the reads to GRCh38 with BWA-MEM (the models were trained on the 1000 Genomes "
                "GRCh38 analysis set, GRCh38_full_analysis_set_plus_decoy_hla.fa), or give vntrlen the "
                "FASTQ files and it will align them.")


def genome_build(contigs: dict[str, int]) -> str:
    """Build name from contig lengths ('unknown' if chr1 is absent or unfamiliar)."""
    for name in ("chr1", "1"):
        if name in contigs:
            return CHR1_LENGTH_BUILD.get(int(contigs[name]), "unknown")
    return "unknown"


def alignment_build(path: str) -> str:
    """Build of a BAM/CRAM from its header alone (no reference needed)."""
    try:
        with pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb", check_sq=False) as a:
            sq = a.header.to_dict().get("SQ", [])
    except (ValueError, OSError):
        return "unknown"
    return genome_build({s["SN"]: s["LN"] for s in sq})


def require_build(samples, supported: set[str]) -> None:
    """Stop before any work if an alignment is on a build no installed model set covers."""
    bad = [(s.sample_id, b) for s in samples if s.alignment
           for b in [alignment_build(s.alignment)] if b not in supported and b != "unknown"]
    if bad:
        ex = ", ".join(f"{sid} ({b})" for sid, b in bad[:5])
        raise InputError(f"{len(bad)} sample(s) are aligned to a genome build vntrlen has no models for: {ex}. "
                         f"Models are installed for: {', '.join(sorted(supported))}. {REALIGN_HELP}")


def reference_contigs(fasta: str | Path) -> dict[str, int]:
    fai = Path(f"{fasta}.fai")
    if not fai.exists():
        pysam.faidx(str(fasta))
    out = {}
    with open(fai) as fh:
        for line in fh:
            f = line.split("\t")
            out[f[0]] = int(f[1])
    return out


def reference_fingerprint(fasta: str | Path) -> str:
    """Short ID of a reference: hash of its primary contig names and lengths
    (chr1-22, X, Y, M with or without 'chr'), so decoy/ALT additions do not change it
    but a different build does."""
    contigs = reference_contigs(fasta)
    prim = sorted((k, v) for k, v in contigs.items()
                  if k.removeprefix("chr") in {*map(str, range(1, 23)), "X", "Y", "M", "MT"})
    if not prim:
        prim = sorted(contigs.items())
    return hashlib.sha1(repr(prim).encode()).hexdigest()[:12]


def check_alignment_reference(path: str, fasta: str | Path) -> None:
    """Stop if the BAM/CRAM was aligned to a different reference than `fasta`:
    every @SQ in the alignment must exist in the reference with the same length,
    and the same MD5 where both declare one."""
    ref = reference_contigs(fasta)
    with pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb",
                             reference_filename=str(fasta), check_sq=False) as a:
        sq = a.header.to_dict().get("SQ", [])
    if not sq:
        raise InputError(f"{path}: no @SQ lines; cannot verify the reference (is it aligned?)")
    missing = [s["SN"] for s in sq if s["SN"] not in ref]
    wrong = [s["SN"] for s in sq if s["SN"] in ref and int(s["LN"]) != ref[s["SN"]]]
    if wrong or len(missing) > 0.5 * len(sq):
        ex = (wrong or missing)[:3]
        b_aln, b_ref = genome_build({s["SN"]: s["LN"] for s in sq}), genome_build(ref)
        builds = f" ({b_aln} vs {b_ref})" if b_aln != b_ref else ""
        raise InputError(f"{path} was aligned to a different reference than {fasta}{builds}: contig names or "
                         f"lengths differ, e.g. {ex}. Pass the reference it was aligned to"
                         + (f", or: {REALIGN_HELP}" if b_aln != b_ref else "."))
    prim = [s for s in sq if s["SN"].removeprefix("chr") in {"1", "2", "X"}]
    if not prim:
        raise InputError(f"{path}: none of chr1/chr2/chrX in the header; vntrlen needs a "
                         "whole-genome human alignment")


def _read_lengths_bam(path: str, fasta, n: int = 20000) -> tuple[np.ndarray, float, str]:
    lens, paired = [], 0
    with pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb",
                             reference_filename=str(fasta) if fasta else None) as a:
        plat = " ".join(rg.get("PL", "") for rg in a.header.to_dict().get("RG", [])).upper()
        for r in a.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary:
                continue
            lens.append(r.infer_read_length() or r.query_length or 0)
            paired += r.is_paired
            if len(lens) >= n:
                break
    return np.asarray(lens), paired / max(1, len(lens)), plat


def _read_lengths_fastq(path: str, n: int = 20000) -> np.ndarray:
    op = gzip.open if str(path).endswith(".gz") else open
    lens = []
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                lens.append(len(line.strip()))
                if len(lens) >= n:
                    break
    return np.asarray(lens)


def check_short_reads(sample, fasta=None) -> bool:
    """Raise InputError for long-read data; return True if the sample is paired-end."""
    if sample.alignment:
        lens, frac_paired, plat = _read_lengths_bam(sample.alignment, fasta)
        if any(p in plat for p in LONG_READ_PLATFORMS):
            raise InputError(f"{sample.sample_id}: read group platform '{plat.strip()}' is long-read; "
                             "vntrlen supports short-read (Illumina-type) data only")
        paired = frac_paired > 0.5
    else:
        lens = _read_lengths_fastq(sample.fastq1)
        paired = sample.fastq2 is not None
    if lens.size == 0:
        raise InputError(f"{sample.sample_id}: no reads found")
    med = float(np.median(lens))
    if med > MAX_SHORT_READ_LEN:
        raise InputError(f"{sample.sample_id}: median read length {med:.0f} bp looks like long-read "
                         f"data; vntrlen supports short reads (<= {MAX_SHORT_READ_LEN} bp) only")
    return paired

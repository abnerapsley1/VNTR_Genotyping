"""Input checks: reference identity, short reads only, single- vs paired-end."""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pysam

from . import contigs as ctg, paths

LONG_READ_PLATFORMS = ("PACBIO", "ONT", "NANOPORE", "OXFORD")
MAX_SHORT_READ_LEN = 1000   # long reads are kb-scale; Ultima single-end reads have a median of ~310 bp


class InputError(Exception):
    """A user input that vntrlen cannot use (message explains why)."""


# chr1 length identifies the common human builds (names with or without "chr")
CHR1_LENGTH_BUILD = {248956422: "GRCh38", 249250621: "GRCh37/hg19", 248387328: "CHM13 (T2T)",
                     247249719: "hg18/NCBI36"}
REALIGN_HELP = ("Add --realign and vntrlen realigns the reads to GRCh38 with BWA-MEM (about 4 hours per "
                "30-40x genome; a CRAM also needs --cram-reference, the FASTA it was made with), or give it "
                "the FASTQ files, or realign them yourself to the 1000 Genomes GRCh38 analysis set "
                "(GRCh38_full_analysis_set_plus_decoy_hla.fa).")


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
    (chr1-22, X, Y, M; '1'-style names count as 'chr1'), so decoy/ALT additions and the
    naming style do not change it but a different build does."""
    contigs = reference_contigs(fasta)
    prim = sorted((ctg.canonical(k), v) for k, v in contigs.items()
                  if k.removeprefix("chr") in {*ctg.PRIMARY, "M", "MT"})
    if not prim:
        prim = sorted(contigs.items())
    return hashlib.sha1(repr(prim).encode()).hexdigest()[:12]


def reference_md5(fasta: str | Path, names) -> dict[str, str]:
    """MD5 of each named contig's sequence as in @SQ M5 tags (upper case), cached per reference."""
    cache = paths.cache_dir() / "reference_md5" / f"{reference_fingerprint(fasta)}.json"
    have = json.loads(cache.read_text()) if cache.exists() else {}
    todo = [n for n in names if n not in have]
    if todo:
        fa = pysam.FastaFile(str(fasta))
        for n in todo:
            if n in fa.references:
                have[n] = hashlib.md5(fa.fetch(n).upper().encode()).hexdigest()
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(have, indent=1))
    return {n: have[n] for n in names if n in have}


def _header_sq(path: str) -> list[dict]:
    with pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb", check_sq=False) as a:
        return a.header.to_dict().get("SQ", [])


def check_alignment_reference(path: str, fasta: str | Path, decode_ref: str | None = None) -> dict:
    """Stop if the BAM/CRAM was aligned to a different genome build than `fasta`; otherwise
    describe which version of it the reads were aligned to.

    Contigs are compared by name (either spelling, 'chr1' or '1') and length, and by
    sequence MD5 where the header gives one. Returns a description with `same_as_models`
    False when the alignment's reference is another version of the build (e.g. GRCh38
    without ALT contigs, or with regions masked differently): the reads then sit
    differently in some regions than in the data the models were trained on.
    `subset_of_models` is True when that other version is only the models' reference with
    contigs removed (sequences MD5-confirmed), a case validated to work as well."""
    ref = {ctg.canonical(k): (k, v) for k, v in reference_contigs(fasta).items()}
    sq = _header_sq(path)
    if not sq:
        raise InputError(f"{path}: no @SQ lines; cannot verify the reference (is it aligned?)")
    aln = {ctg.canonical(s["SN"]): s for s in sq}
    extra = [n for n in aln if n not in ref]                  # in the alignment's reference only
    absent = [n for n in ref if n not in aln]                 # in the models' reference only
    wrong = [aln[n]["SN"] for n in aln if n in ref and int(aln[n]["LN"]) != ref[n][1]]
    # the build is decided by the main chromosomes; extra contigs (decoys, unplaced, ALT) are allowed
    main = [f"chr{c}" for c in [*range(1, 23), "X"]]
    n_main = sum(n in aln for n in main)
    if wrong or (n_main < len(main) and n_main < 0.5 * len(sq)):
        ex = (wrong or [s["SN"] for s in sq])[:3]
        b_aln = genome_build({s["SN"]: s["LN"] for s in sq})
        b_ref = genome_build({k: v for k, v in ref.values()})
        builds = f" ({b_aln} vs {b_ref})" if b_aln != b_ref else ""
        raise InputError(f"{path} was aligned to a different reference than {fasta}{builds}: contig names or "
                         f"lengths differ, e.g. {ex}. Pass the reference it was aligned to"
                         + (f", or: {REALIGN_HELP}" if b_aln != b_ref else "."))
    if n_main < len(main):
        raise InputError(f"{path}: the header lacks {', '.join(n for n in main if n not in aln)[:80]}; vntrlen "
                         "needs a whole-genome human alignment with chromosomes named 'chr1' or '1'")
    # sequence check of the primary chromosomes, where the header carries MD5s
    prim = [n for n in aln if n in ref and n.removeprefix("chr") in {*ctg.PRIMARY, "M"} and aln[n].get("M5")]
    ours = reference_md5(fasta, [ref[n][0] for n in prim]) if prim else {}
    seq_differs = [n for n in prim if ours.get(ref[n][0]) and aln[n]["M5"].lower() != ours[ref[n][0]]]
    # contigs whose names differ (e.g. 'chrUn_KI270302v1' vs 'KI270302.1') count as shared when
    # their MD5s match
    if (extra or absent) and all(aln[n].get("M5") for n in extra):
        md5_ref = {v: k for k, v in reference_md5(fasta, [k for k, _ in ref.values()]).items()}
        hit = {aln[n]["M5"].lower(): n for n in extra if aln[n]["M5"].lower() in md5_ref}
        extra = [n for n in extra if aln[n]["M5"].lower() not in md5_ref]
        absent = [n for n in absent if ref[n][0] not in {md5_ref[m] for m in hit}]
    renamed = any(s["SN"] != ctg.canonical(s["SN"]) for s in sq)
    same = not (extra or absent or seq_differs)
    # the models' reference with contigs removed (e.g. primary chromosomes only, or no ALT/decoy
    # contigs): every contig is one of the models', and the primary chromosomes' sequences are
    # confirmed identical by MD5.  Validated (VALIDATION.md, Test 3): not flagged.
    primary = [n for n in aln if n.removeprefix("chr") in ctg.PRIMARY]
    subset = (not same and not extra and not seq_differs and bool(ours)
              and all(aln[n].get("M5") for n in primary))
    parts = []
    if renamed:
        parts.append("chromosomes named '1' rather than 'chr1'")
    if extra or absent:
        alt = sum(n.endswith("_alt") for n in ref)
        parts.append(f"{len(sq):,} contigs vs {len(ref):,} in the models' reference"
                     + (" (no ALT contigs)" if alt and not any(n.endswith("_alt") for n in aln) else ""))
    if seq_differs:
        parts.append(f"sequence differs on {', '.join(seq_differs[:6])}{' ...' if len(seq_differs) > 6 else ''} "
                     "(usually regions masked differently)")
    if same:
        summary = "same reference as the models" + (f" ({parts[0]})" if parts else "")
    elif subset:
        summary = "the models' reference with contigs removed: " + "; ".join(parts) + \
            "; primary chromosomes identical"
    else:
        summary = "another version of GRCh38: " + "; ".join(parts)
    if path.endswith(".cram") and seq_differs and not decode_ref:
        raise InputError(f"{path} is a CRAM made with a reference whose sequence differs from the models' "
                         f"reference on {', '.join(seq_differs[:3])}; its reads cannot be decoded without it. "
                         "Give that FASTA with --cram-reference (vntrlen still uses its own reference for "
                         "everything else), or convert the CRAM to BAM.")
    return dict(same_as_models=same, subset_of_models=subset, summary=summary, chromosome_names="1" if renamed else "chr1",
                n_contigs=len(sq), n_contigs_not_in_models_reference=len(extra),
                n_models_contigs_absent=len(absent), md5_checked=bool(ours), sequence_differs=seq_differs)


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


def check_short_reads(sample, fasta=None, decode_ref=None) -> bool:
    """Raise InputError for long-read data; return True if the sample is paired-end."""
    if sample.alignment:
        lens, frac_paired, plat = _read_lengths_bam(sample.alignment, decode_ref or fasta)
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

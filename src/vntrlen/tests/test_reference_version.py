"""Other GRCh38 versions: chromosome spelling ('1' vs 'chr1') and the reference-version check."""
import hashlib

import pysam
import pytest

from vntrlen import bed as bedmod, checks, contigs
from vntrlen.checks import InputError

SEQ = {"chr1": "ACGT" * 300, "chr2": "GGCCAATT" * 100, "chrX": "AC" * 400,
       **{f"chr{i}": "ACGTTGCA" * 20 + "A" * i for i in range(3, 23)}, "chr1_KI270706v1_random": "T" * 200}


@pytest.fixture(autouse=True)
def _home(tmp_path, monkeypatch):
    monkeypatch.setenv("VNTRLEN_HOME", str(tmp_path / "home"))


def _fasta(path, seqs, rename=lambda n: n):
    with open(path, "w") as fh:
        for n, s in seqs.items():
            fh.write(f">{rename(n)}\n{s}\n")
    pysam.faidx(str(path))
    return str(path)


def _md5(s):
    return hashlib.md5(s.upper().encode()).hexdigest()


def _bam(path, seqs, rename=lambda n: n, m5=True, ref=None):
    sq = [{"SN": rename(n), "LN": len(s), **({"M5": _md5(s)} if m5 else {})} for n, s in seqs.items()]
    mode = "wc" if str(path).endswith(".cram") else "wb"
    with pysam.AlignmentFile(str(path), mode, header={"HD": {"VN": "1.6"}, "SQ": sq}, reference_filename=ref):
        pass
    return str(path)


def _nochr(n):
    return n.removeprefix("chr") if n.removeprefix("chr") in contigs.PRIMARY else n


def test_canonical_names():
    assert [contigs.canonical(n) for n in ("1", "chr1", "X", "MT", "chrM", "KI270706.1")] == \
        ["chr1", "chr1", "chrX", "chrM", "chrM", "KI270706.1"]
    names = contigs.ContigNames(["1", "2", "MT"])
    assert names.get("chr1") == "1" and names.get("chrM") == "MT" and names.get("chr3") is None


def test_named_fasta_and_fingerprint_accept_either_spelling(tmp_path):
    ours = _fasta(tmp_path / "ours.fa", SEQ)
    theirs = _fasta(tmp_path / "theirs.fa", SEQ, _nochr)
    assert contigs.NamedFasta(theirs).fetch("chr2", 0, 8) == "GGCCAATT"
    assert contigs.NamedFasta(ours).fetch("2", 0, 8) == "GGCCAATT"
    assert checks.reference_fingerprint(ours) == checks.reference_fingerprint(theirs)


def test_bed_with_1_style_names(tmp_path):
    p = tmp_path / "r.bed"
    p.write_text("1\t100\t200\nchrX\t5\t50\n")
    b = bedmod.read_bed(p)
    assert b["chrom"].to_list() == ["chr1", "chrX"]
    assert b["locus_id"].to_list() == ["1:101-200", "chrX:6-50"]   # IDs keep the user's spelling


def test_same_reference_in_either_spelling(tmp_path):
    ref = _fasta(tmp_path / "ref.fa", SEQ)
    info = checks.check_alignment_reference(_bam(tmp_path / "a.bam", SEQ), ref)
    assert info["same_as_models"] and info["md5_checked"] and info["chromosome_names"] == "chr1"
    info = checks.check_alignment_reference(_bam(tmp_path / "b.bam", SEQ, _nochr), ref)
    assert info["same_as_models"] and info["chromosome_names"] == "1"


def test_other_version_is_described_not_refused(tmp_path):
    ref = _fasta(tmp_path / "ref.fa", SEQ)
    fewer = {k: v for k, v in SEQ.items() if "random" not in k}
    info = checks.check_alignment_reference(_bam(tmp_path / "a.bam", fewer, m5=False), ref)
    assert not info["same_as_models"] and "23 contigs vs 24" in info["summary"] and not info["md5_checked"]
    masked = dict(SEQ, chr2="N" * 800)
    info = checks.check_alignment_reference(_bam(tmp_path / "b.bam", masked), ref)
    assert not info["same_as_models"] and info["sequence_differs"] == ["chr2"]


def test_cram_with_different_sequence_needs_its_reference(tmp_path):
    ref = _fasta(tmp_path / "ref.fa", SEQ)
    masked = dict(SEQ, chr2="N" * 800)
    theirs = _fasta(tmp_path / "theirs.fa", masked)
    cram = _bam(tmp_path / "a.cram", masked, ref=theirs)
    with pytest.raises(InputError, match="--cram-reference"):
        checks.check_alignment_reference(cram, ref)
    assert not checks.check_alignment_reference(cram, ref, decode_ref=theirs)["same_as_models"]


def test_other_build_still_refused(tmp_path):
    ref = _fasta(tmp_path / "ref.fa", SEQ)
    longer = {k: v + "A" for k, v in SEQ.items()}
    with pytest.raises(InputError, match="different reference"):
        checks.check_alignment_reference(_bam(tmp_path / "a.bam", longer), ref)


def test_renamed_extra_contigs_match_by_md5(tmp_path):
    ref = _fasta(tmp_path / "ref.fa", SEQ)
    ens = lambda n: "KI270706.1" if "KI270706" in n else _nochr(n)   # Ensembl-style names
    assert checks.check_alignment_reference(_bam(tmp_path / "a.bam", SEQ, ens), ref)["same_as_models"]
    assert not checks.check_alignment_reference(_bam(tmp_path / "b.bam", SEQ, ens, m5=False), ref)["same_as_models"]


def test_models_reference_with_contigs_removed_is_not_flagged(tmp_path):
    ref = _fasta(tmp_path / "ref.fa", SEQ)
    fewer = {k: v for k, v in SEQ.items() if "random" not in k}       # e.g. primary chromosomes only
    info = checks.check_alignment_reference(_bam(tmp_path / "a.bam", fewer), ref)
    assert not info["same_as_models"] and info["subset_of_models"] and "contigs removed" in info["summary"]
    # not when the sequences cannot be confirmed, differ, or a contig is added
    assert not checks.check_alignment_reference(_bam(tmp_path / "b.bam", fewer, m5=False), ref)["subset_of_models"]
    masked = dict(fewer, chr2="N" * 800)
    assert not checks.check_alignment_reference(_bam(tmp_path / "c.bam", masked), ref)["subset_of_models"]
    added = dict(fewer, chrEBV="ACGT" * 50)
    assert not checks.check_alignment_reference(_bam(tmp_path / "d.bam", added), ref)["subset_of_models"]
    assert not checks.check_alignment_reference(_bam(tmp_path / "e.bam", SEQ), ref)["subset_of_models"]

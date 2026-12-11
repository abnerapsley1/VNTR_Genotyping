"""Alignment needs BWA's .alt file when the reference has ALT contigs (vntrlen.align.ensure_alt_file)."""
import pysam
import pytest

from vntrlen import align
from vntrlen.checks import InputError


def _fasta(path, names):
    path.write_text("".join(f">{n}\n{'ACGT' * 30}\n" for n in names))
    pysam.faidx(str(path))
    return path


def test_reference_with_alt_contigs_needs_alt_file(tmp_path):
    fa = _fasta(tmp_path / "mine.fa", ["chr1", "chr1_KI270762v1_alt"])
    with pytest.raises(InputError, match=r"\.alt"):
        align.ensure_alt_file(fa)
    (tmp_path / "mine.fa.alt").write_text("")
    align.ensure_alt_file(fa)


def test_reference_without_alt_contigs_is_fine(tmp_path):
    align.ensure_alt_file(_fasta(tmp_path / "noalt.fa", ["chr1", "chr2"]))

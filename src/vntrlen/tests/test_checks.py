"""Genome-build detection and the up-front build check (vntrlen.checks)."""
import pysam
import pytest

from vntrlen import checks
from vntrlen.checks import InputError
from vntrlen.samples import Sample


def _header_only_bam(path, chr1_len, prefix="chr"):
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": f"{prefix}1", "LN": chr1_len}, {"SN": f"{prefix}2", "LN": 1000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass
    return str(path)


@pytest.mark.parametrize("length, build", [
    (248956422, "GRCh38"), (249250621, "GRCh37/hg19"), (248387328, "CHM13 (T2T)"), (12345, "unknown")])
def test_genome_build_from_chr1_length(length, build):
    assert checks.genome_build({"chr1": length}) == build
    assert checks.genome_build({"1": length}) == build


def test_genome_build_without_chr1():
    assert checks.genome_build({"chrX": 156040895}) == "unknown"


def test_alignment_build_reads_header(tmp_path):
    assert checks.alignment_build(_header_only_bam(tmp_path / "a.bam", 248387328)) == "CHM13 (T2T)"
    assert checks.alignment_build(_header_only_bam(tmp_path / "b.bam", 249250621, prefix="")) == "GRCh37/hg19"


def test_require_build_refuses_other_builds_with_instructions(tmp_path):
    ok = Sample("ok", alignment=_header_only_bam(tmp_path / "ok.bam", 248956422))
    t2t = Sample("t2t", alignment=_header_only_bam(tmp_path / "t2t.bam", 248387328))
    checks.require_build([ok], {"GRCh38"})
    with pytest.raises(InputError, match=r"t2t \(CHM13 \(T2T\)\).*Realign the reads to GRCh38"):
        checks.require_build([ok, t2t], {"GRCh38"})


def test_require_build_lets_unknown_builds_and_fastq_through(tmp_path):
    odd = Sample("odd", alignment=_header_only_bam(tmp_path / "odd.bam", 12345))
    fq = Sample("fq", fastq1=str(tmp_path / "r1.fq"))
    checks.require_build([odd, fq], {"GRCh38"})

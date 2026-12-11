"""Coordinate conversion between builds (vntrlen.liftover) on a small hand-made chain."""
import polars as pl
import pytest

from vntrlen import liftover as lo

# source chr1: block 1000-2000 -> 1000-2000; gap of 100 bp (source) vs 300 bp (other build);
# block 2100-4000 -> 2300-4200.  The "repeat" in the gap has 3x the length in the other build.
FWD = """chain 1000 chr1 10000 + 1000 4000 chr1 10000 + 1000 4200 1
1000 100 300
1900

"""
# reverse strand: source 1000-2000 aligns to the minus strand of chr2, positions 0-1000 from its end
REV = """chain 1000 chr1 10000 + 1000 2000 chr2 10000 - 0 1000 2
1000

"""


@pytest.fixture
def fwd(tmp_path):
    p = tmp_path / "fwd.chain"
    p.write_text(FWD)
    return lo.Chain(p)


def test_inside_block(fwd):
    assert fwd.lift("chr1", 1200, 1300) == ("chr1", 1200, 1300, "ok")


def test_repeat_across_gap_is_resized(fwd):
    # start in block 1, last base in block 2: the other build has 200 extra bp in between
    assert fwd.lift("chr1", 1950, 2150) == ("chr1", 1950, 2350, "resized")


def test_repeat_inside_gap_anchors_on_flanks(fwd):
    # both ends in the gap: the interval becomes the whole gap in the other build
    assert fwd.lift("chr1", 2020, 2080) == ("chr1", 2000, 2300, "resized")


def test_too_little_flank_is_unmapped(fwd):
    # the chain starts at 1000: no aligned sequence on the left of this repeat
    assert fwd.lift("chr1", 1000, 1050)[3] == "unmapped"
    assert fwd.lift("chr5", 1000, 1050)[3] == "unmapped"


def test_reverse_strand(tmp_path):
    p = tmp_path / "rev.chain"
    p.write_text(REV)
    ch = lo.Chain(p)
    # source 1700-1800 -> 700-800 on the minus strand -> 9200-9300 on the plus strand
    assert ch.lift("chr1", 1700, 1800) == ("chr2", 9200, 9300, "ok")


def test_lift_table_accepts_names_without_chr(fwd, monkeypatch):
    monkeypatch.setattr(lo, "chain_for", lambda s, d: fwd)
    df = pl.DataFrame({"chrom": ["1", "chr1"], "start": [1200, 2020], "end": [1300, 2080]})
    out = lo.lift_table(df, "hg19", "GRCh38")
    assert out["lift_chrom"].to_list() == ["chr1", "chr1"]
    assert out["lift_start"].to_list() == [1200, 2000]
    assert out["lift_status"].to_list() == ["ok", "resized"]


def test_build_names():
    assert lo.canonical_build("GRCh37") == "hg19"
    assert lo.canonical_build("hs1") == "CHM13"
    assert lo.canonical_build("hg38") == "GRCh38"
    with pytest.raises(SystemExit):
        lo.canonical_build("mm10")

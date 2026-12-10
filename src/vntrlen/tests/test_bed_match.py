"""BED parsing, motif inference (vntrlen.bed) and repeat matching (vntrlen.store.match)."""
import json

import polars as pl
import pysam
import pytest

from vntrlen import bed as bedmod
from vntrlen import store


def _write(tmp_path, text, name="r.bed"):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_read_bed_optional_columns(tmp_path):
    b = bedmod.read_bed(_write(tmp_path, "chr1\t100\t200\n"
                                         "chr1\t300\t400\t30\n"
                                         "chr1\t500\t600\t.\tacgt,ACGA\tmyname\n"))
    assert b["locus_id"].to_list() == ["chr1:101-200", "chr1:301-400", "chr1:501-600"]
    assert b["period"].to_list() == [None, 30, 4]          # period from the first motif if not given
    assert b["motifs"].to_list() == [None, None, "ACGT,ACGA"]
    assert b["name"].to_list() == [None, None, "myname"]


@pytest.mark.parametrize("line, msg", [("chr1\t100\n", "at least 3"), ("chr1\t200\t100\n", "end <= start"),
                                       ("chr1\t1\t9\t4\tAXGT\n", "column 5"), ("chr1\t1\t9\t0\n", ">= 1")])
def test_read_bed_errors(tmp_path, line, msg):
    with pytest.raises(ValueError, match=msg):
        bedmod.read_bed(_write(tmp_path, line))


def test_infer_period_and_consensus():
    motif = "GGCCTCTGAGGTCAGGGACTGTG"                                  # 23 bp
    seq = motif * 9 + motif[:10]
    seq = seq[:50] + "A" + seq[51:]                                   # one mismatch
    assert bedmod.infer_period(seq) == 23
    assert bedmod.consensus_motif(seq, 23) == motif
    assert bedmod.infer_period("ACACACACACACAC") == 2                 # not 4, 6, ...


def test_fill_motifs_from_reference(tmp_path):
    motif = "TTAGGGCCA"
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "G" * 50 + motif * 12 + "C" * 50 + "\n")
    pysam.faidx(str(fa))
    b = bedmod.read_bed(_write(tmp_path, f"chr1\t50\t{50 + 9 * 12}\nchr1\t50\t{50 + 9 * 12 - 1}\t9\tTTAGGGCCA\n"))
    f = bedmod.fill_motifs(b, str(fa))
    assert f["period"].to_list() == [9, 9]
    assert f["motifs"].to_list() == [motif, motif]
    assert f["motif_source"].to_list() == ["inferred", "bed"]
    assert f["ref_n_frac"].to_list() == [0.0, 0.0]
    with pytest.raises(ValueError, match="no motif"):
        bedmod.to_targets(b)


def test_fill_motifs_marks_reference_gaps(tmp_path):
    fa = tmp_path / "gap.fa"
    fa.write_text(">chr1\n" + "N" * 300 + "ACGTTGCA" * 20 + "\n")
    pysam.faidx(str(fa))
    f = bedmod.fill_motifs(bedmod.read_bed(_write(tmp_path, "chr1\t0\t200\nchr1\t300\t460\n")), str(fa))
    assert f["ref_n_frac"].to_list() == [1.0, 0.0]
    assert f["motifs"][1] == "ACGTTGCA"


@pytest.fixture
def model_home(tmp_path, monkeypatch):
    monkeypatch.setenv("VNTRLEN_HOME", str(tmp_path / "home"))

    def make(name, source, created, loci):
        d = tmp_path / "home" / "models" / "fp1" / name
        d.mkdir(parents=True)
        (d / "manifest.json").write_text(json.dumps(dict(name=name, source=source, created=created,
                                                         reference_fingerprint="fp1")))
        pl.DataFrame(loci, schema={"locus_id": pl.Utf8, "chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64,
                                   "period": pl.Int64}, orient="row").write_parquet(d / "loci.parquet")
    make("shipped", "shipped", "2026-10-23T00:00:00+00:00",
         [("chr1:1001-2000", "chr1", 1000, 2000, 30), ("chr1:5001-5100", "chr1", 5000, 5100, 10),
          ("chr2:1001-1500", "chr2", 1000, 1500, 50)])
    make("mine", "user", "2026-12-01T00:00:00+00:00", [("chr2:1001-1500", "chr2", 1000, 1500, 50)])


def _bed(rows):
    df = pl.DataFrame(rows, schema={"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "period": pl.Int64},
                      orient="row")
    return df.with_columns(locus_id=pl.col("chrom") + ":" + (pl.col("start") + 1).cast(pl.Utf8) + "-"
                           + pl.col("end").cast(pl.Utf8))


def test_match_exact_overlap_and_none(model_home):
    bed = _bed([("chr1", 1000, 2000, 30),      # exact
                ("chr1", 1050, 2100, None),    # shifted, no period given -> overlap
                ("chr1", 1050, 2101, 60),      # shifted but motif length differs -> none
                ("chr1", 1000, 1300, 30),      # overlaps < half of the longer repeat -> none
                ("chr1", 5005, 5100, 11),      # within 1 bp of motif length -> overlap
                ("chr3", 1, 100, None)])       # nothing there -> none
    m = store.match("fp1", bed).to_dicts()
    assert [r["match"] for r in m] == ["exact", "overlap", "none", "none", "overlap", "none"]
    assert m[1]["model_locus_id"] == "chr1:1001-2000" and m[1]["overlap"] == pytest.approx(950 / 1050)
    assert m[4]["model_locus_id"] == "chr1:5001-5100"


def test_match_prefers_newest_user_set_unless_set_given(model_home):
    bed = _bed([("chr2", 1000, 1500, 50)])
    assert store.match("fp1", bed)["model_set"].to_list() == ["mine"]
    assert store.match("fp1", bed, model_set="shipped")["model_set"].to_list() == ["shipped"]

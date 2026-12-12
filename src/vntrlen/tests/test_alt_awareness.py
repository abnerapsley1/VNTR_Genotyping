"""Detecting alignments made without ALT-awareness (VALIDATION.md, Test 2 F)."""
import polars as pl
import pysam

from vntrlen import conditions

SITES = [["chr1", 1000], ["chr1", 5000]]


def _bam(path, mapq, alt_contig=True, n=150):
    sq = [{"SN": "chr1", "LN": 10000}] + ([{"SN": "chr1_KI270706v1_alt", "LN": 5000}] if alt_contig else [])
    reads = []
    for i in range(n):
        r = pysam.AlignedSegment()
        r.query_name = f"r{i}"
        r.query_sequence = "A" * 50
        r.flag = 0
        r.reference_id = 0
        r.reference_start = (1000 if i % 2 else 5000) + i % 100
        r.mapping_quality = mapq
        r.cigar = [(0, 50)]
        r.query_qualities = pysam.qualitystring_to_array("I" * 50)
        reads.append(r)
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": sq}) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(path))
    return str(path)


def test_not_alt_aware_is_detected(tmp_path):
    res = conditions.alt_awareness(_bam(tmp_path / "a.bam", 0), sites=SITES)
    assert res["alt_aware"] is False and res["mapq0_share"] == 1.0


def test_alt_aware_passes(tmp_path):
    assert conditions.alt_awareness(_bam(tmp_path / "a.bam", 60), sites=SITES)["alt_aware"] is True


def test_no_alt_contigs_or_too_few_reads_does_not_apply(tmp_path):
    assert conditions.alt_awareness(_bam(tmp_path / "a.bam", 0, alt_contig=False), sites=SITES)["alt_aware"] is None
    assert conditions.alt_awareness(_bam(tmp_path / "b.bam", 0, n=20), sites=SITES)["alt_aware"] is None


def test_near_alt_overlap():
    df = pl.DataFrame({"chrom": ["chr1", "1", "chr1", "chr2"], "start": [100, 150, 500, 100],
                       "end": [120, 160, 600, 120]})
    assert conditions.near_alt(df, [["chr1", 90, 200]]).to_list() == [True, True, False, False]


def test_shipped_regions_and_sites():
    d = conditions.alt_regions()
    assert len(d["sites"]) == 60 and len(d["regions"]) > 100
    assert all(c.startswith("chr") and "_" not in c for c, _, _ in d["regions"])

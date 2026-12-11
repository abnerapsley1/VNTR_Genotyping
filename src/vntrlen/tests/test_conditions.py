"""Sequencing-condition checks (vntrlen.conditions) and read-pair thinning (vntrlen.extract)."""
import pysam
import pytest

from vntrlen import conditions, extract
from vntrlen.checks import InputError

TRAIN = {"n_people": 238, "depth": [29.6, 56.1], "read_length": [150.0, 150.0], "insert_median": [395.0, 463.0],
         "mapq0_frac": [0.026, 0.037], "gc_ratio": [1.05, 1.34], "aligners": ["bwa-mem"],
         "validated_min_depth": 26.6}
GOOD = {"depth": 34.0, "read_length": 150, "insert_median": 438.0, "mapq0_frac": 0.031, "gc_ratio": 1.2,
        "aligner": "bwa-mem", "instrument": "novaseq_6000"}
TRAIN["instruments"] = ["novaseq_6000"]


def test_matching_sample_has_no_flags():
    assert conditions.check(GOOD, "s1", TRAIN) == []


@pytest.mark.parametrize("change, flag", [
    ({"depth": 12.0}, "depth_below_validated:12x"),
    ({"read_length": 100}, "read_length_untested:100bp"),
    ({"insert_median": 300.0}, "fragment_size_untested:300bp"),
    ({"mapq0_frac": 0.08}, "mapping_quality_profile_untested:0.080"),
    ({"gc_ratio": 0.85}, "gc_coverage_untested:0.85"),
    ({"aligner": "dragen"}, "aligner_untested:dragen"),
    ({"instrument": "hiseq_x"}, "instrument_untested:hiseq_x"),
    ({"read_length": 153}, "read_length_untested:153bp"),
])
def test_each_condition_is_flagged(change, flag):
    assert conditions.check({**GOOD, **change}, "s1", TRAIN) == [flag]


def test_unknown_aligner_and_higher_depth_are_not_flagged():
    assert conditions.check({**GOOD, "aligner": "unknown", "depth": 80.0}, "s1", TRAIN) == []


def test_unknown_instrument_and_2x151_are_not_flagged():
    assert conditions.check({**GOOD, "instrument": "unknown", "read_length": 151}, "s1", TRAIN) == []
    old = {k: v for k, v in TRAIN.items() if k != "instruments"}      # conditions.json before instruments
    assert conditions.check({**GOOD, "instrument": "hiseq_x"}, "s1", old) == []


@pytest.mark.parametrize("name, label", [
    ("A00744:46:HV3C3DSXX:2:1167:6894:35446", "novaseq_6000"),
    ("SNA00132:51:HCJ2HDSXX:1:1139:26377:35650", "novaseq_6000"),
    ("ST-E00144:1085:HCF3FCCX2:8:2118:22435:50867", "hiseq_x"),
    ("E00317:956:HCGLKCCXY:2:1112:21237:35256", "hiseq_x"),
    ("K00123:12:HABCDBBXX:1:1101:1000:1000", "hiseq_3000_4000"),
    ("NB501234:7:HXYZABGXX:1:11101:1:1", "nextseq_500"),
    ("LH00123:45:22ABCDLT3:1:1101:1:1", "novaseq_x"),
    ("SRR1234567.15", None),
    ("V300012345L1C001R0010000001", None),
])
def test_instrument_from_read_name(name, label):
    assert conditions.instrument_of(name) == label


def test_no_training_record_means_no_flags():
    assert conditions.check({**GOOD, "depth": 5.0}, "s1", None) == []


def test_exome_like_depth_is_refused():
    with pytest.raises(InputError, match="whole-genome"):
        conditions.check({**GOOD, "depth": 0.2}, "s1", TRAIN)


def test_gc_ratio():
    assert conditions.gc_ratio({"0.325": 1.0, "0.375": 1.0, "0.575": 1.2, "0.625": 1.4}) == pytest.approx(1.3)
    assert conditions.gc_ratio({"0.325": 1.0}) is None
    assert conditions.gc_ratio(None) is None


def test_summarize_ranges_and_provisional_min_depth():
    c = conditions.summarize([{**GOOD, "depth": 30.0}, {**GOOD, "depth": 50.0, "aligner": "unknown"}])
    assert c["depth"] == [30.0, 50.0]
    assert c["aligners"] == ["bwa-mem"]
    assert c["instruments"] == ["novaseq_6000"]
    assert c["validated_min_depth"] == 27.0
    assert conditions.summarize([GOOD], validated_min_depth=10)["validated_min_depth"] == 10


def _toy_bam(path, n_pairs=4000, program="bwa", name="pair{i}"):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100000}],
              "PG": [{"ID": program, "PN": program, "VN": "1"}]}
    reads = []
    for i in range(n_pairs):
        for mate in (1, 2):
            r = pysam.AlignedSegment()
            r.query_name = name.format(i=i)
            r.query_sequence = "A" * 50
            r.flag = 1 | 2 | (64 if mate == 1 else 128)
            r.reference_id = 0
            r.reference_start = (i * 20) % 90000 + (0 if mate == 1 else 200)
            r.mapping_quality = 60
            r.cigar = [(0, 50)]
            r.query_qualities = pysam.qualitystring_to_array("I" * 50)
            reads.append(r)
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(path))
    return str(path)


def test_instrument_from_file(tmp_path):
    assert conditions.instrument(_toy_bam(tmp_path / "a.bam", 10)) == "unknown"     # names like 'pair3'
    assert conditions.instrument(_toy_bam(tmp_path / "b.bam", 10, name="A00744:46:HV3C3DSXX:2:1:1:{i}")) == \
        "novaseq_6000"


def test_aligner_from_header(tmp_path):
    assert conditions.aligner(_toy_bam(tmp_path / "a.bam", 10, "bwa")) == "bwa-mem"
    assert conditions.aligner(_toy_bam(tmp_path / "b.bam", 10, "minimap2")) == "minimap2"
    assert conditions.aligner(_toy_bam(tmp_path / "c.bam", 10, "mytool")) == "unknown"


def test_thinning_keeps_share_of_pairs_with_mates_together(tmp_path, monkeypatch):
    bam = _toy_bam(tmp_path / "t.bam")
    monkeypatch.setenv(extract.DOWNSAMPLE_ENV, "0.25:1")
    with extract._open(bam, "unused.fa") as aln:
        names = [r.query_name for r in aln.fetch("chr1", 0, 100000)]
        assert aln.references == ("chr1",)                      # other attributes pass through
    kept = set(names)
    assert 0.2 < len(kept) / 4000 < 0.3
    assert all(names.count(n) == 2 for n in kept)               # both mates of every kept pair
    with extract._open(bam, "unused.fa") as aln:                # same setting -> same reads
        assert {r.query_name for r in aln.fetch("chr1", 0, 100000)} == kept


def test_thinning_setting_changes_cache_key(tmp_path, monkeypatch):
    bam = _toy_bam(tmp_path / "k.bam", 10)
    targets = [{"locus_id": "chr1:1-100", "motifs": ["ACGT"]}]
    monkeypatch.delenv(extract.DOWNSAMPLE_ENV, raising=False)
    full = extract.cache_key(bam, targets)
    monkeypatch.setenv(extract.DOWNSAMPLE_ENV, "0.5:1")
    half = extract.cache_key(bam, targets)
    monkeypatch.setenv(extract.DOWNSAMPLE_ENV, "1")
    assert full != half and extract.cache_key(bam, targets) == full

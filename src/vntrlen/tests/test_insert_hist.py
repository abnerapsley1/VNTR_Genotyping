"""The sample check keeps a fragment-length histogram (insert_hist) next to its old summary values,
without changing those values or adding model columns."""
import numpy as np
import pysam

from vntrlen.features import nuisance


def _bam(path, frags):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 200_000}]}
    reads = []
    for i, (pos, tl, mq) in enumerate(frags):
        for first in (True, False):
            r = pysam.AlignedSegment()
            r.query_name = f"p{i}"
            r.query_sequence = "A" * 100
            r.query_qualities = pysam.qualitystring_to_array("I" * 100)
            r.reference_id = 0
            r.reference_start = pos if first else pos + tl - 100
            r.cigarstring = "100M"
            r.mapping_quality = mq
            r.flag = 1 | 2 | (64 if first else 128) | (32 if first else 16)
            r.next_reference_id = 0
            r.next_reference_start = pos + tl - 100 if first else pos
            r.template_length = tl if first else -tl
            reads.append(r)
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(path))


def test_histogram_recorded(tmp_path):
    rng = np.random.default_rng(1)
    frags = [(int(p), int(t), 60) for p, t in zip(rng.integers(0, 190_000, 3000), rng.integers(150, 900, 3000))]
    frags += [(1000, 2500, 60), (2000, 3001, 60), (3000, 400, 10)]   # long, beyond the histogram, low MAPQ
    f = tmp_path / "t.bam"
    _bam(f, frags)
    with pysam.AlignmentFile(str(f)) as a:
        n = nuisance.estimate_sample_nuisance(a, "S", n_windows=300, window_bp=2000)
    h = n["insert_hist"]
    assert h["bin_bp"] == 5 and h["max_bp"] == 3000 and h["min_mapq"] == 30
    arr = nuisance.insert_hist_array(h)
    assert arr.size == 601 and arr.sum() > 0 and h["counts"][-1] > 0
    # every counted fragment is a real one (MAPQ>=30, <=3,000 bp), in its bin
    ok = {t // 5 for _, t, mq in frags if mq >= 30 and t <= 3000}
    assert set(np.flatnonzero(arr)) <= ok
    # the summary values still come from the same fragments as before (< 2,000 bp, any MAPQ)
    assert n["insert_median"] is not None and 150 <= n["insert_median"] < 900
    # histogram median agrees with the summary median to within a bin (no low-MAPQ/long ones in the middle)
    c = np.cumsum(arr) / arr.sum()
    assert abs(5 * np.searchsorted(c, 0.5) - n["insert_median"]) <= 10


def test_compact_roundtrip():
    x = np.zeros(601, dtype=np.int64)
    x[[30, 80, 81]] = [4, 7, 1]
    h = nuisance._compact_hist(x)
    assert len(h["counts"]) == 82
    assert (nuisance.insert_hist_array(h) == x).all()
    assert nuisance._compact_hist(np.zeros(601, dtype=np.int64)) is None
    assert nuisance.insert_hist_array(None) is None

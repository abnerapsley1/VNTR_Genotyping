"""Experimental in-repeat read rules (features/irr_rules.py, plan 10b-4): the default rule is unchanged, the
error-tolerant rules score as documented (ExpansionHunter's weighted purity for "eh")."""
import random

import pysam
import pytest

from vntrlen.features import irr_rules as ir
from vntrlen.features import signals

MOTIF = "AGGCT"
K = 5
KM = signals.build_motif_kmers([MOTIF], K)


def _sub(s, i):
    return s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]


def test_cover_matches_old_fraction():
    rng = random.Random(3)
    for _ in range(200):
        s = "".join(rng.choice("ACGT") for _ in range(40)) + MOTIF * 20 + "".join(rng.choice("ACGT") for _ in range(10))
        hit, n, _ = ir.kmer_hits_and_cover(s, KM, K)
        assert hit / n == signals._kmer_frac(s, KM, K)


def test_kcov_one_error_costs_one_base():
    read = (MOTIF * 30)[:150]
    assert ir.kcov_score(read, None, KM, K) == 1.0
    bad = _sub(read, 75)
    assert ir.kcov_score(bad, None, KM, K) == pytest.approx(149 / 150)
    assert signals._kmer_frac(bad, KM, K) == pytest.approx(141 / 146)      # old rule loses 5 k-mers
    q = [40] * 150
    q[75] = 12
    assert ir.kcov_score(bad, q, KM, K) == pytest.approx((149 + 0.75) / 150)


def test_eh_weighted_purity():
    read = (MOTIF * 30)[:150]
    eh = ir.EHPurity([MOTIF])
    assert eh.score01(read, [40] * 150) == 1.0
    rc = read.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert eh.score01(rc, [40] * 150) == 1.0                              # reverse strand
    assert eh.score01(read[2:], [40] * 148) == 1.0                         # any phase
    bad = _sub(read, 75)
    assert eh.score01(bad, [40] * 150) == pytest.approx((148 / 150 + 1) / 2)   # -1 at quality > 20
    q = [40] * 150
    q[75] = 20
    assert eh.score01(bad, q) == pytest.approx((149.5 / 150 + 1) / 2)          # +0.5 at quality <= 20


def _bam(path, reads):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 40_000}]}
    out = []
    for i, (pos, seq) in enumerate(reads):
        r = pysam.AlignedSegment()
        r.query_name = f"r{i}"
        r.query_sequence = seq
        r.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        r.reference_id = 0
        r.reference_start = pos
        r.cigarstring = f"{len(seq)}M"
        r.mapping_quality = 60
        r.flag = 0
        out.append(r)
    out.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as f:
        for r in out:
            f.write(r)
    pysam.index(str(path))


def test_signals_default_unchanged_and_option(tmp_path):
    rng = random.Random(7)
    rep = (MOTIF * 30)[:150]
    reads = [(10_000 + j, rep) for j in range(5)]
    # five reads with 6 errors spread out: still in the repeat, but the old rule drops them
    for j in range(5):
        s = rep
        for p in (10, 35, 60, 85, 110, 135):
            s = _sub(s, p + j)
        reads.append((10_050 + j, s))
    reads += [(int(p), "".join(rng.choice("ACGT") for _ in range(150))) for p in rng.sample(range(2000, 30000), 300)]
    f = tmp_path / "t.bam"
    _bam(f, reads)
    locus = dict(locus_id="L", chrom="chr1", array_start0=10_000, array_end0=10_400, period=5, motifs=[MOTIF],
                 consensus=MOTIF)
    nuis = dict(sample_id="S", insert_median=350.0)
    with pysam.AlignmentFile(str(f)) as a:
        base = signals.extract_locus_signals(a, locus, nuis)
        same = signals.extract_locus_signals(a, locus, nuis, irr_rule="kmer", irr_cuts=(0.1, 0.05))
        kcov = signals.extract_locus_signals(a, locus, nuis, irr_rule="kcov")
        eh = signals.extract_locus_signals(a, locus, nuis, irr_rule="eh")
    assert base == same                                  # "kmer" ignores irr_cuts: the shipped rule
    assert base["irr_count"] == 5 and base["partial_repeat_count"] == 5
    assert kcov["irr_count"] == 10 and kcov["partial_repeat_count"] == 0
    assert eh["irr_count"] == 10
    for k in base:
        if not (k.startswith(("irr_", "partial_", "anchored_irr", "mc_"))):
            assert base[k] == kcov[k], k

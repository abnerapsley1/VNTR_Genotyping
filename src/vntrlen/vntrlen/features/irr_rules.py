"""irr_rules.py -- alternative tests for "this read lies inside the repeat" (in-repeat read, IRR).

EXPERIMENTAL OPTION (plan section 10b-4; not used by default, not shipped).  The default rule stays in
signals.py: a read is in-repeat when >= 80% of its 5-mers are motif 5-mers ("kmer").  One wrong base there
removes up to five 5-mers (~3.4% of a 150-base read), so reads near the cut-off drop out when a machine makes
more errors.

Rules here (each gives a score in [0, 1]; the caller compares it with its own cut-offs):

  "kcov"  error-tolerant k-mer COVER, quality-aware (vntrlen's own adaptation of ExpansionHunter's rule).
          A base is "covered" when at least one motif k-mer that contains it is in the read.  One wrong base
          then uncovers only itself (its neighbours are still covered by k-mers on either side), so it costs
          1/L instead of ~5/L.  Bases that are not covered are weighted as ExpansionHunter does: a base with
          quality <= 20 counts 0.75 (ExpansionHunter's +0.5 on its -1..+1 scale), any other 0.
          score = (covered + 0.75 * uncovered_low_quality) / read length.
          Works with any number of motif variants and unit lengths (the k-mer set holds all of them).

  "eh"    ExpansionHunter's weighted purity, ported exactly (ExpansionHunter master dc477e1,
          ehunter/core/WeightedPurityCalculator.cpp; cut-off 0.90 in ehunter/locus/IrrPairFinder.hh;
          low-quality = base quality <= 20 in ehunter/core/HtsHelpers.cpp decodeRead):
          the read is laid against the motif repeated in phase (every rotation of the motif and of its
          reverse complement; no gaps); per base +1 match, +0.5 mismatch at quality <= 20, -1 other mismatch
          (and -1 for N at quality > 20); purity = best total / read length, in [-1, 1].  Returned here as
          (purity + 1) / 2, so ExpansionHunter's 0.90 is 0.95.  ExpansionHunter scores one motif; VNTR
          catalogue repeats have many motif variants, so the best over the first `eh_max_motifs` motifs is
          taken (the catalogue lists the consensus first).
"""
from __future__ import annotations

import numpy as np

RULES = ("kmer", "kcov", "eh")
EH_LOWQ_MAX = 20                 # ExpansionHunter: quality <= 20 is "low" (lower-cased)
LOWQ_WEIGHT_01 = 0.75            # ExpansionHunter's +0.5 on its -1..+1 scale, on a 0..1 scale

# default cut-offs on the 0..1 score (in-repeat, partial); chosen in plan 10b-4
DEFAULT_CUTS = {"kmer": (0.80, 0.30), "kcov": (0.85, 0.30), "eh": (0.95, 0.70)}

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    _CODE[ord(_b)] = _i
    _CODE[ord(_b.lower())] = _i
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def kmer_hits_and_cover(seq: str, kmers: frozenset, k: int) -> tuple[int, int, list[int]]:
    """(motif k-mer hits, number of k-mer windows, positions of bases NOT covered by any hit).
    hits / windows is exactly signals._kmer_frac."""
    L = len(seq)
    if L < k:
        return 0, 0, list(range(L))
    n = L - k + 1
    hit = 0
    reach = -1
    unc: list[int] = []
    for i in range(L):
        if i < n and seq[i:i + k] in kmers:
            hit += 1
            reach = i + k - 1
        if i > reach:
            unc.append(i)
    return hit, n, unc


def kcov_score(seq: str, quals, kmers: frozenset, k: int, lowq_max: int = EH_LOWQ_MAX,
               lowq_weight: float = LOWQ_WEIGHT_01, unc: list[int] | None = None) -> float:
    """Quality-weighted share of bases covered by motif k-mers (see module doc).  `quals`: per-base
    qualities (array-like) or None (then every uncovered base counts 0)."""
    L = len(seq)
    if L == 0:
        return 0.0
    if unc is None:
        unc = kmer_hits_and_cover(seq, kmers, k)[2]
    s = L - len(unc)
    if unc and quals is not None and lowq_weight:
        s += lowq_weight * sum(1 for i in unc if quals[i] <= lowq_max)
    return s / L


class EHPurity:
    """ExpansionHunter weighted purity against a locus's motifs (see module doc)."""

    def __init__(self, motifs: list[str], max_motifs: int = 10):
        rows = []
        for m in [x.upper() for x in motifs if x][:max_motifs]:
            for u in (m, m.translate(_COMP)[::-1]):
                for r in range(len(u)):
                    rows.append(u[r:] + u[:r])
        self._units = list(dict.fromkeys(rows))
        self._mat = np.zeros((0, 0), dtype=np.uint8)

    def _matrix(self, L: int) -> np.ndarray:
        if self._mat.shape[1] < L:
            L2 = max(L, 160)
            tiled = [(u * (L2 // len(u) + 1))[:L2] for u in self._units]
            self._mat = _CODE[np.frombuffer("".join(tiled).encode(), dtype=np.uint8)].reshape(len(tiled), L2)
            self._mat[self._mat == 4] = 5          # a non-ACGT motif base never equals a read base
        return self._mat[:, :L]

    def score01(self, seq: str, quals) -> float:
        L = len(seq)
        if L == 0 or not self._units:
            return 0.0
        q = _CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]
        low = (np.asarray(quals) <= EH_LOWQ_MAX) if quals is not None else np.zeros(L, bool)
        match = self._matrix(L) == q
        n_low = int(low.sum())
        m_all = match.sum(1)
        m_low = match[:, low].sum(1) if n_low else 0
        # +1 match; mismatch: +0.5 if low quality else -1
        score = m_all + 0.5 * (n_low - m_low) - ((L - n_low) - (m_all - m_low))
        purity = float(score.max()) / L
        return (purity + 1.0) / 2.0


def make_read_scorer(rule: str, motifs: list[str], kmers: frozenset, k: int, irr_cut: float, part_cut: float,
                     eh_max_motifs: int = 10, eh_prefilter: float = 0.20):
    """A function (pysam read, its sequence) -> score on 0..1, exact where it matters for the two cut-offs.
    Base qualities are read only when they can change which side of a cut-off the read falls."""
    if rule == "kcov":
        def score(r, seq):
            L = len(seq)
            if L == 0:
                return 0.0
            unc = kmer_hits_and_cover(seq, kmers, k)[2]
            s0 = (L - len(unc)) / L
            if s0 >= irr_cut or s0 + LOWQ_WEIGHT_01 * len(unc) / L < part_cut:
                return s0                          # qualities cannot move it across a cut-off
            return kcov_score(seq, r.query_qualities, kmers, k, unc=unc)
        return score
    if rule == "eh":
        eh = EHPurity(motifs, eh_max_motifs)

        def score(r, seq):
            L = len(seq)
            if L < k:
                return 0.0
            hit, n, _ = kmer_hits_and_cover(seq, kmers, k)
            if hit < eh_prefilter * n:             # cheap pre-filter: far from the motif
                return 0.0
            return eh.score01(seq, r.query_qualities)
        return score
    raise ValueError(f"unknown irr_rule {rule!r}; one of {RULES}")

"""Add-on model for NEAT 4.8.1 (NEAT itself is not changed): fragment lengths drawn from a person's
measured fragment-length histogram instead of NEAT's bell curve.

NEAT loads the fragment model with pickle and calls .generate_fragments(n, rng); it also reads
.fragment_mean / .fragment_st_dev.  This module must be importable by NEAT's worker processes
(PYTHONPATH includes this folder; see simulate.py).
"""
from __future__ import annotations

import numpy as np
from neat.models import FragmentLengthModel


class EmpiricalFragmentLengthModel(FragmentLengthModel):
    def __init__(self, lengths: np.ndarray, counts: np.ndarray):
        lengths = np.asarray(lengths, dtype=np.int64)
        p = np.asarray(counts, dtype=np.float64)
        p = p / p.sum()
        mean = float((lengths * p).sum())
        super().__init__(mean, float(np.sqrt(((lengths - mean) ** 2 * p).sum())))
        self.lengths, self.p = lengths, p

    def generate_fragments(self, number_of_fragments: int, rng) -> list:
        return rng.choice(self.lengths, size=number_of_fragments, p=self.p).tolist()

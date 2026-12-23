from pathlib import Path

import numpy as np
import polars as pl

from vntrlen import selfcal


def _feat(ref: pl.DataFrame, frag_gap: float = 0.0, depth_factor: float = 1.0, seed: int = 0) -> pl.DataFrame:
    """A sample whose key signals at the rulers equal the training medians (plus small noise and an
    optional platform gap), with lengths and GC spread over the bins."""
    rng = np.random.default_rng(seed)
    n = ref.height
    length = rng.uniform(20, 1500, n)
    return pl.DataFrame({
        "locus_id": ref["locus_id"],
        "extraction_ok": np.ones(n),
        "array_start0": np.zeros(n), "array_end0": length,
        "array_gc": rng.uniform(0.2, 0.75, n),
        "spanning_tlen_shift": ref["spanning_tlen_shift"].to_numpy() + frag_gap + rng.normal(0, 1, n),
        "spanning_tlen_median": np.full(n, 450.0),
        "depth_ratio_d20_w2000": ref["depth_ratio_d20_w2000"].to_numpy() * depth_factor * np.exp(rng.normal(0, 0.003, n)),
        "depth_ratio_d0_w2000": ref["depth_ratio_d20_w2000"].to_numpy() * depth_factor,
    })


def _settings():
    s = selfcal.load(Path("/nonexistent"), "shipped_GRCh38_v1")
    assert s is not None, "the shipped mismatch-check data should be in the package"
    ref = s["reference"].filter(pl.col("spanning_tlen_shift").is_finite() & pl.col("depth_ratio_d20_w2000").is_finite()
                                & (pl.col("depth_ratio_d20_w2000") > 0))
    return s, ref


def test_shipped_settings_load():
    s, ref = _settings()
    assert ref.height > 10_000
    assert set(s["tolerance"]) == {"fragment", "depth", "depth_len"}
    assert 1.0 < s["warn_score"] < 3.0
    assert selfcal.load(Path("/nonexistent"), "no_such_set") is None


def test_training_like_sample_is_not_flagged_and_not_changed():
    s, ref = _settings()
    feat = _feat(ref)
    assert selfcal.score(feat, s) < s["warn_score"]
    out, info = selfcal.correct(feat, s)
    assert info["applied"]
    for c in ("spanning_tlen_shift", "depth_ratio_d20_w2000", "depth_ratio_d0_w2000"):
        assert np.allclose(out[c].to_numpy(), feat[c].cast(pl.Float64).to_numpy())


def test_shifted_sample_is_flagged():
    s, ref = _settings()
    assert selfcal.score(_feat(ref, frag_gap=80.0), s) > s["warn_score"]          # fragment-length gap
    assert selfcal.score(_feat(ref, depth_factor=np.exp(-0.2)), s) > s["warn_score"]   # under-covered repeats


def test_correction_removes_a_gap_beyond_the_tolerance():
    s, ref = _settings()
    feat = _feat(ref, frag_gap=80.0)
    out, _ = selfcal.correct(feat, s)
    left = np.median(out["spanning_tlen_shift"].to_numpy() - ref["spanning_tlen_shift"].to_numpy())
    assert abs(left) < 30                     # 80 bp gap, minus at most the tolerance (5-26 bp) left in
    assert left >= 0                          # never over-corrected past the training value
    # the other fragment signals move by the same amount
    assert np.allclose(feat["spanning_tlen_median"].to_numpy() - out["spanning_tlen_median"].to_numpy(),
                       feat["spanning_tlen_shift"].to_numpy() - out["spanning_tlen_shift"].to_numpy())


def test_sex_chromosome_repeats_are_never_rulers():
    s, ref = _settings()
    assert not ref["locus_id"].str.contains(r"^chr[XY]:").any()

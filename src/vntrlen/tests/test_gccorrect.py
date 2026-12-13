"""Per-sample GC-coverage correction (vntrlen.gccorrect)."""
import polars as pl
import pytest

from vntrlen import gccorrect

TRAIN = {"0.275": 1.0, "0.375": 1.0, "0.475": 1.1, "0.575": 1.2, "0.625": 1.2}


def _feat():
    return pl.DataFrame({"array_gc": [0.6, 0.3], "flank_gc_w2000": [0.4, 0.3],
                         "depth_ratio_d20_w2000": [1.0, 1.0], "irr_count_norm": [2.0, 2.0],
                         "n_spanning_norm": [3.0, 3.0], "partial_repeat_frac": [0.5, 0.5]})


def test_same_pattern_changes_nothing():
    assert gccorrect.correct(_feat(), TRAIN, TRAIN).equals(_feat())


def test_gc_poor_coverage_raises_gc_rich_signals():
    flat = {k: 1.0 for k in TRAIN}             # this sample covers GC-rich DNA less than training
    out = gccorrect.correct(_feat(), flat, TRAIN)
    f_rich = 1.2                               # training / sample at 60% GC (clamped interpolation)
    f_flank = 1.0 + 0.1 * (0.4 - 0.375) / 0.1  # at 40% GC
    assert out["irr_count_norm"][0] == pytest.approx(2.0 * f_rich)
    assert out["depth_ratio_d20_w2000"][0] == pytest.approx(f_rich / f_flank)
    assert out["n_spanning_norm"][0] == pytest.approx(3.0 * f_flank)
    assert out["partial_repeat_frac"].to_list() == [0.5, 0.5]       # proportions untouched
    assert out["irr_count_norm"][1] == pytest.approx(2.0)            # 30% GC: same in both


def test_missing_curve_is_a_no_op():
    assert gccorrect.correct(_feat(), None, TRAIN).equals(_feat())

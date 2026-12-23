import math

import numpy as np
import polars as pl

from vntrlen import depthcheck, stack

SET = {"settings": [
    {"depth": 5.0, "dial": 0.6, "shift_all": 0.0, "shift_by_group": {"0": -0.5, "5-19": 0.1}},
    {"depth": 10.0, "dial": 0.0, "shift_all": 0.0, "shift_by_group": {}},
    {"depth": 20.0, "dial": None, "shift_all": 0.0, "shift_by_group": {}},
    {"depth": 31.45, "dial": None, "shift_all": -0.07, "shift_by_group": {"0": -0.5}}]}


def test_choose_nearest_on_log_scale():
    assert depthcheck.choose(SET, None) is None
    assert depthcheck.choose(None, 10) is None
    assert depthcheck.choose(SET, float("nan")) is None
    assert depthcheck.choose(SET, 2.0)["depth"] == 5.0          # below the lowest: lowest
    assert depthcheck.choose(SET, 9.95)["depth"] == 10.0        # thinned 10x measures just under 10
    assert depthcheck.choose(SET, 7.0)["depth"] == 5.0          # geometric middle of 5 and 10 is 7.07
    assert depthcheck.choose(SET, 7.2)["depth"] == 10.0
    assert depthcheck.choose(SET, 26.0)["depth"] == 31.45       # sqrt(20 x 31.45) = 25.1
    assert depthcheck.choose(SET, 60.0)["depth"] == 31.45


def _df(est, lo_units, hi_units, p5, p95, group="5-19", chrom="chr1"):
    n = len(est)
    lp = np.log1p(np.array(est, float))
    return pl.DataFrame({"est_units": np.array(est, float), "raw_lp": lp,
                         "raw_lo": np.log1p(np.array(lo_units, float)), "raw_hi": np.log1p(np.array(hi_units, float)),
                         "interval_group": [group] * n, "chrom": [chrom] * n,
                         "ci90_lo_units": np.array(lo_units, float), "ci90_hi_units": np.array(hi_units, float),
                         "cov_panel_p5_units": np.array(p5, float), "cov_panel_p95_units": np.array(p95, float)})


def test_weak_estimate_is_held_strong_one_is_not():
    s = {"depth": 5.0, "dial": 0.0, "shift_all": 0.0, "shift_by_group": {}}
    # usual range 20-30.  Call 1: estimate 40, interval 25-60 overlaps the range -> held at 30.
    # Call 2: estimate 80, interval 60-100 is clear of the range -> left alone.
    # Call 3: estimate 25 is inside the range -> unchanged, not flagged.
    out = depthcheck.apply(_df([40, 80, 25], [25, 60, 20], [60, 100, 30], [20] * 3, [30] * 3), s)
    assert out["est_units"].to_list() == [30.0, 80.0, 25.0]
    assert out["est_units_unadjusted"].to_list() == [40.0, 80.0, 25.0]
    assert out["held_at_usual"].to_list() == [True, False, False]
    assert out["ci90_lo_units"][0] <= 30 <= out["ci90_hi_units"][0]   # interval contains the held estimate


def test_dial_widens_before_the_overlap_test():
    df = _df([80.0], [45.0], [100.0], [20.0], [30.0])   # interval clear of 30.5 at dial 0
    assert not depthcheck.apply(df, {"depth": 5, "dial": 0.0, "shift_all": 0.0, "shift_by_group": {}})["held_at_usual"][0]
    held = depthcheck.apply(df, {"depth": 5, "dial": 0.6, "shift_all": 0.0, "shift_by_group": {}})
    assert held["held_at_usual"][0] and held["est_units"][0] == 30.0     # exp(log(46) - 0.6) - 1 = 24.2


def test_off_and_no_dial_keep_estimates():
    df = _df([40.0], [25.0], [60.0], [20.0], [30.0])
    off = depthcheck.apply(df, None)
    assert off["est_units"][0] == 40.0 and not off["held_at_usual"][0]
    assert off["ci90_lo_units"][0] == 25.0                                  # untouched
    nodial = depthcheck.apply(df, {"depth": 20, "dial": None, "shift_all": 0.1, "shift_by_group": {}})
    assert nodial["est_units"][0] == 40.0 and not nodial["held_at_usual"][0]
    a, b = stack.interval(np.array([math.log1p(25.0)]), np.array([math.log1p(60.0)]), np.array([0.1]),
                          np.array([math.log1p(40.0)]))
    assert nodial["ci90_lo_units"][0] == a[0] and nodial["ci90_hi_units"][0] == b[0]   # depth's own shift


def test_sex_chromosomes_and_missing_range_never_held():
    s = {"depth": 5.0, "dial": 1.0, "shift_all": 0.0, "shift_by_group": {}}
    assert not depthcheck.apply(_df([40.0], [25.0], [60.0], [20.0], [30.0], chrom="chrX"), s)["held_at_usual"][0]
    assert not depthcheck.apply(_df([40.0], [25.0], [60.0], [None], [None]), s)["held_at_usual"][0]


def test_shipped_settings_present_two_dials():
    st = depthcheck.load("/nonexistent", "shipped_GRCh38_v1")
    assert st is not None and st.get("version") == 2 and st["stable_max_bp"] == 25.0
    assert all("dial_stable" in s for s in st["settings"])
    full = max(st["settings"], key=lambda s: s["depth"])
    assert full["dial"] is None                               # only stable repeats held at full depth
    assert full["shift_by_group"]["0"] == -0.5                # the shipped shifts


def test_stable_repeats_use_their_own_dial():
    # usual range 20-30 units; interval 45-100 is clear of 30.5 at dial 0 but not at 0.6.
    # bp per unit 2 -> spread 20 bp (stable); bp per unit 3 -> 30 bp (not stable).
    df = _df([80.0, 80.0], [45.0, 45.0], [100.0, 100.0], [20.0, 20.0], [30.0, 30.0]).with_columns(
        bp_per_unit=pl.Series([2.0, 3.0]))
    s = {"depth": 10, "dial": 0.0, "dial_stable": 0.6, "stable_max_bp": 25.0, "shift_all": 0.0, "shift_by_group": {}}
    assert depthcheck.apply(df, s)["held_at_usual"].to_list() == [True, False]
    s_off = dict(s, dial=0.6, dial_stable=None)                # no stable holds; other repeats held
    assert depthcheck.apply(df, s_off)["held_at_usual"].to_list() == [False, True]
    v1 = {k: v for k, v in s.items() if k not in ("dial_stable", "stable_max_bp")}
    assert depthcheck.apply(df, v1)["held_at_usual"].to_list() == [False, False]   # version 1: one dial
    no_bpu = df.drop("bp_per_unit")                            # spread unknown: the other dial
    assert depthcheck.apply(no_bpu, s)["held_at_usual"].to_list() == [False, False]

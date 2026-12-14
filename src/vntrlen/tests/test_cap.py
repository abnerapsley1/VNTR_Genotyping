import polars as pl

from vntrlen.genotype import CAP_FACTOR, cap_estimates


def test_cap_only_beyond_factor_of_panel_max():
    df = pl.DataFrame({"est_units": [10.0, 305000.0, 5.0, 50.0],
                       "ci90_lo_units": [8.0, 900.0, 4.0, 40.0],
                       "ci90_hi_units": [12.0, 400000.0, 6.0, 60.0],
                       "cov_max_combined_units": [20.0, 300.0, None, 0.0]})
    out = cap_estimates(df)
    assert out["capped"].to_list() == [False, True, False, False]
    assert out["est_units"][1] == 300.0 * CAP_FACTOR
    assert out["ci90_lo_units"][1] == 900.0 and out["ci90_hi_units"][1] == 900.0
    assert out["est_units"].to_list()[2:] == [5.0, 50.0]      # no panel max: left alone


def test_cap_without_panel_column():
    out = cap_estimates(pl.DataFrame({"est_units": [1.0], "ci90_lo_units": [1.0], "ci90_hi_units": [1.0]}))
    assert out["capped"].to_list() == [False]

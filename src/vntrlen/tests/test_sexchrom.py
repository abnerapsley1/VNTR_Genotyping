import numpy as np
import polars as pl

from vntrlen import conditions
from vntrlen.genotype import SEX_FLAGS, sex_adjust


def _feat(x_dep, y_dep, n=40):
    rows = [("chr1", 1_000_000 + i * 10_000, 30.0) for i in range(n)]
    rows += [("chrX", 10_000_000 + i * 10_000, x_dep) for i in range(n)]
    rows += [("chrX", 100_000 + i * 1_000, 30.0) for i in range(n)]          # PAR1: two copies in everyone
    rows += [("chrY", 12_000_000 + i * 10_000, y_dep) for i in range(n)]
    return pl.DataFrame(rows, schema=["chrom", "array_start0", "flank_depth_d20_w2000"], orient="row").with_columns(
        array_end0=pl.col("array_start0") + 500)


def test_copies_from_depth():
    m = conditions.sex_chromosomes(_feat(14.5, 14.0))
    assert m["x_copies"] == 1 and m["y_present"] is True
    f = conditions.sex_chromosomes(_feat(29.0, 0.05))
    assert f["x_copies"] == 2 and f["y_present"] is False
    u = conditions.sex_chromosomes(_feat(19.5, 3.0))
    assert u["x_copies"] is None and u["y_present"] is None
    few = conditions.sex_chromosomes(_feat(14.5, 14.0, n=5))
    assert few["x_copies"] is None and few["y_present"] is None


def _calls():
    return pl.DataFrame({
        "chrom": ["chr1", "chrX", "chrX", "chrY"], "start": [5_000_000, 10_000_000, 100_000, 12_000_000],
        "end": [5_000_500, 10_000_500, 100_500, 12_000_500],
        **{k: [10.0, 10.0, 10.0, 10.0] for k in ("est_units", "est_bp", "ci90_lo_units", "ci90_hi_units",
                                                 "ci90_lo_bp", "ci90_hi_bp")},
        "tier": ["PASS"] * 4, "flags": ["."] * 4})


def test_male_halved_and_y_never_pass():
    out = sex_adjust(_calls(), dict(x_copies=1, y_present=True))
    assert out["est_units"].to_list() == [10.0, 5.0, 10.0, 5.0]       # autosome and PAR untouched
    assert out["tier"].to_list() == ["PASS", "PASS", "PASS", "LOW_CONF"]
    assert out["flags"].to_list() == [".", SEX_FLAGS["one_x"], ".", SEX_FLAGS["y"]]


def test_female_no_y_call():
    out = sex_adjust(_calls(), dict(x_copies=2, y_present=False))
    assert out["est_units"].to_list()[:3] == [10.0, 10.0, 10.0]
    assert out["est_units"][3] is None and out["tier"][3] == "NA" and out["flags"][3] == SEX_FLAGS["no_y"]


def test_unclear_demotes():
    out = sex_adjust(_calls(), dict(x_copies=None, y_present=None))
    assert out["est_units"].to_list() == [10.0] * 4
    assert out["tier"].to_list() == ["PASS", "LOW_CONF", "PASS", "LOW_CONF"]


def test_shared_chry_repeat_not_halved_or_removed():
    # chrY:11187360-11187970 is carried by women too (data/chrY_shared_GRCh38.json)
    calls = pl.concat([_calls(), _calls().filter(pl.col("chrom") == "chrY").with_columns(
        start=pl.lit(11_187_360, pl.Int64), end=pl.lit(11_187_970, pl.Int64))])
    m = sex_adjust(calls, dict(x_copies=1, y_present=True))
    assert m["est_units"].to_list() == [10.0, 5.0, 10.0, 5.0, 10.0]
    assert m["tier"][4] == "LOW_CONF" and m["flags"][4] == SEX_FLAGS["y"]
    f = sex_adjust(calls, dict(x_copies=2, y_present=False))
    assert f["est_units"][3] is None and f["est_units"][4] == 10.0
    assert f["tier"][4] == "LOW_CONF" and f["flags"][4] == SEX_FLAGS["y"]

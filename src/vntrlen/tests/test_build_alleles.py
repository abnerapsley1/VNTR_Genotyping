import polars as pl

from vntrlen.build import has_allele_truth


def test_allele_truth_detected():
    t = pl.DataFrame({"sample_id": ["a", "b"], "locus_id": ["x", "x"], "combined_units": [10.0, 12.0],
                      "allele1_units": [5.0, 6.0], "allele2_units": [5.0, 6.0]})
    assert has_allele_truth(t)


def test_total_length_only_is_not_allele_truth():
    t = pl.DataFrame({"sample_id": ["a"], "locus_id": ["x"], "combined_units": [10.0]})
    assert not has_allele_truth(t)


def test_mostly_missing_alleles_is_not_allele_truth():
    t = pl.DataFrame({"sample_id": ["a", "b", "c"], "locus_id": ["x"] * 3, "combined_units": [10.0, 12.0, 11.0],
                      "allele1_units": [5.0, None, None], "allele2_units": [5.0, None, None]})
    assert not has_allele_truth(t)

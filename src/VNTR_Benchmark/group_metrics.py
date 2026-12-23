"""Accuracy metrics used everywhere in the paper: one definition, imported by every comparison.

Every metric is reported separately for each repeat-variability group, because pooled numbers
mislead: about half of all calls are at repeats where nearly everyone has the same length
(easy, and a population-average guess does almost as well), while ~1% of calls at the most
variable repeats carry a third of all error.

Variability group ("spread"): width of the central 90% (P95 - P5) of combined lengths among
the long-read panel at the repeat (all long-read people except the 78 held-out
prediction-interval and test people; up to 338), in bp: 0, 1-24, 25-99, 100-299, 300-999, >=1000 bp. Groups
are in bp, not repeat units, because a unit is 2 bp at some repeats and over 100 bp at others
(decided 2026-12-21). Source: make_panel_core_bp.py.

Estimates are rounded to whole repeat units before scoring, as vntrlen reports them, and
floored at 0. The same rounding is applied to every method and tool.

Metrics per group (all on the same calls for every method being compared):
  n_calls, n_repeats
  mean_abs_err       mean |estimate - truth|, repeat units
  mean_abs_err_bp    the same in bp (error in units x the repeat's bp per unit), when the data
                     has a bp_per_unit column
  improvement        1 - mean_abs_err / mean_abs_err of the baseline, where the baseline guesses
                     the long-read panel's average length at the repeat (held-out people excluded) for everyone (also
                     rounded). 0 = no
                     better than that guess, 1 = perfect, negative = worse than the guess.
  repeat_r           mean over repeats of the Pearson correlation between estimate and truth
                     across people at that repeat: does the method rank people correctly at a
                     repeat? Repeats need >= MIN_PEOPLE_R people and a truth that varies; an
                     estimate that is the same for everyone counts as r = 0. (A mean, not a
                     median: at low-spread repeats most rounded estimates are constant, so the
                     median is 0 for every method and hides the differences.)
  n_repeats_r        repeats contributing to repeat_r
  rel_err            mean of |estimate - truth| / truth (truth floored at 1 unit). Mean, not
                     median, for the same reason: most calls at stable repeats are exact.
  within_1           share of calls within 1 unit of the truth
  coverage90, ci90_width   only for a method with 90% intervals: share of calls whose interval
                     contains the truth, and mean interval width (units)

    from group_metrics import add_spread, score      # per group
    from group_metrics import metrics                # one set of calls
"""
from __future__ import annotations

import polars as pl
from pathlib import Path

CORE_BP = Path(__file__).resolve().parents[1] / "VNTR_AbsoluteGenotyping" / "work" / "model" / "panel_core_bp.parquet"
EDGES = [1, 25, 100, 300, 1000]
LABELS = ["0", "1-24", "25-99", "100-299", "300-999", ">=1000"]
PRETTY = {"0": "0", "1-24": "1–24", "25-99": "25–99", "100-299": "100–299", "300-999": "300–999",
          ">=1000": "≥1,000", "all": "all (pooled)"}
AXIS = "VNTR core spread (bp) among long-read panel"
MIN_PEOPLE_R = 20


def add_spread(d: pl.DataFrame) -> pl.DataFrame:
    """Add 'spread' (variability group, bp) and 'panel_core90_bp' by joining on locus_id."""
    core = pl.read_parquet(CORE_BP, columns=["locus_id", "panel_core90_bp"])
    d = d.drop("panel_core90_bp", strict=False).join(core, on="locus_id", how="left")
    s = pl.col("panel_core90_bp")
    expr = pl.when(s.is_null()).then(pl.lit(None)).when(s < EDGES[0]).then(pl.lit(LABELS[0]))
    for hi, lab in zip(EDGES[1:], LABELS[1:-1]):
        expr = expr.when(s < hi).then(pl.lit(lab))
    return d.with_columns(spread=expr.otherwise(pl.lit(LABELS[-1])).cast(pl.Utf8))


def _rounded(c: str) -> pl.Expr:
    return pl.col(c).round().clip(lower_bound=0)


def _repeat_r(d: pl.DataFrame, est: str, truth: str) -> tuple[float, int]:
    g = (d.group_by("locus_id")
         .agg(n=pl.len(), st=pl.col(truth).std(), se=pl.col("_est").std(), r=pl.corr("_est", truth))
         .filter((pl.col("n") >= MIN_PEOPLE_R) & (pl.col("st") > 0)))
    if g.height == 0:
        return float("nan"), 0
    r = g.with_columns(r=pl.when(pl.col("se") > 0).then(pl.col("r")).otherwise(0.0))["r"].fill_nan(0.0)
    return float(r.mean()), g.height


def metrics(d: pl.DataFrame, est: str = "est_units", truth: str = "truth", base: str = "baseline",
            lo: str | None = None, hi: str | None = None) -> dict:
    """All metrics for one set of calls (one group), estimates rounded here."""
    d = d.filter(pl.col(est).is_finite() & pl.col(truth).is_not_null()).with_columns(_est=_rounded(est))
    if d.height == 0:
        return {"n_calls": 0}
    return _one(d, est, truth, base, lo, hi)


def _one(d: pl.DataFrame, est: str, truth: str, base: str, lo: str | None, hi: str | None) -> dict:
    err = (pl.col("_est") - pl.col(truth)).abs()
    m = d.select(n_calls=pl.len(), n_repeats=pl.col("locus_id").n_unique(), mean_abs_err=err.mean(),
                 base_err=(_rounded(base) - pl.col(truth)).abs().mean(),
                 rel_err=(err / pl.col(truth).clip(lower_bound=1)).mean(),
                 within_1=(err <= 1).mean()).row(0, named=True)
    if "bp_per_unit" in d.columns:
        m["mean_abs_err_bp"] = d.select((err * pl.col("bp_per_unit")).mean()).item()
    m["improvement"] = 1 - m["mean_abs_err"] / m["base_err"] if m["base_err"] > 0 else float("nan")
    m.pop("base_err")
    m["repeat_r"], m["n_repeats_r"] = _repeat_r(d, est, truth)
    if lo and hi:
        m["coverage90"] = d.select(((pl.col(lo) <= pl.col(truth)) & (pl.col(truth) <= pl.col(hi))).mean()).item()
        m["ci90_width"] = d.select((pl.col(hi) - pl.col(lo)).mean()).item()
    return m


def score(d: pl.DataFrame, est: str, truth: str = "truth", base: str = "baseline",
          lo: str | None = None, hi: str | None = None, pooled: bool = True) -> pl.DataFrame:
    """Metrics per variability group (and pooled, labelled 'all') for one estimate column.

    d needs columns locus_id, spread, `truth`, `base` (long-read panel mean at the repeat,
    unrounded) and `est`; rows with a missing estimate are dropped, so pass the same rows for
    every method being compared.
    """
    d = d.filter(pl.col(est).is_finite() & pl.col(truth).is_not_null()).with_columns(_est=_rounded(est))
    rows = []
    for lab in LABELS:
        g = d.filter(pl.col("spread") == lab)
        if g.height:
            rows.append({"spread": lab, **_one(g, est, truth, base, lo, hi)})
    if pooled:
        rows.append({"spread": "all", **_one(d, est, truth, base, lo, hi)})
    return pl.DataFrame(rows)

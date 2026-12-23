"""The "unlike the training data" check (robustness_plan.md, idea 6; VALIDATION.md, "Self-calibration and
the mismatch warning"), and the per-sample self-calibration it is built on (idea 2; validation only).

The models learned how read signals map to length from people sequenced one way (NovaSeq 6000,
PCR-free, one lab).  Another lab, library or instrument can move the signals.  Every sample carries
built-in rulers: the ~18,000 autosomal repeats where every long-read panel person has the same length
(core spread 0 bp).  At a ruler the sample's true length is known, so a gap between its signals and
the training people's typical signals there is a measurement shift, not biology.

Gaps are measured per signal family on the family's key signal, per bin of what drives it (the median
gap over the rulers in a bin; bins with fewer than MIN_RULERS rulers use the overall gap):
  fragment   spanning_tlen_shift (bp, additive), by the repeat's reference length
  depth      depth_ratio_d20_w2000 (log scale), by the repeat's GC content
  depth_len  the same depth signal, by the repeat's reference length
Each bin has a tolerance, |median gap| + 3 SD over the 26 people of the 90% prediction-interval group
(same platform as training, never used to train).

Shipped (on by default; `vntrlen genotype --no-mismatch-check` turns it off):
  score()  the largest gap over families and bins, in units of its tolerance.  A sample above
           warn_score (1.5 x the largest score among those 26 people) gets the flag
           `sample_unlike_training` on every call, and its PASS calls become LOW_CONF.
           Validation: 0 of the 52 test people flagged (largest score 0.98, limit 1.38); all 12
           other-platform datasets flagged (scores 3.1-23.5), 10 of which had no other flag.

Validation only (genotype.run(self_calibrate=True); no command-line option):
  correct()  removes the gap beyond the tolerance from the family's signals at every repeat before
             the models run (rulers cross-fitted: corrected with the gap of the other chromosome
             half).  It did not fix other platforms: changes of -0.05 to +0.02 in overall improvement
             over guessing, slightly worse on Ultima, no change on normal data (VALIDATION.md).

Reference (shipped models): vntrlen/data/selfcal_<model set>.parquet (the 212 training people's median
key signals at the rulers) and selfcal_<model set>.json (tolerances, warn_score); a model set's own
selfcal.{parquet,json} take precedence.  A model set without them is not checked.
"""
from __future__ import annotations

import json
import os
from importlib import resources
from pathlib import Path

import numpy as np
import polars as pl

FLAG = "sample_unlike_training"
FAMILIES = {
    "fragment": dict(signals=["spanning_tlen_shift", "spanning_tlen_median", "spanning_tlen_p10",
                              "spanning_tlen_p90"], key="spanning_tlen_shift", by="length", log=False),
    "depth": dict(signals=["depth_ratio_d0_w500", "depth_ratio_d0_w1000", "depth_ratio_d0_w2000",
                           "depth_ratio_d0_w5000", "depth_ratio_d1_w500", "depth_ratio_d1_w1000",
                           "depth_ratio_d1_w2000", "depth_ratio_d1_w5000", "depth_ratio_d20_w500",
                           "depth_ratio_d20_w1000", "depth_ratio_d20_w2000", "depth_ratio_d20_w5000",
                           "depth_ratio_d60_w500", "depth_ratio_d60_w1000", "depth_ratio_d60_w2000",
                           "depth_ratio_d60_w5000", "array_depth_d20_norm"],
                  key="depth_ratio_d20_w2000", by="gc", log=True),
}
# the same depth signals by the repeat's reference length (long repeats under-covered on some platforms)
FAMILIES["depth_len"] = dict(FAMILIES["depth"], by="length")
# validation variant (correct() only): the fragment-length shift signal alone, no tolerance
FAMILIES["fragment_shift"] = dict(FAMILIES["fragment"], signals=["spanning_tlen_shift"])
BINS = {"length": [0, 60, 100, 150, 200, 300, 450, 700, 1000, 1e9],
        "gc": [0, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 1.0]}
MIN_RULERS = 150
# validation only: comma-separated families to correct (default: all in the settings file)
FAMILIES_ENV = "VNTRLEN_SELFCAL_FAMILIES"


def _data(name: str) -> Path | None:
    try:
        p = resources.files("vntrlen") / "data" / name
        return Path(str(p)) if p.is_file() else None
    except (ModuleNotFoundError, FileNotFoundError):
        return None


def load(model_dir: Path, set_name: str) -> dict | None:
    """Settings + reference for a model set: its own files, else the package copy (shipped models)."""
    for d, stem in ((Path(model_dir), "selfcal"), (None, f"selfcal_{set_name}")):
        js = (d / f"{stem}.json") if d else _data(f"{stem}.json")
        pq = (d / f"{stem}.parquet") if d else _data(f"{stem}.parquet")
        if js and pq and js.exists() and pq.exists():
            s = json.loads(js.read_text())
            s["reference"] = pl.read_parquet(pq)
            return s
    return None


def _cov(feat: pl.DataFrame, by: str) -> pl.Expr:
    if by == "length":
        return (pl.col("array_end0") - pl.col("array_start0")).cast(pl.Float64)
    return pl.col("array_gc").cast(pl.Float64)


def _half(locus: pl.Expr) -> pl.Expr:
    """0 for odd autosomes, 1 for even, None for anything else."""
    c = locus.str.split(":").list.get(0).str.strip_prefix("chr")
    n = c.cast(pl.Int64, strict=False)
    return pl.when(n.is_not_null()).then(n % 2).otherwise(None)


def gaps(feat: pl.DataFrame, ref: pl.DataFrame, fam: str, half: int | None = None) -> dict:
    """Per-bin median gap (sample - training) at the rulers for one family's key signal:
    {"centres": [...], "gap": [...], "n": [...], "overall": g}.  half: use only rulers of that
    chromosome half (cross-fitting)."""
    f = FAMILIES[fam]
    s = f["key"]
    j = feat.filter(pl.col("extraction_ok") == 1.0).join(ref.select("locus_id", pl.col(s).alias("_ref")),
                                                         on="locus_id")
    if half is not None:
        j = j.filter(_half(pl.col("locus_id")) == half)
    x, r = pl.col(s).cast(pl.Float64), pl.col("_ref")
    g = ((x.log() - r.log()) if f["log"] else (x - r))
    j = j.with_columns(_g=g, _c=_cov(j, f["by"])).filter(pl.col("_g").is_finite() & pl.col("_c").is_finite())
    if j.height == 0:
        return dict(centres=[], gap=[], n=[], overall=0.0)
    overall = float(j["_g"].median())
    edges = BINS[f["by"]]
    j = j.with_columns(_b=pl.Series(np.digitize(j["_c"].to_numpy(), edges[1:-1], right=True)))
    t = j.group_by("_b").agg(n=pl.len(), gap=pl.col("_g").median(), c=pl.col("_c").median()).sort("_b")
    t = t.with_columns(gap=pl.when(pl.col("n") >= MIN_RULERS).then(pl.col("gap")).otherwise(overall))
    return dict(centres=t["c"].to_list(), gap=t["gap"].to_list(), n=t["n"].to_list(), overall=overall)


def _curve(g: dict, tol: dict | None, c: np.ndarray) -> np.ndarray:
    """Gap beyond the tolerance, interpolated at covariate values c."""
    if not g["centres"]:
        return np.zeros_like(c)
    xs, ys = np.array(g["centres"], float), np.array(g["gap"], float)
    if tol:
        tx, ty = np.array(tol["centres"], float), np.array(tol["tol"], float)
        t = np.interp(xs, tx, ty)
        ys = np.sign(ys) * np.maximum(np.abs(ys) - t, 0.0)
    return np.interp(np.nan_to_num(c, nan=float(np.median(xs))), xs, ys)


def score(feat: pl.DataFrame, settings: dict) -> float:
    """Mismatch score: the largest |gap| / tolerance over families and bins (all rulers)."""
    ref, best = settings["reference"], 0.0
    for fam, tol in settings["tolerance"].items():
        g = gaps(feat, ref, fam)
        if not g["centres"]:
            continue
        t = np.interp(np.array(g["centres"], float), np.array(tol["centres"], float), np.array(tol["tol"], float))
        best = max(best, float(np.max(np.abs(np.array(g["gap"], float)) / np.maximum(t, 1e-9))))
    return best


def correct(feat: pl.DataFrame, settings: dict | None) -> tuple[pl.DataFrame, dict]:
    """feat with the platform gap removed from its signals, and a summary for run_info.json."""
    if not settings:
        return feat, dict(applied=False)
    ref = settings["reference"]
    fams = os.environ.get(FAMILIES_ENV)
    fams = [f for f in (fams.split(",") if fams else settings["tolerance"]) if f in FAMILIES and f]
    rulers = set(ref["locus_id"].to_list())
    half = feat.select(_half(pl.col("locus_id"))).to_series().to_numpy()
    is_ruler = feat["locus_id"].is_in(list(rulers)).to_numpy()
    info = dict(applied=True, families=fams, score=round(score(feat, settings), 3))
    for fam in fams:
        f, tol = FAMILIES[fam], settings["tolerance"].get(fam)
        c = feat.select(_cov(feat, f["by"])).to_series().to_numpy().astype(float)
        g_all = gaps(feat, ref, fam)
        shift = _curve(g_all, tol, c)
        for h in (0, 1):     # rulers: corrected with the other half's gap
            m = is_ruler & (half == h)
            if m.any():
                shift[m] = _curve(gaps(feat, ref, fam, half=1 - h), tol, c[m])
        info[fam] = dict(centres=[round(x, 3) for x in g_all["centres"]], gap=[round(x, 4) for x in g_all["gap"]])
        cols = [s for s in f["signals"] if s in feat.columns]
        if f["log"]:
            fac = np.exp(-shift)
            feat = feat.with_columns([(pl.col(s).cast(pl.Float64) * pl.Series(fac)).alias(s) for s in cols])
        else:
            feat = feat.with_columns([(pl.col(s).cast(pl.Float64) - pl.Series(shift)).alias(s) for s in cols])
    return feat, info

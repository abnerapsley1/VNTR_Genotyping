"""danbing-tk lengths for new runs (test conditions), with the per-repeat conversion learned once on
the training people at full depth and applied unchanged (as vntrlen ships its models).

Exactly fit_danbing_length_biascorr.py: corrected dosage = (sum of the repeat's counts / genome-wide
MAPQ>=20 depth) / bias from invariant k-mers; length (bp) = per-repeat line a + b x dosage fitted on
training people (>= 10, b > 0), else the ratio dosage / LSB. 'danbing' in the comparison = this line
version (danbing_bc_ols).

    fits(train_people=None)  -> per-repeat (kind, a, b, lsb), cached for the full training set
    predict(kmers_path, depth_mean) -> DataFrame locus_id, danbing_bp
"""
from __future__ import annotations

import sys
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import polars as pl

BENCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BENCH))
import fit_danbing_length as fdl  # noqa: E402

DB = fdl.DB
BC = DB / "biascorr"


@lru_cache(1)
def _ik():
    z = np.load(BC / "ikmer.npz")
    return z["nk"], z["nik"], z["iki"], z["ikmc"].astype(float)


def dosage(kmers: Path, depth: float) -> np.ndarray:
    """Bias-corrected dosage per RPGG locus (fit_danbing_length_biascorr.one_sample)."""
    nk, nik, iki, ikmc = _ik()
    counts = pl.read_csv(kmers, has_header=False, new_columns=["c"], schema_overrides={"c": pl.Float64})["c"].to_numpy()
    if counts.size != nk.sum():
        raise ValueError(f"{kmers}: {counts.size} counts vs {nk.sum()} graph k-mers")
    a = counts / depth
    starts = np.concatenate([[0], np.cumsum(nk)[:-1]])
    raw = np.zeros(nk.size)
    nz = nk > 0
    raw[nz] = np.add.reduceat(a, starts[nz])
    bias = np.ones(nk.size)
    has = nik > 0
    istarts = np.concatenate([[0], np.cumsum(nik)[:-1]])
    bias[has] = np.add.reduceat(a[iki] / ikmc, istarts[has]) / nik[has]
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(bias > 0, raw / bias, np.nan)


@lru_cache(1)
def _training():
    """(samples, X = corrected dosage, Y = truth bp, is_train) for the 261 people danbing-tk ran on."""
    z = np.load(BC / "dosage.npz", allow_pickle=True)
    samples, X = list(z["samples"]), z["bc"]
    cfg = fdl.load_config(None)
    smap = {s["sample_id"]: fdl._clean_vamos_col(s["vamos_column"]) for s in fdl.load_samples(cfg)}
    split = dict(pl.read_parquet(fdl.PIPE / "model" / "sample_split.parquet").select("sample_id", "fold").iter_rows())
    m = locus_map()
    gt = (pl.read_parquet(fdl.PIPE / "ground_truth" / "gt_long.parquet",
                          columns=["locus_id", "vamos_sample", "combined_bp", "n_haps_called"])
          .filter(pl.col("n_haps_called") == 2)
          .join(pl.DataFrame({"sample_id": samples, "vamos_sample": [smap[s] for s in samples]}), on="vamos_sample")
          .join(m, on="locus_id"))
    Y = np.full_like(X, np.nan)
    si = {s: i for i, s in enumerate(samples)}
    for r in gt.iter_rows(named=True):
        Y[si[r["sample_id"]], r["dlocus"]] = r["combined_bp"]
    return samples, X, Y, np.array([split.get(s) == "train" for s in samples])


@lru_cache(1)
def locus_map() -> pl.DataFrame:
    return pl.read_csv(DB / "locus_map.tsv", separator="\t")


def fits(train_people: tuple[str, ...] | None = None) -> dict[int, tuple]:
    """Per RPGG locus: ('ols', a, b) or ('ratio', lsb), fitted on the given training people
    (default: all training people, as in fit_danbing_length_biascorr.py)."""
    samples, X, Y, train = _training()
    if train_people is not None:
        train = np.array([s in set(train_people) for s in samples])
    out = {}
    warnings.simplefilter("ignore", np.exceptions.RankWarning)
    for d in locus_map()["dlocus"].to_list():
        x, y = X[train, d], Y[train, d]
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() >= fdl.MIN_FIT and np.ptp(x[ok]) > 0:
            b, a = np.polyfit(x[ok], y[ok], 1)
            if b > 0:
                out[d] = ("ols", a, b)
                continue
        if ok.sum() >= 3 and x[ok].sum() > 0 and y[ok].sum() > 0:
            out[d] = ("ratio", x[ok].sum() / y[ok].sum())
    return out


_FIT = {}


def predict(kmers: Path, depth: float, train_people: tuple[str, ...] | None = None) -> pl.DataFrame:
    key = train_people
    if key not in _FIT:
        _FIT[key] = fits(train_people)
    f = _FIT[key]
    x = dosage(kmers, depth)
    m = locus_map()
    rows = []
    for d, lid in m.iter_rows():
        c = f.get(d)
        if c is None or not np.isfinite(x[d]):
            continue
        v = max(c[1] + c[2] * x[d], 0.0) if c[0] == "ols" else x[d] / c[1]
        rows.append((lid, float(v)))
    return pl.DataFrame(rows, schema=["locus_id", "danbing_bp"], orient="row")


def predict_matrix(train_people: tuple[str, ...] | None = None, people: set[str] | None = None) -> pl.DataFrame:
    """Lengths (full depth) for the people danbing-tk ran on (or the given ones), with fits from the
    given training people (default: all, = danbing_bc_ols)."""
    samples, X, _, _ = _training()
    f = fits(train_people)
    keep = [i for i, s in enumerate(samples) if people is None or s in people]
    m = locus_map()
    lids, ds, cols = [], [], []
    for d, lid in m.iter_rows():
        c = f.get(d)
        if c is None:
            continue
        col = X[keep, d]
        cols.append(np.clip(c[1] + c[2] * col, 0, None) if c[0] == "ols" else col / c[1])
        lids.append(lid)
    V = np.array(cols)                                  # loci x people
    out = pl.DataFrame({"locus_id": np.repeat(lids, len(keep)),
                        "sample_id": np.tile([samples[i] for i in keep], len(lids)),
                        "danbing_bp": V.ravel()})
    return out.filter(pl.col("danbing_bp").is_finite())

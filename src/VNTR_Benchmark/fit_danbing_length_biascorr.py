"""danbing-tk lengths with danbing-tk's own bias correction (Lu et al. 2023).

fit_danbing_length.py turns danbing-tk's k-mer counts into lengths using only
the person's genome-wide depth.  danbing-tk's authors also correct, per person
and per repeat, for local deviations of coverage using invariant k-mers
(danbing_invariant_kmers.py).  This script applies that correction exactly as
tools/danbing-tk/src/pred.h::bias_correction does:

  a = count / depth                         (each k-mer, depth = genome-wide MAPQ>=20)
  bias(person, repeat) = mean over the repeat's invariant k-mers of a / diploid count
  corrected dosage = sum of the repeat's a / bias
  (repeats with no invariant k-mers stay uncorrected, as in danbing-tk-pred;
   a bias of 0 gives no call)
  Each sample's *.tr.kmers lists k-mers in pan.reindex.tr.kmers order (the
  index danbing-tk align uses), so ikmer.meta indexes that order.  Checked
  against danbing-tk-pred on 10 samples: identical to within 4e-6.

and then converts corrected dosage to bp two ways, both learned on training
people only:
  ratio  danbing-tk's own form (2021 paper): length = dosage / LSB, with the
         per-repeat scale LSB = sum(dosage) / sum(length) over training people
  ols    our per-repeat straight line, as in fit_danbing_length.py
         (>= 10 training people and slope > 0, else the ratio)

Writes work/danbing/length_predictions_biascorr.parquet and
work/danbing/biascorr/dosage.npz (raw dosage, bias and corrected dosage).

    python src/VNTR_Benchmark/fit_danbing_length_biascorr.py [--threads 16]
"""
import argparse
import json
import warnings
import multiprocessing as mp
from pathlib import Path

import numpy as np
import polars as pl

import fit_danbing_length as fdl

DB = fdl.DB
BC = DB / "biascorr"


def one_sample(args):
    s, depth = args
    ik = np.load(BC / "ikmer.npz")
    nk, nik, iki, ikmc = ik["nk"], ik["nik"], ik["iki"], ik["ikmc"].astype(float)
    counts = pl.read_csv(DB / "align_290" / f"{s}.tr.kmers", has_header=False, new_columns=["c"],
                         schema_overrides={"c": pl.Float64})["c"].to_numpy()
    if counts.size != nk.sum():
        raise ValueError(f"{s}: {counts.size} counts vs {nk.sum()} graph k-mers")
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
        bc = np.where(bias > 0, raw / bias, np.nan)
    return s, raw, bias, bc


def fit(X, Y, train, loci, ols: bool):
    pred = np.full_like(X, np.nan)
    kind = np.full(X.shape[1], "", dtype=object)
    for d in loci:
        x, y = X[train, d], Y[train, d]
        ok = np.isfinite(x) & np.isfinite(y)
        if ols and ok.sum() >= fdl.MIN_FIT and np.ptp(x[ok]) > 0:
            b, a = np.polyfit(x[ok], y[ok], 1)
            if b > 0:
                pred[:, d] = np.clip(a + b * X[:, d], 0, None)
                kind[d] = "ols"
                continue
        if ok.sum() >= 3 and x[ok].sum() > 0 and y[ok].sum() > 0:
            lsb = x[ok].sum() / y[ok].sum()
            pred[:, d] = X[:, d] / lsb
            kind[d] = "ratio"
    return pred, kind


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=16)
    a = ap.parse_args()
    warnings.simplefilter("ignore", np.exceptions.RankWarning)
    cfg = fdl.load_config(None)
    smap = {s["sample_id"]: fdl._clean_vamos_col(s["vamos_column"]) for s in fdl.load_samples(cfg)}
    split = dict(pl.read_parquet(fdl.PIPE / "model" / "sample_split.parquet").select("sample_id", "fold").iter_rows())
    samples = sorted(p.name.split(".")[0] for p in (DB / "align_290").glob("*.done"))
    depth = {s: json.loads((fdl.PIPE / "features" / f"{s}.nuisance.json").read_text())["depth_mean"] for s in samples}

    npz = BC / "dosage.npz"
    if npz.exists():
        z = np.load(npz, allow_pickle=True)
        assert list(z["samples"]) == samples
        R, B, X = z["raw"], z["bias"], z["bc"]
    else:
        with mp.get_context("spawn").Pool(a.threads) as pool:  # polars deadlocks after fork
            res = dict((s, (r, b, c)) for s, r, b, c in pool.imap_unordered(one_sample, [(s, depth[s]) for s in samples]))
        R = np.vstack([res[s][0] for s in samples])
        B = np.vstack([res[s][1] for s in samples])
        X = np.vstack([res[s][2] for s in samples])
        np.savez(npz, samples=np.array(samples), raw=R, bias=B, bc=X)
    print(f"{len(samples)} samples, {X.shape[1]:,} RPGG loci", flush=True)

    m = pl.read_csv(DB / "locus_map.tsv", separator="\t")
    gt = (pl.read_parquet(fdl.PIPE / "ground_truth" / "gt_long.parquet",
                          columns=["locus_id", "vamos_sample", "combined_bp", "n_haps_called"])
          .filter(pl.col("n_haps_called") == 2)
          .join(pl.DataFrame({"sample_id": samples, "vamos_sample": [smap[s] for s in samples]}), on="vamos_sample")
          .join(m, on="locus_id"))
    Y = np.full_like(X, np.nan)
    si = {s: i for i, s in enumerate(samples)}
    for r in gt.iter_rows(named=True):
        Y[si[r["sample_id"]], r["dlocus"]] = r["combined_bp"]
    train = np.array([split.get(s) == "train" for s in samples])
    loci = m["dlocus"].to_list()

    p_ratio, k_ratio = fit(X, Y, train, loci, ols=False)
    p_ols, k_ols = fit(X, Y, train, loci, ols=True)
    print(f"ratio fits {int((k_ratio == 'ratio').sum()):,}; ols fits {int((k_ols == 'ols').sum()):,} "
          f"(+{int((k_ols == 'ratio').sum()):,} ratio fallback)")

    lid = dict(m.iter_rows())
    rows = [(lid[d], s, float(p_ratio[i, d]), float(p_ols[i, d]), float(R[i, d]), float(B[i, d]), float(X[i, d]))
            for d in loci for s, i in si.items() if np.isfinite(p_ratio[i, d]) or np.isfinite(p_ols[i, d])]
    out = pl.DataFrame(rows, schema=["locus_id", "sample_id", "danbing_bc_ratio_bp", "danbing_bc_ols_bp",
                                     "dosage_raw", "bias", "dosage_bc"], orient="row")
    out = out.with_columns(pl.col(c).fill_nan(None) for c in ["danbing_bc_ratio_bp", "danbing_bc_ols_bp"])
    out.write_parquet(DB / "length_predictions_biascorr.parquet")
    print(f"wrote {out.height:,} predictions")


if __name__ == "__main__":
    main()

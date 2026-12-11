"""Stage 1 of the method comparison (PLAN.md): per-repeat models fitted by several regression
methods on the 212 training people, predicting the validation and test people.

    python run_stage1.py tune  [--loci 2000] [--jobs 30]     # hyperparameter grid, validation people
    python run_stage1.py run   [--jobs 30] [--loci N]        # all methods, all training-fold repeats
    python run_stage1.py oof   --methods ridge_iso rf ...    # out-of-fold predictions for training
                                                             # people (input to stage 2)
Outputs in results/ (see PLAN.md).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import polars as pl
from joblib import Parallel, delayed
from scipy.stats import theilslopes
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import HuberRegressor, RidgeCV
from sklearn.neighbors import KNeighborsRegressor
from sklearn.svm import SVR

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]                                   # src/VNTR_AbsoluteGenotyping
sys.path.insert(0, str(ROOT.parent / "vntrlen"))
from vntrlen import curves  # noqa: E402

TABLE = ROOT / "work" / "model" / "model_table.parquet"
RES = HERE / "results"
SIGNALS = curves.SIGNAL_SHORTLIST
MIN_N = 8                       # as model.min_panel_samples_per_locus
SEED, K = 20260831, 5           # as model.random_seed, model.stack_cv_folds

# hyperparameter grid (tune mode); the chosen setting per method is written to results/
GRID = {
    "rf": [dict(min_samples_leaf=l, max_features=f) for l in (1, 3, 5, 10) for f in (0.33, 0.6, 1.0)],
    "gbm": [dict(n_estimators=n, max_depth=d) for n in (100, 300) for d in (1, 2, 3)],
    "knn": [dict(k=k) for k in (5, 10, 20, 40)],
    "svr": [dict(C=c) for c in (0.3, 1.0, 3.0, 10.0)],
}
DEFAULTS = {"rf": GRID["rf"][4], "gbm": GRID["gbm"][1], "knn": GRID["knn"][1], "svr": GRID["svr"][1]}
METHODS = ["ridge_iso", "single_iso", "ridge_lin", "ridge_ts", "huber", "rf", "gbm", "knn", "svr", "mean"]


# ---------------------------------------------------------------- methods
def _prep(Xtr, Xev):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        med = np.nanmedian(Xtr, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    Xtr = np.where(np.isfinite(Xtr), Xtr, med)
    Xev = np.where(np.isfinite(Xev), Xev, med)
    mu, sd = Xtr.mean(0), Xtr.std(0)
    sd = np.where(sd > 1e-9, sd, 1.0)
    return (Xtr - mu) / sd, (Xev - mu) / sd


def _curve(entry_fn, Xtr, ytr, Xev):
    sig_tr = {c: Xtr[:, i] for i, c in enumerate(SIGNALS)}
    e = entry_fn(sig_tr, ytr, SIGNALS, MIN_N)
    if e is None:
        return np.full(len(Xev), np.nan)
    return curves.predict_entry(e, {c: Xev[:, i] for i, c in enumerate(SIGNALS)})[0]


def fit_predict(method: str, Xtr: np.ndarray, ytr: np.ndarray, Xev: np.ndarray, hp: dict | None = None):
    """Estimates for the rows of Xev from a model of `method` fitted on (Xtr, ytr)."""
    n = len(Xev)
    if n == 0:
        return np.empty(0)
    if np.std(ytr) == 0:                          # everyone has the same length here
        return np.full(n, ytr[0])
    if method == "mean":
        return np.full(n, ytr.mean())
    if method == "ridge_iso":
        return _curve(curves.fit_ridge, Xtr, ytr, Xev)
    if method == "single_iso":
        return _curve(curves.best_fit, Xtr, ytr, Xev)
    Ztr, Zev = _prep(Xtr, Xev)
    if method in ("ridge_lin", "ridge_ts"):
        m = RidgeCV(alphas=curves.RIDGE_ALPHAS).fit(Ztr, ytr)
        if method == "ridge_lin":
            return m.predict(Zev)
        s_tr, s_ev = m.predict(Ztr), m.predict(Zev)
        try:
            slope, icpt, _, _ = theilslopes(ytr, s_tr)
        except Exception:  # noqa: BLE001
            slope, icpt = np.polyfit(s_tr, ytr, 1)
        return slope * s_ev + icpt
    if method == "huber":
        mu, sd = ytr.mean(), ytr.std()
        m = HuberRegressor(max_iter=1000, alpha=1e-3).fit(Ztr, (ytr - mu) / sd)
        return m.predict(Zev) * sd + mu
    hp = hp or DEFAULTS[method]
    if method == "rf":
        m = RandomForestRegressor(n_estimators=200, random_state=0, n_jobs=1, **hp)
    elif method == "gbm":
        m = GradientBoostingRegressor(learning_rate=0.05, subsample=0.8, random_state=0, **hp)
    elif method == "knn":
        m = KNeighborsRegressor(n_neighbors=min(hp["k"], len(Ztr)), weights="distance")
    elif method == "svr":
        mu, sd = ytr.mean(), ytr.std()
        m = SVR(C=hp["C"], epsilon=0.1, gamma="scale").fit(Ztr, (ytr - mu) / sd)
        return m.predict(Zev) * sd + mu
    else:
        raise ValueError(method)
    return m.fit(Ztr, ytr).predict(Zev)


# ---------------------------------------------------------------- data
def cv_fold(sample_id: str) -> int:                  # as per_locus_calibration._sample_cv_fold
    h = hashlib.sha1(f"{SEED}:cv:{sample_id}".encode()).digest()
    return int.from_bytes(h[:8], "big") % K


def load(n_loci: int | None) -> pl.DataFrame:
    t = (pl.scan_parquet(TABLE).filter(pl.col("locus_fold") == "train")
         .select(["locus_id", "sample_id", "sample_fold", "combined_units"] + SIGNALS))
    if n_loci:
        ids = (t.select("locus_id").unique().sort("locus_id").collect()
               .sample(n=n_loci, seed=SEED)["locus_id"])
        t = t.filter(pl.col("locus_id").is_in(ids.implode()))
    d = t.collect().filter(pl.col("combined_units").is_finite()).sort("locus_id", "sample_id")
    return d.with_columns(cvf=pl.col("sample_id").map_elements(cv_fold, return_dtype=pl.Int64))


def groups(d: pl.DataFrame):
    lid = d["locus_id"].to_numpy()
    cut = np.flatnonzero(lid[1:] != lid[:-1]) + 1
    X = d.select(SIGNALS).to_numpy().astype(float)
    y = d["combined_units"].to_numpy().astype(float)
    fold = d["sample_fold"].to_numpy()
    cvf = d["cvf"].to_numpy()
    for s, e in zip(np.r_[0, cut], np.r_[cut, len(d)]):
        yield s, e, X[s:e], y[s:e], fold[s:e], cvf[s:e]


def _chunk(items, variants, oof: bool):
    """variants: list of (name, method, hp).  Returns per-variant predictions + seconds."""
    warnings.filterwarnings("ignore")
    np.seterr(all="ignore")
    out, secs = [], {v[0]: 0.0 for v in variants}
    for s, e, X, y, fold, cvf in items:
        tr = fold == "train"
        preds = {}
        for name, method, hp in variants:
            p = np.full(len(y), np.nan)
            t0 = time.perf_counter()
            if tr.sum() >= MIN_N:
                if oof:                                 # training people, out of fold
                    for f in range(K):
                        held, fit = tr & (cvf == f), tr & (cvf != f)
                        if held.any() and fit.sum() >= MIN_N:
                            p[held] = fit_predict(method, X[fit], y[fit], X[held], hp)
                else:
                    p[~tr] = fit_predict(method, X[tr], y[tr], X[~tr], hp)
            secs[name] += time.perf_counter() - t0
            preds[name] = np.clip(p, 0, None)
        out.append((s, e, preds))
    return out, secs


def run_variants(d: pl.DataFrame, variants, jobs: int, oof: bool = False):
    items = list(groups(d))
    n_chunks = jobs * 8
    chunks = [items[i::n_chunks] for i in range(n_chunks)]
    res = Parallel(n_jobs=jobs)(delayed(_chunk)(c, variants, oof) for c in chunks)
    cols = {v[0]: np.full(len(d), np.nan) for v in variants}
    secs = {v[0]: 0.0 for v in variants}
    for part, sc in res:
        for k, v in sc.items():
            secs[k] += v
        for s, e, preds in part:
            for k, v in preds.items():
                cols[k][s:e] = v
    return d.select("locus_id", "sample_id", "sample_fold", truth="combined_units").with_columns(
        [pl.Series(k, v) for k, v in cols.items()]), secs


# ---------------------------------------------------------------- modes
def tune(a) -> None:
    d = load(a.loci)
    variants = [(f"{m}:{json.dumps(hp, sort_keys=True)}", m, hp) for m, hps in GRID.items() for hp in hps]
    variants.append(("ridge_iso:{}", "ridge_iso", None))
    t0 = time.time()
    pred, secs = run_variants(d, variants, a.jobs)
    val = pred.filter(pl.col("sample_fold") == "val")
    rows = []
    for name, m, hp in variants:
        err = (val[name] - val["truth"]).abs()
        rows.append(dict(method=m, setting=json.dumps(hp or {}, sort_keys=True), n_repeats=a.loci,
                         val_mean_abs_err=err.mean(), val_within_1=(err <= 1).mean(), seconds=secs[name]))
    tab = pl.DataFrame(rows).sort("method", "val_mean_abs_err")
    RES.mkdir(exist_ok=True)
    tab.write_csv(RES / "stage1_tuning.tsv", separator="\t", float_precision=4)
    best = {m: json.loads(tab.filter(pl.col("method") == m).row(0, named=True)["setting"]) for m in GRID}
    (RES / "stage1_tuning_choice.json").write_text(json.dumps(best, indent=1))
    pl.Config.set_tbl_rows(100)
    print(tab)
    print("chosen:", best, f"({time.time() - t0:.0f}s)")


def chosen() -> dict:
    f = RES / "stage1_tuning_choice.json"
    return json.loads(f.read_text()) if f.exists() else DEFAULTS


def run(a) -> None:
    hp = chosen()
    methods = a.methods or METHODS
    d = load(a.loci)
    print(f"{d['locus_id'].n_unique():,} repeats, {d.height:,} rows; methods {methods}; settings {hp}", flush=True)
    t0 = time.time()
    pred, secs = run_variants(d, [(m, m, hp.get(m)) for m in methods], a.jobs)
    pred = pred.filter(pl.col("sample_fold") != "train")
    RES.mkdir(exist_ok=True)
    pred.write_parquet(RES / "stage1_predictions.parquet")
    n_loci = d["locus_id"].n_unique()
    pl.DataFrame([dict(method=m, cpu_seconds=secs[m], ms_per_repeat=1000 * secs[m] / n_loci) for m in methods]) \
        .write_csv(RES / "stage1_timing.tsv", separator="\t", float_precision=3)
    print(f"wrote {RES / 'stage1_predictions.parquet'} ({time.time() - t0:.0f}s)")


def oof(a) -> None:
    hp = chosen()
    d = load(a.loci)
    for m in a.methods:
        t0 = time.time()
        p_oof, _ = run_variants(d, [(m, m, hp.get(m))], a.jobs, oof=True)
        p_out, _ = run_variants(d, [(m, m, hp.get(m))], a.jobs, oof=False)
        p = p_oof.with_columns(pl.when(pl.col("sample_fold") == "train").then(pl.col(m))
                               .otherwise(p_out[m]).alias(m))
        p.select("locus_id", "sample_id", plc_pred=pl.col(m)).write_parquet(RES / f"stage1_oof_{m}.parquet")
        print(f"{m}: wrote stage1_oof_{m}.parquet ({time.time() - t0:.0f}s)", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["tune", "run", "oof"])
    ap.add_argument("--loci", type=int, default=None)
    ap.add_argument("--jobs", type=int, default=30)
    ap.add_argument("--methods", nargs="+")
    a = ap.parse_args()
    if a.mode == "tune":
        a.loci = a.loci or 2000
    {"tune": tune, "run": run, "oof": oof}[a.mode](a)


if __name__ == "__main__":
    main()

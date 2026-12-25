"""Retrain vntrlen's three stages with a chosen set of read signals and, optionally, extra
(thinned or perturbed) training copies.  Same data split, settings and procedure as the shipped
models (pipeline/model/per_locus_calibration.py, calibration_transfer.py, global_residual.py,
scripts/make_shipped_bundle.py):

  Stage 1  per-repeat calibration curves (vntrlen.curves ridge -> isotonic/Theil-Sen) on the 212
           training people; out-of-fold estimates (5 folds over training people, the research
           pipeline's fold hash) for the rows the later stages learn from; full fits (paired and
           single-end) for every one of the 60,504 repeats.
  Stage 2  transfer model, log1p(length) from reference-derivable inputs + read signals, trained on
           training repeats x training people; out-of-fold over people for its own training rows.
  Stage 3  correction models (point, 5%, 95%) of log1p(truth) - log1p(anchor).
  Intervals  split-conformal shifts per core-spread group on the 26 interval-group people (full
           depth), and the depth-aware check's per-depth shifts re-calibrated on the same people
           thinned to 20/15/10/5x (dials kept as shipped) -- the shipped procedure.

Gradient-boosted trees use vntrlen.gbm.train (the shipped XGBoost settings).
Model sets are written to <WORK>/home/models/52ec291b8f70/<arm>/ (isolated VNTRLEN_HOME).
"""
from __future__ import annotations

import hashlib
import json
import pickle
import shutil
import time
import warnings
from pathlib import Path

import numpy as np
import polars as pl
from joblib import Parallel, delayed

import common as c
from vntrlen import curves, gbm, stack

SEED = 20260831
GBM_SEED = SEED          # boosting seed (its random 10% early-stopping rows); idea3_round2 _g<seed> arms change it
K = 5
MIN_N = 8
SHIP_META = json.loads((c.SHIPPED / "stack" / "stack.json").read_text())
STACK_FEATURES = SHIP_META["features"]
TRANSFER_FEATURES = SHIP_META["transfer_features"]
PLC_COLS = ["plc_pred", "plc_resid_sd", "transfer_pred", "transfer_ood", "plc_available"]
READ_FEATURES = [f for f in TRANSFER_FEATURES if not f.startswith("cov_") and f != "period"]
CACHE = c.WORK / "cache"
CACHE.mkdir(parents=True, exist_ok=True)
SETS = c.WORK / "home" / "models" / "52ec291b8f70"


def cv_fold(sid: str) -> int:
    h = hashlib.sha1(f"{SEED}:cv:{sid}".encode()).digest()
    return int.from_bytes(h[:8], "big") % K


def _h(*parts) -> str:
    return hashlib.sha1(json.dumps(parts, sort_keys=True, default=str).encode()).hexdigest()[:12]


# ------------------------------------------------------------------ training table
_TBL = None


def train_table() -> pl.DataFrame:
    """Training people x all repeats: read signals, sample profile, covariates, truth, folds (float32)."""
    global _TBL
    if _TBL is None:
        t0 = time.time()
        s = pl.scan_parquet(c.W / "model" / "model_table.parquet")
        names = s.collect_schema().names()
        feats = [x for x in dict.fromkeys(STACK_FEATURES + TRANSFER_FEATURES) if x in names and x not in PLC_COLS]
        tbl = (s.filter(pl.col("sample_fold") == "train")
               .select(["locus_id", "sample_id", "locus_fold", "combined_units"]
                       + [pl.col(x).cast(pl.Float64 if x in curves.SIGNAL_SHORTLIST else pl.Float32) for x in feats])
               .collect())
        tro = (pl.scan_parquet(c.W / "model" / "transfer_predictions.parquet").select("locus_id", "transfer_ood")
               .unique("locus_id").collect())
        tbl = tbl.join(tro, on="locus_id", how="left").with_columns(
            fold=pl.col("sample_id").map_elements(cv_fold, return_dtype=pl.Int8))
        _TBL = tbl
        print(f"training table: {tbl.height:,} rows x {tbl.width} columns ({time.time() - t0:.0f}s)", flush=True)
    return _TBL


# ------------------------------------------------------------------ stage 1: curves
def _fit_locus(lid, sig, y, fold, is_train_locus, shortlist, se_list):
    warnings.filterwarnings("ignore")
    np.seterr(all="ignore")
    full = {"pe": curves.fit_entry(sig, y, shortlist, MIN_N), "se": curves.fit_entry(sig, y, se_list, MIN_N)}
    oof = np.full(y.size, np.nan)
    per_fold = {}
    if is_train_locus:
        for f in range(K):
            held, fit = fold == f, fold != f
            if not held.any():
                continue
            e = curves.fit_entry({k: v[fit] for k, v in sig.items()}, y[fit], shortlist, MIN_N)
            per_fold[f] = e
            if e is not None:
                oof[held] = curves.predict_entry(e, {k: v[held] for k, v in sig.items()})[0]
    return lid, curves.dumps(full), oof, per_fold


def _fit_chunk(items, shortlist, se_list):
    return [_fit_locus(*it, shortlist, se_list) for it in items]


def fit_curves(shortlist: list[str], jobs: int = 20) -> dict:
    """{'full': lid -> curves json, 'oof': DataFrame(locus_id, sample_id, plc_pred), 'per_fold': lid -> {fold: entry},
    'resid_sd': lid -> resid sd}.  Cached by shortlist."""
    key = _h("curves", shortlist)
    f = CACHE / f"curves_{key}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    t0 = time.time()
    tbl = train_table().select("locus_id", "sample_id", "locus_fold", "combined_units", "fold", *shortlist)
    se_list = [x for x in shortlist if x not in curves.PAIR_SIGNALS]
    items, order = [], []
    for (lid,), g in tbl.group_by(["locus_id"], maintain_order=True):
        items.append((lid, {k: g[k].cast(pl.Float64).to_numpy() for k in shortlist},
                      g["combined_units"].cast(pl.Float64).to_numpy(), g["fold"].to_numpy(),
                      g["locus_fold"][0] == "train"))
        order.append(g["sample_id"])
    n = jobs * 8
    chunks = [items[i::n] for i in range(n)]
    res = [r for part in Parallel(n_jobs=jobs)(delayed(_fit_chunk)(ch, shortlist, se_list) for ch in chunks)
           for r in part]
    by = {r[0]: r for r in res}
    full, per_fold, oof_parts, rsd = {}, {}, [], {}
    for it, sids in zip(items, order):
        lid, cj, oof, pf = by[it[0]]
        full[lid] = cj
        per_fold[lid] = pf
        cl = curves.loads(cj)
        e = cl["pe"] or cl["se"]
        rsd[lid] = e[1]["resid_sd"] if e else np.nan
        if it[4]:
            oof_parts.append(pl.DataFrame({"locus_id": [lid] * len(sids), "sample_id": sids, "plc_pred": oof}))
    out = dict(full=full, per_fold=per_fold, oof=pl.concat(oof_parts), resid_sd=rsd, shortlist=shortlist)
    f.write_bytes(pickle.dumps(out))
    print(f"curves ({len(shortlist)} signals): {len(full):,} repeats in {time.time() - t0:.0f}s", flush=True)
    return out


# ------------------------------------------------------------------ stage 2/3 rows
def _X(df: pl.DataFrame, cols: list[str]) -> np.ndarray:
    return stack._X(df, cols).astype(np.float32)


def stage_rows(cv: dict, extra: pl.DataFrame | None = None) -> pl.DataFrame:
    """Training-quadrant rows (+ extra augmented rows, which carry their own plc_pred) with stage-1 columns."""
    tbl = train_table().filter(pl.col("locus_fold") == "train")
    tbl = tbl.join(cv["oof"], on=["locus_id", "sample_id"], how="left")
    if extra is not None:
        tbl = pl.concat([tbl.with_columns(copy=pl.lit("orig")), extra], how="diagonal_relaxed")
    else:
        tbl = tbl.with_columns(copy=pl.lit("orig"))
    rsd = pl.DataFrame({"locus_id": list(cv["resid_sd"]), "plc_resid_sd": list(cv["resid_sd"].values())})
    tbl = tbl.drop("plc_resid_sd", strict=False).join(rsd, on="locus_id", how="left")
    return tbl.with_columns(plc_pred=pl.when(pl.col("plc_pred").is_finite()).then(pl.col("plc_pred")),
                            ).with_columns(plc_available=pl.col("plc_pred").is_not_null().cast(pl.Float32))


def fit_transfer(rows: pl.DataFrame, feats: list[str], key: str) -> tuple[np.ndarray, Path]:
    """Out-of-fold transfer predictions for `rows` and the full transfer model path (cached by key)."""
    d = CACHE / f"transfer_{key}"
    if (d / "oof.npy").exists():
        return np.load(d / "oof.npy"), d / "transfer.json"
    d.mkdir(exist_ok=True)
    t0 = time.time()
    X = _X(rows, feats)
    y = np.log1p(np.clip(rows["combined_units"].to_numpy().astype(float), 0, None))
    fold = rows["fold"].to_numpy()
    gbm.save(gbm.train(X, y, seed=GBM_SEED), d / "transfer.json")
    oof = np.full(len(y), np.nan)
    for f in range(K):
        held = fold == f
        b = gbm.train(X[~held], y[~held], seed=GBM_SEED)
        gbm.save(b, d / f"transfer_fold{f}.json")
        oof[held] = gbm.predict(b, X[held])
    oof = np.clip(np.expm1(oof), 0, None)
    np.save(d / "oof.npy", oof)
    print(f"transfer model ({len(feats)} inputs) trained in {time.time() - t0:.0f}s", flush=True)
    return oof, d / "transfer.json"


def fit_stack(rows: pl.DataFrame, feats: list[str], d: Path) -> None:
    t0 = time.time()
    a = np.log1p(stack.anchor(rows))
    X = _X(rows, feats)
    r = (np.log1p(rows["combined_units"].to_numpy().astype(float)) - a)
    gbm.save(gbm.train(X, r, seed=GBM_SEED), d / "point.json")
    gbm.save(gbm.train(X, r, quantile=stack.ALPHA / 2, seed=GBM_SEED), d / "q_lo.json")
    gbm.save(gbm.train(X, r, quantile=1 - stack.ALPHA / 2, seed=GBM_SEED), d / "q_hi.json")
    print(f"correction models ({len(feats)} inputs, {len(r):,} rows) trained in {time.time() - t0:.0f}s", flush=True)


# ------------------------------------------------------------------ model set
def write_set(name: str, cv: dict, transfer_path: Path, stack_dir: Path, stack_feats: list[str],
              transfer_feats: list[str], info: dict) -> Path:
    d = SETS / name
    if d.exists():
        shutil.rmtree(d)
    (d / "stack").mkdir(parents=True)
    for f in ("point.json", "q_lo.json", "q_hi.json"):
        shutil.move(stack_dir / f, d / "stack" / f)
    shutil.copy(transfer_path, d / "stack" / "transfer.json")
    shutil.copy(c.SHIPPED / "stack" / "ood.npz", d / "stack" / "ood.npz")
    L = pl.read_parquet(c.SHIPPED / "loci.parquet")
    if cv["shortlist"] != curves.SIGNAL_SHORTLIST:
        full = cv["full"]
        L = L.with_columns(curves=pl.Series([full.get(l) for l in L["locus_id"].to_list()], dtype=pl.Utf8))
        L = L.with_columns(curve_signal=pl.col("curves").map_elements(
            lambda s: (lambda x: (x["pe"] or x["se"] or [None])[0])(curves.loads(s)), return_dtype=pl.Utf8))
    L.write_parquet(d / "loci.parquet")
    meta = dict(SHIP_META, features=stack_feats, transfer_features=transfer_feats,
                trained_on=f"212 training people; robust_retrain arm {name}", arm=info)
    (d / "stack" / "stack.json").write_text(json.dumps(meta, indent=1))
    for f in ("conditions.json", "trcompdb_annotation.parquet"):
        if (c.SHIPPED / f).exists():
            (d / f).symlink_to(c.SHIPPED / f)
    man = json.loads((c.SHIPPED / "manifest.json").read_text())
    man.update(name=name, source="experiment")
    (d / "manifest.json").write_text(json.dumps(man, indent=1))
    return d


def calibrate(d: Path) -> None:
    """Conformal shifts (full depth) and the depth-aware check's per-depth shifts on the 26
    interval-group people, as shipped; dials copied from the shipped settings."""
    import evalcore as ev
    import scoring
    ms = ev.model_set(d)
    pi = c.people("val")
    ship = json.loads((c.PKG / "vntrlen" / "data" / "depth_check_shipped_GRCh38_v1.json").read_text())
    tr = scoring.truth()
    new = dict(ship, model_set=d.name, made_by="robust_retrain/retrain.py calibrate(): shifts re-calibrated on the "
               "26 interval-group people at each depth for this model set; dials as shipped")
    shifts_full = None
    for s in new["settings"]:
        lab = s["label"]
        calls = ev.genotype_batch(ev.load_items("pi", pi, lab), ms, settings=None, keep_raw=True, flags=False)
        j = calls.join(tr, on=["sample_id", "locus_id"]).filter(pl.col("raw_lp").is_finite())
        lo, hi, lp = (j[x].to_numpy() for x in ("raw_lo", "raw_hi", "raw_lp"))
        t_all, sh = stack.conformal_shifts(lo, hi, j["truth"].to_numpy(), lp, j["interval_group"].to_numpy())
        s["shift_all"], s["shift_by_group"] = t_all, sh
        if lab == "full":
            shifts_full = (t_all, sh)
        print(f"  {d.name} {lab}: shift {t_all:+.3f} {sh}", flush=True)
    meta = json.loads((d / "stack" / "stack.json").read_text())
    meta["conformal_shift"], meta["conformal_shift_by_group"] = shifts_full
    (d / "stack" / "stack.json").write_text(json.dumps(meta, indent=1))
    (d / "depth_check.json").write_text(json.dumps(new, indent=1))
    ev._PARSED.pop(str(d), None)


def build(name: str, drop: list[str] = (), shortlist: list[str] | None = None,
          extra_fn=None, info: dict | None = None) -> Path:
    """One experimental model set.  drop: read signals removed from stages 2-3 (and from the curves
    when in the shortlist); extra_fn(cv) -> extra stage rows (augmentation) or None."""
    t0 = time.time()
    drop = list(drop)
    shortlist = shortlist or [s for s in curves.SIGNAL_SHORTLIST if s not in drop]
    cv = fit_curves(shortlist)
    extra = extra_fn(cv) if extra_fn else None
    rows = stage_rows(cv, extra)
    tf = [x for x in TRANSFER_FEATURES if x not in drop]
    sf = [x for x in STACK_FEATURES if x not in drop]
    tkey = _h("transfer", tf, info.get("augment") if info else None)   # transfer does not use the curves
    oof, tpath = fit_transfer(rows, tf, tkey)
    rows = rows.with_columns(transfer_pred=pl.Series(oof))
    sd = CACHE / f"stack_{name}"
    sd.mkdir(exist_ok=True)
    fit_stack(rows, sf, sd)
    d = write_set(name, cv, tpath, sd, sf, tf, dict(info or {}, drop=drop, shortlist=shortlist,
                                                     n_rows=rows.height))
    calibrate(d)
    print(f"model set {name} built in {time.time() - t0:.0f}s -> {d}", flush=True)
    return d

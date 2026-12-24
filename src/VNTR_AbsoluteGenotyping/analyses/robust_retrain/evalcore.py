"""Genotype cached read signals with any model set, exactly as `vntrlen genotype` does after
extraction (genotype.predict_rows + sex_adjust: curves, transfer, correction models, conformal
intervals, default depth-aware check, estimate cap, tiers, sample flags incl. the mismatch
warning), but many people at once: the per-repeat calibration curves are evaluated for all
people of a batch in one pass over the repeats (the package loops repeat by repeat per person).

check_against_package() confirms the result equals vntrlen's own output for the shipped models.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import polars as pl

import common as c
from vntrlen import conditions, curves, depthcheck, genotype, selfcal, stack, store

SHIPPED_CONDITIONS = conditions.load(c.SHIPPED)


def curve_estimates(feat: pl.DataFrame, parsed: dict, single_end: bool) -> pl.DataFrame:
    """plc_pred, plc_resid_sd, plc_available, curve_outside_range for every row (any number of people).
    `parsed`: locus_id -> curves.loads(...) entry."""
    feat = feat.with_row_index("_i")
    s = feat.sort("locus_id")
    lids = s["locus_id"].to_numpy()
    idx = s["_i"].to_numpy()
    cols = {k: s[k].cast(pl.Float64).to_numpy() for k in curves.SIGNAL_SHORTLIST if k in s.columns}
    n = feat.height
    pred, rsd, out = np.full(n, np.nan), np.full(n, np.nan), np.zeros(n, dtype=bool)
    if n == 0:
        return feat.drop("_i")
    brk = np.flatnonzero(lids[1:] != lids[:-1]) + 1
    starts = np.concatenate([[0], brk])
    ends = np.concatenate([brk, [len(lids)]])
    for a, b in zip(starts, ends):
        cv = parsed.get(lids[a])
        if not cv:
            continue
        entry = cv.get("se" if single_end else "pe") or cv.get("pe") or cv.get("se")
        if not entry:
            continue
        rows = idx[a:b]
        rsd[rows] = entry[1]["resid_sd"]
        pv, ov = curves.predict_entry(entry, {k: v[a:b] for k, v in cols.items()})
        ok = np.isfinite(pv)
        pred[rows[ok]] = pv[ok]
        out[rows[ok]] = ov[ok]
    return feat.drop("_i").with_columns(plc_pred=pl.Series(pred), plc_resid_sd=pl.Series(rsd),
                                        plc_available=pl.Series(np.isfinite(pred).astype(float)),
                                        curve_outside_range=pl.Series(out))


_orig_add = genotype.add_curve_estimates


def _passthrough(feat, loci, single_end):
    if "plc_pred" in feat.columns:
        return feat
    return _orig_add(feat, loci, single_end)


genotype.add_curve_estimates = _passthrough   # curves are computed in batch beforehand


_SC = None


def mismatch_settings():
    global _SC
    if _SC is None:
        _SC = selfcal.load(c.SHIPPED, "shipped_GRCh38_v1")
    return _SC


def sample_flags(kind: str, sid: str, feat: pl.DataFrame, nuis: dict) -> list[str]:
    """Condition flags + the mismatch warning, as vntrlen raises them by default (tiers only;
    estimates never depend on them).  Platform datasets: the flags vntrlen raised in the idea-2
    baseline run (selfcal/base run_info); people of 1000 Genomes: computed (bwa-mem, NovaSeq 6000)."""
    if kind == "platform":
        info = c.PKG / "validation" / "work" / "selfcal" / "base" / f"{sid}.run_info.json"
        sc = json.loads(info.read_text())["sample_conditions"]
        return [f for v in sc.values() for f in v.get("flags", [])]
    prof = conditions.profile(nuis, "bwa-mem", "novaseq_6000")
    fl = conditions.check(prof, sid, SHIPPED_CONDITIONS)
    s = mismatch_settings()
    if s and selfcal.score(feat, s) > s["warn_score"]:
        fl.append(selfcal.FLAG)
    return fl


def model_set(d: Path) -> store.ModelSet:
    return store.ModelSet(d)


_PARSED: dict = {}


def parsed_curves(ms: store.ModelSet) -> dict:
    k = str(ms.dir)
    if k not in _PARSED:
        L = ms.loci
        _PARSED[k] = {l: curves.loads(x) for l, x in zip(L["locus_id"].to_list(), L["curves"].to_list())}
    return _PARSED[k]


def depth_setting(ms: store.ModelSet, nuis: dict, settings: dict | None | str = "default"):
    """The depth-aware check setting vntrlen would use (settings='default': the model set's own
    file, else the package copy for its name; None: check off)."""
    if settings is None:
        return None
    if settings == "default":
        settings = depthcheck.load(ms.dir, ms.name)
    prof = conditions.profile(nuis, "bwa-mem", "novaseq_6000")
    return depthcheck.choose(settings, prof.get("depth"))


def genotype_batch(items: list[tuple], ms: store.ModelSet, settings="default", keep_raw: bool = False,
                   flags: bool = True) -> pl.DataFrame:
    """items: (kind, sid, feat, nuis).  Returns calls (one row per person x repeat)."""
    parsed = parsed_curves(ms)
    out = []
    se_groups: dict[bool, list] = {}
    for it in items:
        se = bool(it[2]["single_end"][0]) if "single_end" in it[2].columns else False
        se_groups.setdefault(se, []).append(it)
    cols = genotype.OUT_COLUMNS + (genotype.RAW_COLUMNS if keep_raw else [])
    for se, its in se_groups.items():
        allf = pl.concat([f.with_columns(_k=pl.lit(i)) for i, (_, _, f, _) in enumerate(its)], how="diagonal_relaxed")
        allf = curve_estimates(allf, parsed, se)
        for i, (kind, sid, f0, nuis) in enumerate(its):
            f = allf.filter(pl.col("_k") == i).drop("_k")
            fl = sample_flags(kind, sid, f0, nuis) if flags else []
            ds = depth_setting(ms, nuis, settings)
            r = genotype.predict_rows(f, ms, se, fl, False, ds)
            r = genotype.sex_adjust(r, conditions.sex_chromosomes(f0))
            out.append(r.select([x for x in cols if x in r.columns]).with_columns(
                dataset=pl.lit(f"{kind}:{sid}")))
    return pl.concat(out, how="diagonal_relaxed")


def load_items(kind: str, ids: list[str], depth: str = "full") -> list[tuple]:
    items = []
    for sid in ids:
        r = c.load_condition(kind, sid, depth)
        if r is None:
            raise SystemExit(f"no cached signals for {kind}:{sid}@{depth}")
        items.append((kind, sid, r[0], r[1]))
    return items


def check_against_package() -> None:
    """Shipped models on 2 test people (full depth, 10x) and dataset A0: must equal vntrlen's own runs."""
    ms = model_set(c.SHIPPED)
    V = c.PKG / "validation" / "work"
    for kind, ids, depth, ref in (("test", ["HG00099", "HG00128"], "full", V / "selfcal" / "base" / "test_{}.tsv"),
                                  ("test", ["HG00099"], "10", V / "depth" / "10" / "{}.tsv"),
                                  ("platform", ["A0"], "full", V / "selfcal" / "base" / "{}.tsv")):
        got = genotype_batch(load_items(kind, ids, depth), ms)
        for sid in ids:
            want = pl.read_csv(str(ref).format(sid), separator="\t", columns=["locus_id", "est_units", "tier"],
                               schema_overrides={"est_units": pl.Float64})
            name = c.PLATFORM[sid] if kind == "platform" else sid
            g = got.filter(pl.col("sample_id") == name).select("locus_id", "est_units", "tier")
            j = want.join(g, on="locus_id", suffix="_new")
            d = (j["est_units"] - j["est_units_new"]).abs()
            print(f"{kind}:{sid}@{depth}: {j.height:,} calls; max |diff| {d.max():.4f}; "
                  f"rounded differ {(j['est_units'].round() != j['est_units_new'].round()).sum()}; "
                  f"tier differs {(j['tier'] != j['tier_new']).sum()}")


if __name__ == "__main__":
    check_against_package()

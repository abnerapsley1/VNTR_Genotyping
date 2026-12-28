"""Phase 1 scoring: simulated standard reads vs the same people's real reads, all three tools, with the
paper metrics (src/VNTR_Benchmark/group_metrics.py via robustness/score_robustness.py; nothing there is
changed), plus the pass bar of the plan (section 0, decision 5).

  pilot   full depth.  vntrlen: default settings on both (genotype_runs.py full real / full <tag>).
          danbing-tk: real = the original full-depth runs (as figure 2); simulated = tools.py.
          GangSTR: real = the original full-depth runs; simulated = tools.py.
  depth   20/15/10/5x.  Real: the depth test's own results for these people (vntrlen depth_raw + the
          shipped depth check, as score_robustness_depthcheck.py; GangSTR / danbing-tk thinned runs).
          Simulated: the same steps on the simulated CRAM / FASTQ.

Truth: the long-read truth (gt_long, both copies called).  'agree' repeats: those where the repeat
lengths measured on the downloaded assemblies (truth.py) equal gt_long, i.e. where the simulated genome
certainly has the truth's lengths.  repeat_r needs >= 8 people here (the paper uses 20; there are 8).

    python score_sim.py [--tag standard] [--depth]           (vntr_analysis env: needs polars, yaml and sklearn)
-> work/simulation/scores/<tag>_pilot_by_group.tsv, <tag>_passbar.tsv, <tag>_same_estimate.tsv,
   <tag>_signals.tsv, <tag>_profile.tsv (and <tag>_depth_by_group.tsv with --depth)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORK = HERE.parent / "work" / "simulation"
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark" / "robustness"))
import score_robustness as sr  # noqa: E402
import score_robustness_depthcheck as sdc  # noqa: E402
import danbing_lengths as dl  # noqa: E402

sr.gm.MIN_PEOPLE_R = 8
PEOPLE = ["HG00514", "HG00128", "HG01167", "HG02818", "HG03704", "NA18940", "HG02011", "NA19776"]
OUT = WORK / "scores"
CI = ["ci90_lo_units", "ci90_hi_units"]


def _ex(m: dict) -> dict:
    return {k: v for k, v in m.items() if Path(v).exists()}


def vn_full(cond: str, people) -> pl.DataFrame:
    parts = []
    for sid in people:
        f = WORK / "vntrlen" / cond / "full" / f"{sid}.tsv"
        if not f.exists():
            continue
        d = pl.read_csv(f, separator="\t", columns=["locus_id", "est_units", "tier", *CI],
                        schema_overrides={"tier": pl.Utf8}, null_values=[""])
        parts.append(d.select("locus_id", sample_id=pl.lit(sid),
                              vntrlen=pl.when(pl.col("tier") == "NA").then(None).otherwise(pl.col("est_units"))
                              .cast(pl.Float64), lo=pl.col(CI[0]).cast(pl.Float64), hi=pl.col(CI[1]).cast(pl.Float64)))
    return pl.concat(parts)


def gs_calls(cond: str, depth: str, people):
    if cond == "real":
        base = sr.GSO if depth == "full" else sr.W / "gangstr" / "depth" / depth
    else:
        base = WORK / "gangstr" / cond / depth
    f = _ex({s: base / f"{s}.tsv" for s in people})
    return sr.gangstr_calls(f) if f else None


def db_calls(cond: str, depth: str, people):
    if cond == "real" and depth == "full":
        return dl.predict_matrix(None, set(people))
    base = sr.W / "danbing" / "depth" / depth if cond == "real" else WORK / "danbing" / cond / depth
    f = {s: Path(f"{base / s}.tr.kmers") for s in people if Path(f"{base / s}.done").exists()}
    return sr.danbing_calls(f) if f else None


def vn_thin(cond: str, depth: str, people) -> pl.DataFrame:
    sdc.RAW = sr.V / "depth_raw" if cond == "real" else WORK / "vntrlen" / cond
    return sdc.vntrlen_checked(depth, sorted(people))


def agree_loci() -> pl.DataFrame | None:
    f = WORK / "truth" / "assembly_truth.parquet"
    if not f.exists():
        return None
    a = pl.read_parquet(f)
    return a.filter(pl.col("asm_units") == pl.col("gt_units")).select("sample_id", "locus_id")


def score(vn, db, gs, people, cond, truthset, agree) -> pl.DataFrame:
    d = sr.assemble(vn.drop("lo", "hi", strict=False) if vn is not None else None, db, gs, set(people))
    if truthset == "agree" and agree is not None:
        d = d.join(agree, on=["sample_id", "locus_id"], how="inner")
    r = sr.score_condition(d, "sim_pilot", cond)
    if vn is not None and "lo" in vn.columns:   # vntrlen's 90% interval coverage (own calls)
        c = d.join(vn.select("sample_id", "locus_id", "lo", "hi"), on=["sample_id", "locus_id"]).filter(
            pl.col("vntrlen").is_finite())
        cov = sr.gm.score(c, "vntrlen", lo="lo", hi="hi").select("spread", "coverage90", "ci90_width")
        r = r.join(cov.with_columns(tool=pl.lit("vntrlen"), scope=pl.lit("own")), on=["spread", "tool", "scope"],
                   how="left")
    return r.with_columns(truthset=pl.lit(truthset))


def pilot(tag: str, people: list[str]) -> None:
    agree = agree_loci()
    res = []
    for cond in ("real", tag):
        vn = vn_full(cond, people)
        have = sorted(vn["sample_id"].unique())
        db, gs = db_calls(cond, "full", have), gs_calls(cond, "full", have)
        for ts in (["gt", "agree"] if agree is not None else ["gt"]):
            res.append(score(vn, db, gs, have, "real" if cond == "real" else "simulated", ts, agree))
    t = pl.concat(res, how="diagonal_relaxed")
    OUT.mkdir(parents=True, exist_ok=True)
    t.write_csv(OUT / f"{tag}_pilot_by_group.tsv", separator="\t", float_precision=4)
    # pass bar, items 1-2: improvement over guessing, real vs simulated
    own = t.filter(pl.col("scope") == "own")
    w = (own.select("truthset", "tool", "spread", "condition", "improvement")
         .pivot(on="condition", index=["truthset", "tool", "spread"], values="improvement")
         .with_columns(diff=pl.col("simulated") - pl.col("real"))
         .with_columns(limit=pl.when(pl.col("spread") == "all").then(0.03).otherwise(0.05))
         .with_columns(passes=pl.col("diff").abs() <= pl.col("limit")))
    w.write_csv(OUT / f"{tag}_passbar.tsv", separator="\t", float_precision=4)
    print(w.filter(pl.col("truthset") == "gt"))
    # item 3: same whole-unit estimate (vntrlen, every repeat both called)
    r, s = vn_full("real", people), vn_full(tag, people)
    j = r.join(s, on=["sample_id", "locus_id"], suffix="_sim").filter(
        pl.col("vntrlen").is_finite() & pl.col("vntrlen_sim").is_finite())
    j = sr.gm.add_spread(j).with_columns(same=pl.col("vntrlen").round() == pl.col("vntrlen_sim").round(),
                                         within1=(pl.col("vntrlen").round() - pl.col("vntrlen_sim").round()).abs() <= 1)
    same = pl.concat([j.group_by("spread").agg(n=pl.len(), same=pl.col("same").mean(), within1=pl.col("within1").mean()),
                      j.select(spread=pl.lit("all"), n=pl.len(), same=pl.col("same").mean(),
                               within1=pl.col("within1").mean())]).sort("spread")
    per = j.group_by("sample_id").agg(same=pl.col("same").mean()).sort("sample_id")
    same.write_csv(OUT / f"{tag}_same_estimate.tsv", separator="\t", float_precision=4)
    per.write_csv(OUT / f"{tag}_same_estimate_by_person.tsv", separator="\t", float_precision=4)
    print(same, per)
    signals(tag, people)


def signals(tag: str, people: list[str]) -> None:
    """Items 4-5: vntrlen's per-repeat signals and sample profile, real vs simulated; mismatch flag."""
    rows, prof = [], []
    for sid in people:
        fr = sorted((WORK / "features" / "real").glob(f"{sid}.*.features.parquet"))
        fs = sorted((WORK / "features" / tag).glob(f"{sid}.*.features.parquet"))
        if not (fr and fs):
            continue
        a, b = pl.read_parquet(fr[0]), pl.read_parquet(fs[0])
        num = [c for c, t in a.schema.items() if t.is_numeric() and c in b.columns and not c.startswith("nuis_")
               and c not in ("array_start0", "array_end0", "start", "end", "period")]
        j = a.select("locus_id", *num).join(b.select("locus_id", *num), on="locus_id", suffix="__sim")
        for c in num:
            x, y = j[c].cast(pl.Float64).to_numpy(), j[f"{c}__sim"].cast(pl.Float64).to_numpy()
            ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() < 100:
                continue
            x, y = x[ok], y[ok]
            sx = np.std(x)
            rows.append(dict(sample_id=sid, feature=c, real_mean=float(x.mean()), sim_mean=float(y.mean()),
                             real_p50=float(np.median(x)), sim_p50=float(np.median(y)),
                             real_p90=float(np.percentile(x, 90)), sim_p90=float(np.percentile(y, 90)),
                             corr=float(np.corrcoef(x, y)[0, 1]) if sx > 0 and np.std(y) > 0 else float("nan"),
                             std_mean_diff=float((y.mean() - x.mean()) / sx) if sx > 0 else float("nan")))
        for cond, d in (("real", "real"), ("simulated", tag)):
            nj = sorted((WORK / "features" / d).glob(f"{sid}.*.nuisance.json"))
            ri = WORK / "vntrlen" / d / "full" / f"{sid}.run_info.json"
            n = json.loads(nj[0].read_text()) if nj else {}
            info = json.loads(ri.read_text()) if ri.exists() else {}
            sc = info.get("sample_conditions", {}).get(sid, {})
            gcc = n.get("gc_depth_curve") or {}
            prof.append(dict(sample_id=sid, cond=cond, depth_median=n.get("depth_median"),
                             insert_median=n.get("insert_median"), insert_mad=n.get("insert_mad"),
                             insert_p10=n.get("insert_p10"), insert_p90=n.get("insert_p90"),
                             read_length=n.get("read_length_mode"), mapq0=n.get("mapq0_frac_global"),
                             gc_rich_ratio=(np.mean([v for k, v in gcc.items() if 0.55 <= float(k) <= 0.65]) /
                                            np.mean([v for k, v in gcc.items() if 0.30 <= float(k) <= 0.40]))
                             if gcc else None,
                             flags=",".join(sc.get("flags", [])) if isinstance(sc, dict) else str(sc),
                             mismatch_score=(sc.get("self_calibration") or {}).get("score")
                             if isinstance(sc, dict) and isinstance(sc.get("self_calibration"), dict) else None))
    if rows:
        s = pl.DataFrame(rows)
        s.write_csv(OUT / f"{tag}_signals_by_person.tsv", separator="\t", float_precision=4)
        agg = (s.group_by("feature").agg(pl.col("real_mean").mean(), pl.col("sim_mean").mean(),
                                         pl.col("corr").median().alias("corr_median"),
                                         pl.col("std_mean_diff").median().alias("std_mean_diff_median"),
                                         pl.col("std_mean_diff").abs().max().alias("std_mean_diff_absmax"))
               .with_columns(rel_diff=(pl.col("sim_mean") - pl.col("real_mean")) / pl.col("real_mean").abs())
               .sort("std_mean_diff_median", descending=True))
        agg.write_csv(OUT / f"{tag}_signals.tsv", separator="\t", float_precision=4)
        with pl.Config(tbl_rows=100, tbl_width_chars=200):
            print(agg)
    if prof:
        p = pl.DataFrame(prof)
        p.write_csv(OUT / f"{tag}_profile.tsv", separator="\t", float_precision=4)
        with pl.Config(tbl_rows=40, tbl_width_chars=200):
            print(p)


def depth(tag: str, people: list[str]) -> None:
    res = []
    for d in ["20", "15", "10", "5"]:
        for cond in ("real", tag):
            have = [s for s in people if (WORK / "vntrlen" / tag / d / f"{s}.tsv").exists()]
            if not have:
                continue
            vn = vn_thin(cond, d, have)
            db, gs = db_calls(cond, d, have), gs_calls(cond, d, have)
            r = sr.score_condition(sr.assemble(vn, db, gs, set(have)), "sim_depth", f"{d}")
            res.append(r.with_columns(source=pl.lit("real" if cond == "real" else "simulated"),
                                      n_people_cond=pl.lit(len(have))))
    t = pl.concat(res, how="diagonal_relaxed")
    t.write_csv(OUT / f"{tag}_depth_by_group.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=200):
        print(t.filter((pl.col("scope") == "own") & (pl.col("spread") == "all"))
              .select("condition", "source", "tool", "improvement", "n_people").sort("tool", "condition", "source"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="standard")
    ap.add_argument("--people", nargs="+", default=PEOPLE)
    ap.add_argument("--depth", action="store_true")
    a = ap.parse_args()
    if a.depth:
        depth(a.tag, a.people)
    else:
        pilot(a.tag, a.people)


if __name__ == "__main__":
    main()

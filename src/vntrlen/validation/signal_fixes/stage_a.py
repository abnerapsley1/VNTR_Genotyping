"""Section 10b stage (a): fixes 1r, 2, 3 and 5 on SAVED read signals, re-scored with the SHIPPED models (no
retraining), per spread group, against long-read truth.  Plan doc: docs/variable_decomposition_plan.md,
section 10b, "10b-1r / 2 / 3 / 5".

Variants per sample (fixes.py has the formulas):
  shipped         as released
  fix1            10a's "count+shift": crossing-pair count and shift, panel L* (= fix_test.py, for comparison)
  fix1r_it1..3    the same with the person's own first-pass allele length, iterated 1-3 times
  fix2            crossing pairs' lengths (median, p10, p90, MAD, shift, gap, pa_*) quantile-mapped, panel L*
  fix1+2          fix1's count with panel L* plus fix2
  fix3_gp         read-loss factor at the rulers, bins GC x motif length
  fix3_gpl        ... x repeat length
  fix5            reads-inside signals converted to 150-base reads
  round 3 (after the design check found the count factor exploding for narrow libraries, upper cap 2):
  fix1_cap2, fix1+2_cap2, fix1r_cap2 (2 iterations), combined_cap2 (5 -> own-length loop with capped count + fix2)
  combined_gp/_gpl  5 -> 3 (gp or gpl bins) -> own-length loop (count + fix2 lengths), 3 iterations; which of the
                  two is reported is chosen on the design set; combined_5+3_* = the first pass of that loop

Fairness: design choices (fix 3 bins, number of iterations) are made on the design set only (26 interval-group
people, Google HG002 A0-A3, HiSeq 2500 G); everything else is held back and scored with the same settings.

    python stage_a.py design            -> work/signal_fixes/stage_a_design.parquet
    python stage_a.py held [--fix3 gpl --iters 3]
    python stage_a.py table             -> src/VNTR_Benchmark/figures/signal_fixes_stage_a*.tsv   (new)
"""
from __future__ import annotations

import argparse
import glob
import json
import multiprocessing as mp
import os
import sys
import time

for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(v, "3")

import numpy as np
import polars as pl

import fixes as fx

FF = fx.HERE.parent / "fragment_features"
sys.path.insert(0, str(FF))
import analyze as a  # noqa: E402  (sets VNTRLEN_HOME to the phase 3 home: shipped models)
import fix_test as ft  # noqa: E402

VARW = fx.WORK / "variables"
HC = fx.WORK / "home" / "cache" / "features"
KEEP = fx.WORK / "platform" / "reads" / "keep"
FHA = fx.WORK / "fragment_features" / "fraghist_all"
AG = fx.ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work"
FIG = a.FIG
PLATFORM = {"A0": "HG002", "A1": "HG002", "A2": "HG002", "A3": "HG002", "C0": "HG005", "C1": "HG005",
            "C2": "HG005", "C3": "HG005", "D": "HG002", "E": "HG005", "F": "HG002", "G": "HG00514"}
DESIGN_PLATFORMS = ["A0", "A1", "A2", "A3", "G"]
AUTO = a.AUTO


# ------------------------------------------------------------------------------------------------ samples
def _own_hist(name, H):
    f = FHA / f"{name}.npy"
    if f.exists():
        h = np.load(f).astype(float)
        return (np.arange(h.size) * fx.BIN + fx.BIN / 2, h), "own"
    if name in H:
        return H[name], "own"
    return None, None


def _platform_file(sid):
    """vntrlen's cached feature table for a kept platform dataset (cache key as robust_retrain/common.py)."""
    from vntrlen import bed as bedmod, extract
    aln = next(p for p in (KEEP / f"{sid}.cram", KEEP / f"{sid}.bam") if p.exists())
    global _TG
    if "_TG" not in globals():
        loci = pl.read_parquet(a.store.all_sets()[0].dir / "loci.parquet",
                               columns=["chrom", "start", "end", "period", "motifs", "locus_id"])
        _TG = bedmod.to_targets(loci)
    os.environ.pop(extract.DOWNSAMPLE_ENV, None)
    k = extract.cache_key(str(aln), _TG)
    hits = glob.glob(str(HC / f"*.{k}.features.parquet"))
    return hits[0] if hits else None


def samples() -> list[dict]:
    H = ft.hists()
    S = []

    def add(label, person, path, hist, src, group, kind):
        if path and ft.full(str(path)):
            S.append(dict(label=label, person=person, path=str(path), hist=hist, hist_src=src, group=group, kind=kind))
        else:
            print("skip (no full feature table):", label, path, flush=True)

    # design: 26 interval-group people (full depth), A0-A3, G ; held: 52 test people, C0-C3, D, E, F
    sp = pl.read_parquet(AG / "model" / "sample_split.parquet")
    fold = dict(zip(sp["sample_id"], sp["fold"]))
    best = {}
    for nf in glob.glob(str(HC / "*.nuisance.json")):
        d = json.load(open(nf))
        s = d["sample_id"]
        if fold.get(s) in ("val", "test") and d.get("read_length_mode") == 150:
            pq = nf.replace(".nuisance.json", ".features.parquet")
            if (s not in best or d["depth_median"] > best[s][0]) and ft.full(pq):
                best[s] = (d["depth_median"], pq, d["insert_median"])
    for s, (_, pq, ins) in sorted(best.items()):
        h, src = _own_hist(s, H)
        if h is None:
            h, src = ft.scaled_ref(H, ins), "training reference rescaled to own median"
        grp = "design" if fold[s] == "val" else "held"
        add(f"{'interval group' if grp == 'design' else '1000G test'} {s}", s, pq, h, src, grp,
            "interval group" if grp == "design" else "1000G test")
    for p, person in PLATFORM.items():
        h, src = _own_hist(p, H)
        path = _platform_file(p)
        if h is None and path:
            ins = json.load(open(path.replace(".features.parquet", ".nuisance.json"))).get("insert_median")
            h, src = (ft.scaled_ref(H, ins), "training reference rescaled") if ins else (None, "single-end")
        add(f"platform {p}", person, path, h, src, "design" if p in DESIGN_PLATFORMS else "held", "platform")
    # held: section 5 / 6 / 4 / 8 copies of HG002 / HG005
    fl = VARW / "fragment_length" / "phase3" / "vntrlen" / "features"
    pc = VARW / "pcr" / "phase3" / "vntrlen" / "features"
    rl = VARW / "read_length" / "phase3" / "vntrlen" / "features"
    er = VARW / "machine" / "phase3" / "vntrlen" / "features"
    plan = json.loads((VARW / "fragment_length" / "phase3" / "plan.json").read_text())
    for p, person in (("2", "HG002"), ("5", "HG005")):
        f = lambda d: d / f"{person}.shipped_GRCh38_v1.features.parquet"  # noqa: E731
        add(f"{person} Element standard", person, f(fl / f"ES{p}.eq"), H[f"ES{p}"], "own", "held", "Element")
        add(f"{person} Element long insert", person, f(fl / f"EL{p}.eq"), H[f"EL{p}"], "own", "held", "Element")
        add(f"{person} Google PCR-free 25x", person, f(rl / f"N{p}.orig_f49"), H[f"N{p}"], "own", "held", "Google 25x")
        add(f"{person} Google PCR-plus 25x", person, f(pc / f"P{p}.orig_eq"), H[f"P{p}"], "own", "held", "Google 25x")
        for tag, hh in (("pcr_frag", f"P{p}"), ("pcr_gc", f"N{p}"), ("pcr_both", f"P{p}")):
            add(f"{person} PCR rebuild {tag}", person, f(pc / f"N{p}.{tag}"), H[hh],
                f"{hh} (the spread the copy was built to)", "held", "PCR rebuild")
        fN, wN = H[f"N{p}"]
        for t, v in sorted(plan[f"N{p}"]["levels"].items(), key=lambda kv: int(kv[0])):
            add(f"{person} chosen pairs {t}", person, f(fl / f"N{p}.frag{t}"),
                (fN, wN * np.minimum(1.0, np.exp(-v["k"] * (fN - v["lref"])))), "source x keep weight", "held",
                "fragment copies")
            add(f"{person} twin of {t}", person, f(fl / f"N{p}.flat{round(100 * v['share'])}"), H[f"N{p}"], "own",
                "held", "fragment copies")
        for tag in ("rl150_f49", "rl126_eq", "rl100_eq", "rl75_eq", "rl126_f49", "rl100_f49", "rl75_f49"):
            add(f"{person} read length {tag}", person, f(rl / f"N{p}.{tag}"), H[f"N{p}"], "own", "held",
                "read length")
        for d in sorted(glob.glob(str(er / f"N{p}.err_*"))):
            add(f"{person} errors {os.path.basename(d).split('.', 1)[1]}", person, f(fx.Path(d)), H[f"N{p}"], "own",
                "held", "errors")
    for tag in ("rl250_f55", "rl150_eq"):
        add(f"HG002 W2 read length {tag}", "HG002", rl / f"W2.{tag}" / "HG002.shipped_GRCh38_v1.features.parquet",
            H["W2"], "own", "held", "read length")
    return S


# ------------------------------------------------------------------------------------------------ model
_W = {}


def _init():
    _W["ms"] = a.store.all_sets()[0]
    _W["ref"] = fx.load_ruler_ref()
    _W["H"] = ft.hists()


def predict(feat: pl.DataFrame) -> tuple[np.ndarray, pl.DataFrame]:
    ms = _W["ms"]
    ds = a.depthcheck.choose(a.depthcheck.load(ms.dir, ms.name), feat["nuis_depth_median"].drop_nulls()[0])
    out = a.genotype.predict_rows(feat, ms, bool(feat["single_end"].drop_nulls()[0]) if "single_end" in feat.columns
                                  and feat["single_end"].drop_nulls().len() else False, None, False, ds)
    calls = out.select("locus_id", "chrom", vntrlen=pl.when(pl.col("tier") == "NA").then(None)
                       .otherwise(pl.col("est_units")).cast(pl.Float64))
    est = feat.select("locus_id").join(calls.select("locus_id", "vntrlen"), on="locus_id", how="left",
                                       maintain_order="left")["vntrlen"].to_numpy().astype(float)
    return est, calls


_truth = {}


def score_calls(calls: pl.DataFrame, person: str) -> pl.DataFrame:
    if person not in _truth:
        _truth[person] = a.sr.truth({person}).join(a.sr.loci(), on="locus_id", how="inner")
    d = _truth[person].join(calls.filter(pl.col("chrom").is_in(AUTO)).drop("chrom"), on="locus_id", how="inner")
    s = a.gm.score(d.filter(pl.col("vntrlen").is_finite()), "vntrlen", pooled=True)
    return s.select("spread", "improvement", "mean_abs_err", mean_est=pl.lit(float(d["vntrlen"].mean())))


def run_sample(job) -> tuple[list[dict], dict]:
    smp, variants, fix3, iters = job
    t0 = time.time()
    ms, ref = _W["ms"], _W["ref"]
    loci = ms.loci
    feat = pl.read_parquet(smp["path"]).sort("locus_id")
    rows, info = [], dict(label=smp["label"], read_length=fx.read_length(feat), hist_src=smp["hist_src"])
    cache: dict[str, np.ndarray] = {}

    def rec(name, tbl=None, est_calls=None):
        est, calls = est_calls if est_calls is not None else predict(tbl)
        cache[name] = est
        for r in score_calls(calls, smp["person"]).iter_rows(named=True):
            rows.append(dict(sample=smp["label"], person=smp["person"], group=smp["group"], kind=smp["kind"],
                             variant=name, **r))
        return est

    seen = []

    def predfn(t):
        e, c = predict(t)
        seen.append(c)
        return e

    est0 = rec("shipped", feat) if "shipped" in variants else predict(feat)[0]
    pairs = fx.has_pairs(feat) and smp["hist"] is not None and float(np.sum(smp["hist"][1])) > 0
    Lp = fx.lstar_panel(feat, loci)
    geo = fx.Geometry(smp["hist"], _W["H"]["REF"], fx.read_length(feat)) if pairs else None
    if "fix1" in variants and pairs:
        rec("fix1", fx.count_fix(feat, geo, Lp))
    if "fix1r" in variants and pairs:
        prev = est0
        seen.clear()
        res = fx.iterate_own_length(feat, geo, loci, predfn, n_iter=iters, first=est0)
        for (k, t, est, L), calls in zip(res, seen):
            rec(f"fix1r_it{k}", est_calls=(est, calls))
            dl = np.abs(np.where(np.isfinite(est), est, 0) - np.where(np.isfinite(prev), prev, 0))
            info[f"fix1r_it{k}_mean_abs_change_units"] = float(np.nanmean(dl))
            info[f"fix1r_it{k}_share_calls_moved_gt_0.5u"] = float(np.mean(dl > 0.5))
            prev = est
    if "fix2" in variants and pairs:
        rec("fix2", fx.map_lengths(feat, geo, Lp))
    if "fix1+2" in variants and pairs:
        rec("fix1+2", fx.map_lengths(fx.count_fix(feat, geo, Lp, shift=False), geo, Lp))
    for v in ("gp", "gpl"):
        if f"fix3_{v}" in variants:
            t, inf = fx.ruler_fix(feat, ref, use_len=(v == "gpl"))
            info[f"fix3_{v}_factors"] = {k: round(x, 4) for k, x in inf.items()}
            rec(f"fix3_{v}", t)
    if "fix5" in variants:
        rec("fix5", fx.readlen_fix(feat, loci))
    if "combined" in variants:
        for v in ("gp", "gpl"):
            t = fx.readlen_fix(feat, loci)
            t = fx.ruler_fix(t, ref, use_len=(v == "gpl"))[0]
            if pairs:
                e1 = rec(f"combined_5+3_{v}", t)
                seen.clear()
                res = fx.iterate_own_length(t, geo, loci, predfn, n_iter=iters, lengths=True, first=e1)
                rec(f"combined_{v}", est_calls=(res[-1][2], seen[-1]))
            else:
                rec(f"combined_{v}", t)
    # second round (after the design check: the sparse anchored count made fix 3's factors unstable)
    noanc = [x for x in fx.RULER_SIGNALS if x != "anchored_irr_count_norm"]
    if "fix3_noanc_gp" in variants:
        t, inf = fx.ruler_fix(feat, ref, use_len=False, signals=noanc)
        info["fix3_noanc_gp_factors"] = {k: round(x, 4) for k, x in inf.items()}
        rec("fix3_noanc_gp", t)
    for v in ("combined_no3", "combined_noanc_gp"):
        if v not in variants:
            continue
        t = fx.readlen_fix(feat, loci)
        if v == "combined_noanc_gp":
            t = fx.ruler_fix(t, ref, use_len=False, signals=noanc)[0]
        if pairs:
            e1 = rec(f"{v}_first_pass", t)
            seen.clear()
            res = fx.iterate_own_length(t, geo, loci, predfn, n_iter=iters, lengths=True, first=e1)
            rec(v, est_calls=(res[-1][2], seen[-1]))
        else:
            rec(v, t)
    # third round (after the design check: the count factor explodes for narrow libraries; upper cap 2)
    cap = fx.COUNT_CAP
    if pairs and "fix1_cap2" in variants:
        rec("fix1_cap2", fx.count_fix(feat, geo, Lp, cap=cap))
    if pairs and "fix1+2_cap2" in variants:
        rec("fix1+2_cap2", fx.map_lengths(fx.count_fix(feat, geo, Lp, shift=False, cap=cap), geo, Lp))
    if pairs and "fix1r_cap2" in variants:
        seen.clear()
        res = fx.iterate_own_length(feat, geo, loci, predfn, n_iter=iters, first=est0, cap=cap)
        rec("fix1r_cap2", est_calls=(res[-1][2], seen[-1]))
    if "combined_cap2" in variants:
        t = fx.readlen_fix(feat, loci)
        if pairs:
            e1 = rec("combined_cap2_first_pass", t)
            seen.clear()
            res = fx.iterate_own_length(t, geo, loci, predfn, n_iter=iters, lengths=True, first=e1, cap=cap)
            rec("combined_cap2", est_calls=(res[-1][2], seen[-1]))
        else:
            rec("combined_cap2", t)
    info["seconds"] = round(time.time() - t0)
    print(smp["label"], info["seconds"], "s", [(r["variant"], round(r["improvement"], 3)) for r in rows
                                                if r["spread"] == "all"], flush=True)
    return rows, info


VARIANTS = ["shipped", "fix1", "fix1r", "fix2", "fix1+2", "fix3_gp", "fix3_gpl", "fix5", "combined"]
VARIANTS_V2 = ["fix3_noanc_gp", "combined_no3", "combined_noanc_gp"]
VARIANTS_V3 = ["fix1_cap2", "fix1+2_cap2", "fix1r_cap2", "combined_cap2"]


def run(group: str, fix3: str, iters: int, procs: int, only: str | None = None, kinds: str | None = None,
        variants: list[str] = VARIANTS, tag: str = ""):
    S = [s for s in samples() if s["group"] == group]
    if only:
        S = [s for s in S if only in s["label"]]
    if kinds:
        S = [s for s in S if s["kind"] in kinds.split(",")]
    print(len(S), "samples in", group, flush=True)
    out = fx.SFW / f"stage_a_{group}{tag}.parquet"
    done_rows, done_info = [], []
    if out.exists():                                       # resumable
        old = pl.read_parquet(out)
        done = set(old["sample"].unique())
        done_rows = old.to_dicts()
        S = [s for s in S if s["label"] not in done]
        inf = fx.SFW / f"stage_a_{group}{tag}_info.jsonl"
        done_info = [json.loads(x) for x in open(inf)] if inf.exists() else []
    jobs = [(s, variants, fix3, iters) for s in S]
    rows, infos = list(done_rows), list(done_info)
    with mp.get_context("spawn").Pool(procs, initializer=_init) as pool:
        for i, (r, inf) in enumerate(pool.imap_unordered(run_sample, jobs)):
            rows += r
            infos.append(inf)
            if i % 5 == 4 or i == len(jobs) - 1:
                pl.DataFrame(rows).write_parquet(out)
                with open(fx.SFW / f"stage_a_{group}{tag}_info.jsonl", "w") as fh:
                    fh.writelines(json.dumps(x) + "\n" for x in infos)
    if rows:
        pl.DataFrame(rows).write_parquet(out)
        with open(fx.SFW / f"stage_a_{group}{tag}_info.jsonl", "w") as fh:
            fh.writelines(json.dumps(x) + "\n" for x in infos)


SPREADS = ["0", "1-24", "25-99", "100-299", "300-999", ">=1000", "all"]


def setname(label: str) -> str:
    """rows of the summary table: samples pooled into comparable sets"""
    import re
    if label.startswith("interval group"):
        return "26 interval-group people (design)"
    if label.startswith("1000G test"):
        return "52 1000 Genomes test people"
    if label.startswith("platform "):
        return label
    m = re.match(r"HG00[25] (.*)", label)
    rest = m.group(1) if m else label
    rest = re.sub(r"errors err_hp110", "errors err_hp110 (HG005 only)", rest)
    return rest + " (HG002+HG005)" if not rest.startswith("W2") else "HG002 " + rest


def table():
    parts = [pl.read_parquet(fx.SFW / f"stage_a_{g}{t}.parquet") for g in ("design", "held") for t in ("", "_v2", "_v3")
             if (fx.SFW / f"stage_a_{g}{t}.parquet").exists()]
    d = pl.concat(parts, how="diagonal_relaxed").unique(["sample", "variant", "spread"], keep="first")
    d.write_csv(FIG / "signal_fixes_stage_a.tsv", separator="\t", float_precision=4)
    base = d.filter(pl.col("variant") == "shipped").select("sample", "spread", shipped=pl.col("improvement"))
    d = d.join(base, on=["sample", "spread"]).with_columns(change=pl.col("improvement") - pl.col("shipped"),
                                                           set=pl.col("sample").map_elements(setname, pl.Utf8))
    s = (d.group_by("set", "group", "variant", "spread")
         .agg(n_samples=pl.len(), improvement=pl.col("improvement").mean(), change=pl.col("change").mean(),
              worst_change=pl.col("change").min())
         .sort("set", "variant", pl.col("spread").replace_strict(SPREADS, list(range(7)))))
    s.write_csv(FIG / "signal_fixes_stage_a_summary.tsv", separator="\t", float_precision=4)
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["design", "held", "list", "table"])
    ap.add_argument("--fix3", default="gpl")
    ap.add_argument("--iters", type=int, default=3)
    ap.add_argument("--procs", type=int, default=5)
    ap.add_argument("--only")
    ap.add_argument("--round", choices=["1", "2", "3", "both"], default="1",
                    help="1: first variant list; 2: second-round variants only (own file, _v2); both: all, main file")
    ap.add_argument("--kinds", help="comma-separated sample kinds to run now (the rest later; resumable)")
    x = ap.parse_args()
    if x.what == "table":
        table()
        return
    if x.what == "list":
        for s in samples():
            print(s["group"], s["kind"], s["label"], s["hist_src"])
        return
    v = {"1": VARIANTS, "2": VARIANTS_V2, "3": VARIANTS_V3, "both": VARIANTS + VARIANTS_V2}[x.round]
    run(x.what, x.fix3, x.iters, x.procs, x.only, x.kinds, v, {"2": "_v2", "3": "_v3"}.get(x.round, ""))


if __name__ == "__main__":
    main()

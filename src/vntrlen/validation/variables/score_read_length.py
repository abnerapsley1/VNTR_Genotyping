"""Variable decomposition, section 4 (read length): score vntrlen, danbing-tk and GangSTR on every copy
(read_length.py, read_length_tools.py) exactly as the depth test and figure 2 (score_robustness.py
machinery, group_metrics.py: bp spread groups, estimates rounded to whole units and floored at 0,
improvement over guessing the long-read panel average), plus vntrlen's 90% interval coverage, PASS
share, the depth check's hold rate, the mismatch warning (sample_unlike_training), and a split by the
repeat's own GC (motif consensus GC, loci cov_consensus_gc).

People sets: '20' = danbing-tk's fixed 20 (run_depth_tools.danbing_people), '52' = all test people with
every condition done (danbing-tk stays on its 20).

    python score_read_length.py          (vntr_analysis environment)
-> src/VNTR_Benchmark/figures/variables_read_length_by_group.tsv   per people set x condition x tool x spread
   src/VNTR_Benchmark/figures/variables_read_length_by_gc.tsv      the same per repeat GC band (all spreads)
   src/VNTR_Benchmark/figures/variables_read_length_checks.tsv     per person x condition: measured read
        length, depth, fragment size, GC ratio, flags, mismatch score, depth-check setting
   src/VNTR_Benchmark/figures/variables_read_length_agreement.tsv  control check: how often two copies'
        calls agree (orig vs rl150 etc.)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark" / "robustness"))
import score_robustness as sr  # noqa: E402
from run_depth_tools import danbing_people, test_people  # noqa: E402

gm, dl = sr.gm, sr.dl
WORK = HERE.parent / "work" / "variables" / "read_length"
FIG = ROOT / "src" / "VNTR_Benchmark" / "figures"
LEVELS = [126, 100, 75]
CONDS = ["orig", "rl150"] + [f"rl{L}" for L in LEVELS] + [f"rl150_d{L}" for L in LEVELS]
GC_BINS = [(0.0, 0.35, "<35%"), (0.35, 0.5, "35-50%"), (0.5, 0.65, "50-65%"), (0.65, 1.01, ">=65%")]


def done_people(conds=CONDS) -> list[str]:
    return [p for p in test_people() if all((WORK / "vntrlen" / c / f"{p}.tsv").exists() for c in conds)
            and all((WORK / "gangstr" / c / f"{p}.tsv").exists() for c in conds)]


def vntrlen_full_calls(files: dict[str, Path]) -> pl.DataFrame:
    parts = []
    for sid, f in files.items():
        d = pl.read_csv(f, separator="\t", columns=["locus_id", "est_units", "ci90_lo_units", "ci90_hi_units",
                                                    "tier", "flags", "held_at_usual"],
                        schema_overrides={"tier": pl.Utf8, "flags": pl.Utf8}, null_values=[""],
                        infer_schema_length=0)
        na = pl.col("tier") == "NA"
        parts.append(d.select("locus_id", sample_id=pl.lit(sid),
                              vntrlen=pl.when(na).then(None).otherwise(pl.col("est_units")).cast(pl.Float64),
                              vn_lo=pl.col("ci90_lo_units").cast(pl.Float64, strict=False),
                              vn_hi=pl.col("ci90_hi_units").cast(pl.Float64, strict=False),
                              vn_tier=pl.col("tier"),
                              vn_held=pl.col("held_at_usual").cast(pl.Utf8).is_in(["true", "True", "1"])))
    return pl.concat(parts)


def danbing_for(cond: str, people: list[str]) -> pl.DataFrame | None:
    dp = [p for p in people if p in set(danbing_people())]
    if not dp:
        return None
    if cond in ("orig", "rl150"):          # alignment-free: the original full run is the no-change control
        return dl.predict_matrix(None, set(dp))
    f = {p: WORK / "danbing" / cond / f"{p}.tr.kmers" for p in dp if (WORK / "danbing" / cond / f"{p}.done").exists()}
    return sr.danbing_calls(f) if f else None


def gc_bin() -> pl.DataFrame:
    l = pl.read_parquet(sr.LOCI, columns=["locus_id", "cov_consensus_gc"])
    e = pl.lit(None, dtype=pl.Utf8)
    for lo, hi, lab in GC_BINS[::-1]:
        e = pl.when((pl.col("cov_consensus_gc") >= lo) & (pl.col("cov_consensus_gc") < hi)).then(pl.lit(lab)).otherwise(e)
    return l.select("locus_id", gc_band=e)


def vntrlen_extras(d: pl.DataFrame) -> pl.DataFrame:
    """vntrlen own calls: 90% coverage / width, PASS share, held share per spread (+ all)."""
    v = d.filter(pl.col("vntrlen").is_finite())
    cov = gm.score(v, "vntrlen", lo="vn_lo", hi="vn_hi").select("spread", "coverage90", "ci90_width")
    ex = (v.group_by("spread").agg(pass_share=(pl.col("vn_tier") == "PASS").mean(), held_share=pl.col("vn_held").mean())
          .vstack(v.select(spread=pl.lit("all"), pass_share=(pl.col("vn_tier") == "PASS").mean(),
                           held_share=pl.col("vn_held").mean())))
    return cov.join(ex, on="spread", how="left").with_columns(tool=pl.lit("vntrlen"), scope=pl.lit("own"))


def run_info_rows(people: list[str]) -> list[dict]:
    rows = []
    for c in CONDS:
        for p in people:
            f = WORK / "vntrlen" / c / f"{p}.run_info.json"
            if not f.exists():
                continue
            sc = json.loads(f.read_text())["sample_conditions"][p]
            pr, selfc = sc["profile"], sc.get("self_calibration")
            dc = sc.get("depth_check")
            rows.append(dict(condition=c, sample_id=p, read_length=pr.get("read_length"), depth=pr.get("depth"),
                             insert_median=pr.get("insert_median"), gc_ratio=pr.get("gc_ratio"),
                             mapq0_frac=pr.get("mapq0_frac"), instrument=pr.get("instrument"),
                             aligner=pr.get("aligner"), flags=";".join(sc.get("flags") or []),
                             mismatch_score=selfc.get("score") if isinstance(selfc, dict) else None,
                             mismatch_warn_score=selfc.get("warn_score") if isinstance(selfc, dict) else None,
                             sample_unlike_training="sample_unlike_training" in (sc.get("flags") or []),
                             depth_check_tuned_depth=dc.get("tuned_depth") if isinstance(dc, dict) else None))
    return rows


def agreement(people: list[str]) -> pl.DataFrame:
    """Control check: rounded-estimate agreement between copies of the same person (vntrlen and GangSTR)."""
    pairs = [("orig", "rl150"), ("rl150", "rl126"), ("rl150", "rl100"), ("rl150", "rl75"),
             ("rl150", "rl150_d126"), ("rl150", "rl150_d100"), ("rl150", "rl150_d75")]
    out = []
    cache = {}

    def v(c):
        if c not in cache:
            cache[c] = vntrlen_full_calls({p: WORK / "vntrlen" / c / f"{p}.tsv" for p in people}).select(
                "sample_id", "locus_id", "vntrlen")
        return cache[c]
    # the package's own full-depth test calls (research features + package models) and the original GangSTR runs
    ref_v = sr.vntrlen_full(people)
    ref_g = sr.gangstr_calls({p: sr.GSO / f"{p}.tsv" for p in people})
    for a, b in [("package_test_calls", "orig"), ("package_test_calls", "rl150")] + pairs:
        x = ref_v if a == "package_test_calls" else v(a)
        j = x.join(v(b), on=["sample_id", "locus_id"], suffix="_b").filter(
            pl.col("vntrlen").is_finite() & pl.col("vntrlen_b").is_finite())
        dd = (pl.col("vntrlen").round().clip(lower_bound=0) - pl.col("vntrlen_b").round().clip(lower_bound=0)).abs()
        out.append(j.select(tool=pl.lit("vntrlen"), a=pl.lit(a), b=pl.lit(b), n=pl.len(), same_rounded=(dd == 0).mean(),
                            within_1=(dd <= 1).mean(), mean_abs_diff_units=dd.mean()))
    gcache = {}

    def g(c):
        if c not in gcache:
            gcache[c] = sr.gangstr_calls({p: WORK / "gangstr" / c / f"{p}.tsv" for p in people})
        return gcache[c]
    for a, b in [("original_gangstr", "orig"), ("original_gangstr", "rl150")] + pairs:
        x = ref_g if a == "original_gangstr" else g(a)
        j = x.join(g(b), on=["sample_id", "locus_id"], suffix="_b").filter(
            pl.col("gangstr_bp").is_finite() & pl.col("gangstr_bp_b").is_finite())
        dd = (pl.col("gangstr_bp") - pl.col("gangstr_bp_b")).abs()
        out.append(j.select(tool=pl.lit("gangstr"), a=pl.lit(a), b=pl.lit(b), n=pl.len(), same_rounded=(dd == 0).mean(),
                            within_1=pl.lit(None, dtype=pl.Float64), mean_abs_diff_units=pl.lit(None, dtype=pl.Float64),
                            mean_abs_diff_bp=dd.mean()))
    return pl.concat(out, how="diagonal_relaxed")


def main() -> None:
    allp = done_people()
    sets = {"20": [p for p in danbing_people() if p in allp]}
    if len(allp) > len(sets["20"]):
        sets["52"] = allp
    gcb = gc_bin()
    res, resgc = [], []
    for name, people in sets.items():
        print(f"people set {name}: {len(people)} people", flush=True)
        for c in CONDS:
            vn = vntrlen_full_calls({p: WORK / "vntrlen" / c / f"{p}.tsv" for p in people})
            db = danbing_for(c, people)
            gs = sr.gangstr_calls({p: WORK / "gangstr" / c / f"{p}.tsv" for p in people})
            d = sr.assemble(vn.select("sample_id", "locus_id", "vntrlen"), db, gs, set(people)).join(
                vn.drop("vntrlen"), on=["sample_id", "locus_id"], how="left")
            r = sr.score_condition(d.drop("vn_lo", "vn_hi", "vn_tier", "vn_held"), "read_length", c)
            r = r.join(vntrlen_extras(d), on=["tool", "scope", "spread"], how="left")
            res.append(r.with_columns(people_set=pl.lit(name)))
            # by the repeat's own GC (each tool's own calls, all spreads pooled)
            d = d.join(gcb, on="locus_id", how="left")
            for band in [b[2] for b in GC_BINS]:
                sub = d.filter(pl.col("gc_band") == band)
                for t in [t for t in sr.TOOLS if t in sub.columns]:
                    s = gm.score(sub.filter(pl.col(t).is_finite()), t).filter(pl.col("spread") == "all")
                    resgc.append(s.with_columns(people_set=pl.lit(name), condition=pl.lit(c), tool=pl.lit(t),
                                                gc_band=pl.lit(band)))
            print(f"  {c:11s} " + "  ".join(
                f"{t}={x['improvement']:.3f}" for t in sr.TOOLS
                for x in r.filter((pl.col("tool") == t) & (pl.col("scope") == "own") & (pl.col("spread") == "all"))
                .iter_rows(named=True)), flush=True)
    FIG.mkdir(parents=True, exist_ok=True)
    out = pl.concat(res, how="diagonal_relaxed")
    out.select("people_set", pl.exclude("people_set")).write_csv(FIG / "variables_read_length_by_group.tsv",
                                                                 separator="\t", float_precision=4)
    g = pl.concat(resgc, how="diagonal_relaxed")
    g.select("people_set", "condition", "tool", "gc_band", pl.exclude("people_set", "condition", "tool", "gc_band",
                                                                      "spread")).write_csv(
        FIG / "variables_read_length_by_gc.tsv", separator="\t", float_precision=4)
    pl.DataFrame(run_info_rows(allp)).write_csv(FIG / "variables_read_length_checks.tsv", separator="\t",
                                                float_precision=4)
    agreement(sets["20"]).write_csv(FIG / "variables_read_length_agreement.tsv", separator="\t", float_precision=4)
    print("-> " + ", ".join(str(FIG / f"variables_read_length_{x}.tsv") for x in ("by_group", "by_gc", "checks", "agreement")))


if __name__ == "__main__":
    main()

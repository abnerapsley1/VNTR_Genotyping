"""Score vntrlen, danbing-tk (bias-corrected, per-repeat line) and GangSTR under each validation
condition, with the paper metrics (group_metrics.py: bp spread groups, estimates rounded to whole
units, improvement over guessing the training people's average).

Per condition:
  scope own     each tool on all of its calls with long-read truth; call_rate = share of the
                condition's truth calls (people x repeats vntrlen was scored on) the tool called
  scope common  the calls every applicable tool made in that condition (like-for-like)
A tool that does not apply to a condition (danbing-tk is alignment-free, GangSTR has no training
step) has no rows there; 'common' then uses the tools that apply.

Conversions as compare_by_group.py / compare_tools.py: GangSTR combined bp = 2 x reference span +
(a1 + a2 - 2 x ref copies) x period (haploid calls: one allele); bp -> units with the repeat's
bp_per_unit from the shipped bundle.

    python score_robustness.py        -> src/VNTR_Benchmark/figures/robustness_by_group.tsv
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ROOT = BENCH.parents[1]
sys.path.insert(0, str(BENCH))
sys.path.insert(0, str(ROOT / "src" / "vntrlen" / "validation"))
sys.path.insert(0, str(ROOT / "src" / "vntrlen"))
import group_metrics as gm  # noqa: E402
import danbing_lengths as dl  # noqa: E402

W = BENCH / "work" / "robustness"
V = ROOT / "src" / "vntrlen" / "validation" / "work"
BUNDLE = ROOT / "data" / "vntrlen_bundle"
LOCI = BUNDLE / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
GT = ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work" / "ground_truth" / "gt_long.parquet"
OUT = BENCH / "figures" / "robustness_by_group.tsv"
TOOLS = ["vntrlen", "danbing", "gangstr"]


def loci() -> pl.DataFrame:
    l = pl.read_parquet(LOCI, columns=["locus_id", "bp_per_unit", "cov_mean_combined_units"])
    return gm.add_spread(l.rename({"cov_mean_combined_units": "baseline"}))


def truth(people: set[str]) -> pl.DataFrame:
    """Long-read combined length (both haplotypes called). Person -> vamos column from the sample
    manifest (as the research pipeline); people outside it (HG002, HG005, HG00514) by name, as
    score_platform.py."""
    fdl = dl.fdl
    smap = {s["sample_id"]: fdl._clean_vamos_col(s["vamos_column"]) for s in fdl.load_samples(fdl.load_config(None))}
    names = pl.DataFrame({"sample_id": [p for p in people if p in smap],
                          "vamos_sample": [smap[p] for p in people if p in smap]},
                         schema={"sample_id": pl.Utf8, "vamos_sample": pl.Utf8})
    g = pl.scan_parquet(GT).filter(pl.col("n_haps_called") == 2)
    a = g.join(names.lazy(), on="vamos_sample").select("sample_id", "locus_id", "combined_units")
    rest = [p for p in people if p not in smap]
    b = (g.with_columns(sample_id=pl.col("vamos_sample").str.split("__").list.get(1)
                        .str.replace(r"_(mat|pat|h1|h2)$", ""))
         .filter(pl.col("sample_id").is_in(rest)).select("sample_id", "locus_id", "combined_units"))
    return (pl.concat([a, b]).select("sample_id", "locus_id", truth=pl.col("combined_units").cast(pl.Float64))
            .collect().unique(["sample_id", "locus_id"]))


def vntrlen_calls(files: dict[str, Path]) -> pl.DataFrame:
    """files: sample_id -> vntrlen genotypes tsv (NA tier = no call)."""
    parts = []
    for sid, f in files.items():
        d = pl.read_csv(f, separator="\t", columns=["locus_id", "est_units", "tier"],
                        schema_overrides={"tier": pl.Utf8}, null_values=[""])
        parts.append(d.select("locus_id", sample_id=pl.lit(sid),
                              vntrlen=pl.when(pl.col("tier") == "NA").then(None).otherwise(pl.col("est_units"))
                              .cast(pl.Float64)))
    return pl.concat(parts)


_IDX = None


def gangstr_calls(files: dict[str, Path]) -> pl.DataFrame:
    global _IDX
    if _IDX is None:
        _IDX = pl.read_csv(BENCH / "work" / "gangstr" / "regions_index.tsv", separator="\t").select(
            "locus_id", span=pl.col("end") - pl.col("start") + 1)
    parts = []
    for sid, f in files.items():
        g = pl.read_csv(f, separator="\t", infer_schema_length=0).filter(pl.col("a1_copies") != ".")
        g = g.with_columns(pl.col("a1_copies", "a2_copies", "period", "ref_copies").cast(pl.Float64, strict=False))
        allele = lambda c: pl.col("span") + (pl.col(c) - pl.col("ref_copies")) * pl.col("period")  # noqa: E731
        g = g.join(_IDX, on="locus_id").with_columns(
            gangstr_bp=allele("a1_copies") + pl.when(pl.col("a2_copies").is_not_null()).then(allele("a2_copies"))
            .otherwise(0))
        parts.append(g.select("locus_id", "gangstr_bp", sample_id=pl.lit(sid)))
    return pl.concat(parts)


def danbing_calls(files: dict[str, Path], train_people=None) -> pl.DataFrame:
    """files: sample_id -> <prefix>.tr.kmers; depth from <prefix>.depth.json (depth_mean)."""
    parts = []
    for sid, f in files.items():
        dep = json.loads(Path(str(f).replace(".tr.kmers", ".depth.json")).read_text())["depth_mean"]
        parts.append(dl.predict(f, dep, train_people).with_columns(sample_id=pl.lit(sid)))
    return pl.concat(parts)


def assemble(vn: pl.DataFrame | None, db: pl.DataFrame | None, gs: pl.DataFrame | None,
             people: set[str]) -> pl.DataFrame:
    """One row per person x repeat with truth; tool columns in repeat units (null = no call;
    a tool that does not apply is absent)."""
    L = loci()
    d = truth(people).join(L, on="locus_id", how="inner")
    if vn is not None:
        d = d.join(vn, on=["sample_id", "locus_id"], how="left")
    if db is not None:
        d = d.join(db, on=["sample_id", "locus_id"], how="left").with_columns(
            danbing=pl.col("danbing_bp") / pl.col("bp_per_unit")).drop("danbing_bp")
    if gs is not None:
        d = d.join(gs, on=["sample_id", "locus_id"], how="left").with_columns(
            gangstr=pl.col("gangstr_bp") / pl.col("bp_per_unit")).drop("gangstr_bp")
    return d


def score_condition(d: pl.DataFrame, section: str, condition: str, scope_universe: str = "vntrlen") -> pl.DataFrame:
    """scope_universe: calls that define the denominator of call_rate (vntrlen's scored people x repeats)."""
    tools = [t for t in TOOLS if t in d.columns]
    if scope_universe in d.columns:      # the people x repeats vntrlen was scored on (it calls every repeat)
        d = d.filter(pl.col("sample_id").is_in(d.filter(pl.col(scope_universe).is_not_null())["sample_id"].unique().implode()))
    out = []
    for t in tools:
        fin = pl.col(t).is_finite().fill_null(False)
        # call_rate over the people this tool was run on in this condition (danbing-tk: a subset at thinned depths)
        dt = d.filter(pl.col("sample_id").is_in(d.filter(fin)["sample_id"].unique().implode()))
        own = gm.score(dt.filter(fin), t, pooled=True)
        rate = (dt.group_by("spread").agg(call_rate=fin.mean())
                .vstack(dt.select(spread=pl.lit("all"), call_rate=fin.mean())))
        out.append(own.join(rate, on="spread", how="left").with_columns(scope=pl.lit("own"), tool=pl.lit(t),
                                                                        n_people=pl.lit(dt["sample_id"].n_unique())))
    common = d.filter(pl.all_horizontal([pl.col(t).is_finite().fill_null(False) for t in tools]))
    for t in tools:
        out.append(gm.score(common, t, pooled=True).with_columns(scope=pl.lit("common"), tool=pl.lit(t),
                                                                  n_people=pl.lit(common["sample_id"].n_unique())))
    return (pl.concat(out, how="diagonal_relaxed")
            .with_columns(section=pl.lit(section), condition=pl.lit(condition))
            .select("section", "condition", "scope", "tool", "spread", pl.exclude("section", "condition", "scope", "tool", "spread")))


# ------------------------------------------------------------------ conditions
GSO = BENCH / "work" / "gangstr" / "calls"          # original full-depth GangSTR runs
DEPTHS = ["full", "20", "15", "10", "5"]
ALIGNERS = ["bwa-mem2", "bwa-mem2-primary", "minimap2"]
PANEL = [("212", ["n212_auto"]), ("100", ["n100_d1_auto"]), ("50", [f"n50_d{i}_auto" for i in (1, 2, 3)]),
         ("20", [f"n20_d{i}_always" for i in (1, 2, 3)])]


def _existing(m: dict[str, Path]) -> dict[str, Path]:
    return {k: v for k, v in m.items() if v.exists()}


def _danbing_done(prefix_by_person: dict[str, Path]) -> dict[str, Path]:
    return {k: Path(f"{v}.tr.kmers") for k, v in prefix_by_person.items() if Path(f"{v}.done").exists()}


def _test_people() -> list[str]:
    return sorted(p.stem for p in (V / "depth" / "20").glob("*.tsv"))


def vntrlen_full(people) -> pl.DataFrame:
    """Full depth: the shipped bundle's own test scoring (package models on the research pipeline's
    full-depth features; score.py 'reference'; the calls in the tool comparison)."""
    c = pl.read_parquet(ROOT / "data" / "vntrlen_bundle" / "test_predictions_package.parquet",
                        columns=["sample_id", "locus_id", "est_units", "tier"])
    return c.filter(pl.col("sample_id").is_in(list(people))).select(
        "locus_id", "sample_id", vntrlen=pl.when(pl.col("tier") == "NA").then(None).otherwise(pl.col("est_units"))
        .cast(pl.Float64))


def depth_section():
    people = _test_people()
    # danbing-tk was rerun at the thinned depths on a fixed random 20 of the 52 (run_depth_tools.danbing_people);
    # at full depth it is restricted to the same 20 so that every depth's shared calls are the same people
    from run_depth_tools import danbing_people
    db_full = dl.predict_matrix(None, set(danbing_people()))
    for d in DEPTHS:
        vn = vntrlen_full(people) if d == "full" else vntrlen_calls(_existing({s: V / "depth" / d / f"{s}.tsv" for s in people}))
        gdir = GSO if d == "full" else W / "gangstr" / "depth" / d
        gs = _existing({s: gdir / f"{s}.tsv" for s in people})
        if d == "full":
            db = db_full
        else:
            f = _danbing_done({s: W / "danbing" / "depth" / d / s for s in people})
            db = danbing_calls(f) if f else None
        yield d, vn, db, (gangstr_calls(gs) if gs else None), set(people)


def platform_section():
    from run_platform import DATASETS
    for did, (person, *_rest) in DATASETS.items():
        f = V / "platform" / f"{did}.tsv"
        if not f.exists():
            continue
        gs = _existing({person: W / "gangstr" / "platform" / did / f"{person}.tsv"})
        db = _danbing_done({person: W / "danbing" / "platform" / did / person})
        yield (did, vntrlen_calls({person: f}), danbing_calls(db) if db else None,
               gangstr_calls(gs) if gs else None, {person})


def singleend_section():
    s = "HG00099"
    gs = _existing({s: W / "gangstr" / "singleend" / f"{s}.tsv"})
    yield "single-end", vntrlen_calls({s: V / "singleend" / f"{s}.tsv"}), None, gangstr_calls(gs) if gs else None, {s}


def aligner_section():
    people = ["HG00099", "HG02011"]
    yield ("bwa-mem (original)", vntrlen_full(people), None,
           gangstr_calls({s: GSO / f"{s}.tsv" for s in people}), set(people))
    for al in ALIGNERS:
        vn = _existing({s: V / "aligners" / al / f"{s}.tsv" for s in people})
        gs = _existing({s: W / "gangstr" / "aligners" / al / f"{s}.tsv" for s in people})
        if vn:
            yield al, vntrlen_calls(vn), None, gangstr_calls(gs) if gs else None, set(vn)
    vn = _existing({"HG00099": V / "realign" / "realigned" / "HG00099.tsv"})
    gs = _existing({"HG00099": W / "gangstr" / "aligners" / "realigned" / "HG00099.tsv"})
    if vn:
        yield "vntrlen --realign", vntrlen_calls(vn), None, gangstr_calls(gs) if gs else None, set(vn)


def panel_section():
    """danbing-tk's per-repeat line refitted on the same training panels vntrlen build used (Test 5);
    vntrlen = the models built from that panel; repeats: the Test 5 test repeats."""
    B = V / "build_test" / "builds"
    people = set(_test_people())

    def vcalls(f):
        c = pl.read_parquet(f)
        return c.select("locus_id", "sample_id", vntrlen=pl.when(pl.col("tier") == "NA").then(None)
                        .otherwise(pl.col("est_units")).cast(pl.Float64))
    # shipped models (trained on all training people) vs danbing-tk's line fitted on all training people
    vn = vcalls(V / "build_test" / "calls_shipped_catalogue.parquet")
    db = dl.predict_matrix(None, people).filter(pl.col("locus_id").is_in(vn["locus_id"].unique().implode()))
    yield "shipped catalogue", vn, db, None, people
    # no panel at all: danbing-tk has nothing to fit -> n/a
    yield "new-repeat model", vcalls(V / "build_test" / "calls_new_repeat_model.parquet"), None, None, people
    for size, builds in PANEL:
        for b in builds:
            if not (B / b / "test_calls.parquet").exists():
                continue
            c = pl.read_parquet(B / b / "test_calls.parquet")
            vn = c.select("locus_id", "sample_id", vntrlen=pl.when(pl.col("tier") == "NA").then(None)
                          .otherwise(pl.col("est_units")).cast(pl.Float64))
            panel = tuple(sorted((B / b / "people.txt").read_text().split()))
            db = dl.predict_matrix(panel, people).filter(pl.col("locus_id").is_in(c["locus_id"].unique().implode()))
            yield f"{size} people ({b.split('_')[1] if size in ('50', '20') else 'd1'})", vn, db, None, people


SECTIONS = {"depth": depth_section, "platform": platform_section, "singleend": singleend_section,
            "aligners": aligner_section, "panel": panel_section}


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("sections", nargs="*", default=list(SECTIONS))
    a = ap.parse_args()
    old = pl.read_csv(OUT, separator="\t") if OUT.exists() else None
    res = []
    for sec in a.sections:
        for cond, vn, db, gs, people in SECTIONS[sec]():
            d = assemble(vn, db, gs, people)
            if sec == "panel":
                d = d.filter(pl.col("locus_id").is_in(vn["locus_id"].unique().implode()))
            r = score_condition(d, sec, cond)
            res.append(r)
            print(f"{sec:9s} {cond:22s} " + "  ".join(
                f"{t}={x['improvement']:.2f}" for t in TOOLS
                for x in r.filter((pl.col("tool") == t) & (pl.col("scope") == "common") & (pl.col("spread") == "all"))
                .iter_rows(named=True)), flush=True)
    out = pl.concat(res, how="diagonal_relaxed")
    if old is not None:
        out = pl.concat([old.filter(~pl.col("section").is_in(a.sections)), out], how="diagonal_relaxed")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.write_csv(OUT, separator="\t", float_precision=4)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()

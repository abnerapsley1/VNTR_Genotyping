"""Test 5: user-built models (`vntrlen build`) — how accurate, how many people, honest self-report?

Runs the package's real build code (vntrlen.build.run) on the 3,009 held-out test repeats, with
build panels drawn from the 212 training people (families kept together) at 20, 50, 100 and 212
people, then genotypes the 52 test people with each built model set and scores them against
long-read truth.  Compared with the new-repeat model and the shipped models on the same repeats.

Feature extraction is replaced by the research feature tables (same values as the package's
extraction: package parity check), so no read files are re-read.  Everything is kept in an
isolated VNTRLEN_HOME under validation/work/build_test, so the user's own model store is untouched.

    python src/vntrlen/validation/run_build_test.py [--no-alleles] [--only NAME ...]
-> validation/work/build_test/{scores.tsv, by_spread.tsv, builds/<name>/...}
"""
from __future__ import annotations

import argparse
import json
import os
import random
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
RESEARCH = PKG.parent / "VNTR_AbsoluteGenotyping"
ROOT = PKG.parents[1]
NO_ALLELES = "--no-alleles" in sys.argv     # truth with total length only (no allele1/allele2 columns)
OUT = HERE / "work" / ("build_test_noalleles" if NO_ALLELES else "build_test")
os.environ["VNTRLEN_HOME"] = str(OUT / "home")          # isolated model store
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(RESEARCH))

from vntrlen import (annotate, bed as bedmod, build, checks, conditions, extract, genotype,  # noqa: E402
                     newrepeat, paths, samples as smod, store)
from pipeline.model.assemble import _clean_vamos_col  # noqa: E402
from pipeline.paths import load_config  # noqa: E402
from pipeline.run.manifest import load_samples  # noqa: E402

sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark"))
import group_metrics as gm  # noqa: E402

W = RESEARCH / "work"
SHIPPED_LOCI = ROOT / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
SHIPPED = ROOT / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1"
FASTA = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
SPREAD_LABELS = None   # groups come from group_metrics (bp spread), set in score()

# (name, panel size, draw, retrain)
PLAN = ([(f"n20_d{d}_{r}", 20, d, r) for d in (1, 2, 3) for r in ("never", "always")]
        + [(f"n50_d{d}_{r}", 50, d, r) for d in (1, 2, 3) for r in ("auto", "never")]
        + [(f"n100_d1_{r}", 100, 1, r) for r in ("auto", "never")]
        + [(f"n212_{r}", 212, 1, r) for r in ("auto", "never")])


# ---------------------------------------------------------------- inputs
def setup_home() -> None:
    d = paths.models_dir() / "52ec291b8f70"
    d.mkdir(parents=True, exist_ok=True)
    link = d / "shipped_GRCh38_v1"
    if not link.exists():
        link.symlink_to(SHIPPED)


def test_repeats() -> pl.DataFrame:
    ids = pl.read_parquet(W / "model" / "locus_split.parquet").filter(pl.col("fold") == "test")["locus_id"]
    bed = pl.read_csv(SHIPPED / "default_repeats_GRCh38.bed", separator="\t", has_header=False,
                      new_columns=["chrom", "start", "end", "period", "motifs", "locus_id"])
    return bed.filter(pl.col("locus_id").is_in(ids.implode()) & ~pl.col("chrom").is_in(["chrX", "chrY"]))


def truth_all() -> pl.DataFrame:
    cfg = load_config(None)
    smap = {s["sample_id"]: _clean_vamos_col(s["vamos_column"]) for s in load_samples(cfg) if s.get("vamos_column")}
    g = (pl.read_parquet(W / "ground_truth" / "gt_long.parquet",
                         columns=["locus_id", "vamos_sample", "combined_units", "a1_units", "a2_units", "n_haps_called"])
         .filter(pl.col("n_haps_called") == 2)
         .join(pl.DataFrame({"sample_id": list(smap), "vamos_sample": list(smap.values())}), on="vamos_sample"))
    return g.select("sample_id", "locus_id", "combined_units", "a1_units", "a2_units")


def load_features(people: list[str], ids: set[str]) -> dict[str, pl.DataFrame]:
    out = {}
    for sid in people:
        f = pl.read_parquet(W / "features" / f"{sid}.parquet").filter(pl.col("locus_id").is_in(list(ids)))
        nuis = json.loads((W / "features" / f"{sid}.nuisance.json").read_text())
        for k, v in nuis.items():
            if k not in ("sample_id", "gc_depth_curve", "insert_hist"):
                f = f.with_columns(pl.lit(v, dtype=pl.Float64).alias(f"nuis_{k}"))
        out[sid] = f.with_columns(sample_id=pl.lit(sid))
    return out


def draw(train: pl.DataFrame, n: int, seed: int) -> list[str]:
    """Whole families, shuffled, until n people (the last family may overshoot by its size - 1)."""
    if n >= train.height:
        return train["sample_id"].to_list()
    fams = train.group_by("family_id").agg(pl.col("sample_id")).sort("family_id").to_dicts()
    random.Random(seed).shuffle(fams)
    out = []
    for f in fams:
        if len(out) >= n:
            break
        out += f["sample_id"]
    return out


# ---------------------------------------------------------------- build with the research features
def patch_build(feats: dict[str, pl.DataFrame]) -> None:
    nuis = {s: json.loads((W / "features" / f"{s}.nuisance.json").read_text()) for s in feats}
    checks.check_short_reads = lambda smp, fasta: True
    checks.check_alignment_reference = lambda aln, fasta: None
    # like the real extractor: only the repeats being built (after repeats with too few people are dropped)
    extract.extract_sample = lambda sid, aln, fasta, targets, paired, work, workers=8, **kw: feats[sid].filter(
        pl.col("locus_id").is_in([t["locus_id"] for t in targets]))
    extract.sample_nuisance = lambda sid, aln, targets, work: nuis[sid]
    conditions.aligner = lambda aln, fasta=None: "bwa-mem"


def run_build(name, people, fam, bed_path, truth, retrain) -> Path:
    bdir = OUT / "builds" / name
    shutil.rmtree(bdir, ignore_errors=True)
    shutil.rmtree(paths.models_dir() / "52ec291b8f70" / name, ignore_errors=True)
    bdir.mkdir(parents=True)
    tpath = bdir / "truth.tsv"
    (truth.filter(pl.col("sample_id").is_in(people))
     .select("sample_id", "locus_id", length=pl.col("combined_units"), unit=pl.lit("units"),
             **({} if NO_ALLELES else dict(allele1=pl.col("a1_units"), allele2=pl.col("a2_units"))))
     .write_csv(tpath, separator="\t"))
    (bdir / "people.txt").write_text("\n".join(people) + "\n")
    samples = [smod.Sample(sample_id=s, alignment=f"research:{s}", family_id=fam.get(s)) for s in people]
    return build.run(str(FASTA), str(bed_path), samples, str(tpath), bdir, name, retrain=retrain)


# ---------------------------------------------------------------- scoring
def score(df: pl.DataFrame, label: str, extra: dict) -> list[dict]:
    """Paper metrics (src/VNTR_Benchmark/group_metrics.py): bp spread groups, rounded estimates,
    baseline = the shipped panel's training-people average. Plus call rate and PASS figures."""
    loci = gm.add_spread(pl.read_parquet(SHIPPED_LOCI, columns=["locus_id", "cov_mean_combined_units", "bp_per_unit"])
                         .rename({"cov_mean_combined_units": "baseline"}))
    d = (df.drop("spread", strict=False).filter(pl.col("combined_units").is_not_null())
         .with_columns(truth=pl.col("combined_units").cast(pl.Float64)).join(loci, on="locus_id", how="left"))
    rows = []
    for grp, s in [("all", d)] + [(g, d.filter(pl.col("spread") == g)) for g in gm.LABELS]:
        called = s.filter(pl.col("est_units").is_finite())
        p = called.filter(pl.col("tier") == "PASS")
        pe = (p["est_units"].round().clip(lower_bound=0) - p["truth"]).abs()
        m = gm.metrics(called, "est_units", "truth", "baseline", "ci90_lo_units", "ci90_hi_units")
        rows.append(dict(model=label, spread=grp, **extra, n_truth=s.height, called=called.height / max(s.height, 1),
                         **m, pass_rate=p.height / max(called.height, 1),
                         pass_mean_abs_err=pe.mean() if p.height else None))
    return rows


def rescore() -> None:
    """Re-score saved calls with the current metrics, keeping each build's recorded details."""
    old = pl.read_csv(OUT / "scores.tsv", separator="\t").filter(pl.col("spread") == "all")
    keep = [c for c in ("n_people", "draw", "retrain", "retrained", "n_repeats_built", "build_s",
                        "self_mean_abs_err", "self_coverage90") if c in old.columns]
    results = []
    for r in old.iter_rows(named=True):
        f = OUT / f"calls_{r['model']}.parquet"
        f = f if f.exists() else OUT / "builds" / r["model"] / "test_calls.parquet"
        if not f.exists():
            print(f"  {r['model']}: no saved calls; dropped from the re-scored table")
            continue
        results += score(pl.read_parquet(f), r["model"], {k: r[k] for k in keep})
    pl.DataFrame(results, infer_schema_length=None).write_csv(OUT / "scores.tsv", separator="\t", float_precision=4)
    print(f"re-scored {old.height} models -> {OUT / 'scores.tsv'}")


def predict_set(ms: store.ModelSet, test: list[str], feats, truth, spread) -> pl.DataFrame:
    keep = set(ms.loci["locus_id"].to_list())
    parts = [genotype.predict_rows(feats[s].filter(pl.col("locus_id").is_in(list(keep))), ms, single_end=False)
             .with_columns(sample_id=pl.lit(s)) for s in test]
    return (pl.concat(parts, how="diagonal_relaxed").select("sample_id", "locus_id", "est_units", "ci90_lo_units",
                                                            "ci90_hi_units", "tier")
            .join(truth, on=["sample_id", "locus_id"], how="left").join(spread, on="locus_id", how="left"))


def predict_new(base: store.ModelSet, bed: pl.DataFrame, test, feats, truth, spread) -> pl.DataFrame:
    model = newrepeat.NewRepeatModel.from_model_set(base)
    nb = bedmod.fill_motifs(bedmod.read_bed(OUT / "test_repeats.bed"), FASTA)
    ncov = annotate.annotate(nb, base.dir / "trcompdb_annotation.parquet")
    parts = [genotype.predict_new_rows(feats[s], nb, ncov, model, base, False, []).with_columns(sample_id=pl.lit(s))
             for s in test]
    return (pl.concat(parts, how="diagonal_relaxed").select("sample_id", "locus_id", "est_units", "ci90_lo_units",
                                                            "ci90_hi_units", "tier")
            .join(truth, on=["sample_id", "locus_id"], how="left").join(spread, on="locus_id", how="left"))


def self_report(ms: store.ModelSet) -> dict:
    L = ms.loci.filter(pl.col("perf_n_people").is_not_null())
    w = L["perf_n_people"]
    return dict(self_mean_abs_err=float((L["perf_mean_abs_err_units"] * w).sum() / w.sum()),
                self_coverage90=float((L["perf_ci90_coverage"] * w).sum() / w.sum()))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", help="run only these build names")
    ap.add_argument("--no-alleles", action="store_true", help="truth without allele columns")
    ap.add_argument("--rescore", action="store_true", help="re-score saved calls only (no builds)")
    args = ap.parse_args()
    if args.rescore:
        rescore()
        return
    OUT.mkdir(parents=True, exist_ok=True)
    setup_home()
    bed = test_repeats()
    bed.write_csv(OUT / "test_repeats.bed", separator="\t", include_header=False)
    ids = set(bed["locus_id"].to_list())
    sp = pl.read_parquet(W / "model" / "sample_split.parquet")
    train = sp.filter(pl.col("fold") == "train")
    test = sp.filter(pl.col("fold") == "test")["sample_id"].to_list()
    fam = dict(zip(sp["sample_id"], sp["family_id"]))
    truth = truth_all().filter(pl.col("locus_id").is_in(list(ids)))
    truth_scores = truth.select("sample_id", "locus_id", "combined_units")
    base = store.ModelSet(paths.models_dir() / "52ec291b8f70" / "shipped_GRCh38_v1")
    spread = base.loci.select("locus_id").with_columns(spread=pl.lit(None, dtype=pl.Utf8))  # groups set in score()
    print(f"{bed.height:,} test repeats (autosomes); {train.height} training people; {len(test)} test people")
    t0 = time.time()
    feats = load_features(train["sample_id"].to_list() + test, ids)
    print(f"features loaded in {time.time() - t0:.0f}s")
    patch_build(feats)

    scores_path = OUT / "scores.tsv"
    done = pl.read_csv(scores_path, separator="\t") if scores_path.exists() else None
    results = [] if done is None else done.to_dicts()
    have = set() if done is None else set(done["model"].to_list())

    for label, fn in (("new_repeat_model", lambda: predict_new(base, bed, test, feats, truth_scores, spread)),
                      ("shipped_catalogue", lambda: predict_set(base, test, feats, truth_scores, spread))):
        if label not in have and not args.only:
            calls = fn()
            calls.write_parquet(OUT / f"calls_{label}.parquet")
            results += score(calls, label, dict(n_people=212, draw=None, retrain=None))
            pl.DataFrame(results).write_csv(scores_path, separator="\t", float_precision=4)

    for name, n, d, retrain in PLAN:
        if args.only and name not in args.only:
            continue
        if name in have and not args.only:
            continue
        people = draw(train, n, seed=1000 * n + d)
        t0 = time.time()
        msd = run_build(name, people, fam, OUT / "test_repeats.bed", truth, retrain)
        ms = store.ModelSet(msd)
        info = dict(n_people=len(people), draw=d, retrain=retrain,
                    retrained=bool(ms.manifest.get("retrained_correction")), n_repeats_built=ms.loci.height,
                    build_s=round(time.time() - t0), **self_report(ms))
        calls = predict_set(ms, test, feats, truth_scores, spread)
        calls.write_parquet(OUT / "builds" / name / "test_calls.parquet")
        results = [r for r in results if r["model"] != name] + score(calls, name, info)
        pl.DataFrame(results).write_csv(scores_path, separator="\t", float_precision=4)
        a = [r for r in results if r["model"] == name and r["spread"] == "all"][0]
        print(f"{name}: {len(people)} people, {info['n_repeats_built']} repeats, retrained={info['retrained']}: "
              f"test error {a['mean_abs_err']:.2f} (self-report {info['self_mean_abs_err']:.2f}), "
              f"coverage {a['coverage90']:.3f} (self {info['self_coverage90']:.3f}), PASS {a['pass_rate']:.2f}; "
              f"{info['build_s']}s", flush=True)
    print(f"wrote {scores_path}")


if __name__ == "__main__":
    main()

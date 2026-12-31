"""Phase 3 scoring (docs/variable_decomposition_plan.md, section 0 "Phase 3"): every vntrlen copy of one variable,
scored as the paper (group_metrics: per bp spread group, estimates rounded to whole units and floored at 0,
improvement over guessing the long-read panel average), plus:
  - agreement: share of repeats with the same whole-unit call as the base copy (and as the chance control);
  - signals: how vntrlen's per-repeat signals moved vs the base (median ratio and spread of the log ratio, by the
    person's own repeat length), each signal scaled by the run's own genome-wide median depth;
  - checks: what vntrlen measured on each copy (depth, read length, fragment length, GC ratio, flags, mismatch
    score, whether the mismatch warning fired).
Main numbers on autosomes; autosomes + chrX as a second scope.  chrY is never scored: vntrlen's chrY step changed
at commit 8b2ffaa (2026-12-31 02:08), while the first phase 3 runs were going.

    python score_phase3.py read_length          (vntr_analysis environment)
-> src/VNTR_Benchmark/figures/variables_<variable>_phase3_{by_group,agreement,signals,checks}.tsv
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
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark" / "robustness"))
import score_robustness as sr  # noqa: E402

gm = sr.gm
VARW = HERE.parent / "work" / "variables"
FIG = ROOT / "src" / "VNTR_Benchmark" / "figures"
AUTO = [f"chr{i}" for i in range(1, 23)]
PERSON = {"N2": "HG002", "N5": "HG005", "P2": "HG002", "P5": "HG005", "W2": "HG002", "ES2": "HG002",
          "EL2": "HG002", "ES5": "HG005", "EL5": "HG005"}
SIGNALS = {"depth_in": "array_depth_d20", "depth_beside": "flank_depth_d20_w1000", "reads_inside": "irr_count",
           "inside_anchored": "anchored_irr_count", "reads_partly": "partial_repeat_count",
           "pairs_crossing": "n_spanning", "clipped": "clip_left_count", "mapq0_share": "mapq0_frac"}
LEN_BANDS = [(0, 100, "<100 bp"), (100, 300, "100-299 bp"), (300, 1000, "300-999 bp"), (1000, 1e12, ">=1000 bp")]

# variable -> base tag per source, chance-control tag, and the comparisons (tag, base tag)
SPECS = {
    "read_length": {
        "base": {"N2": "rl150_f49", "N5": "rl150_f49", "W2": "rl250_f55"},
        "chance": {"N2": "rl150_f49_s2", "N5": "rl150_f49_s2", "W2": "rl250_f55_s2"},
        "pairs": {"N2": [("orig_f49", "rl150_f49"), ("rl150_f49_s2", "rl150_f49"),
                         ("rl126_eq", "rl150_f49"), ("rl100_eq", "rl150_f49"), ("rl75_eq", "rl150_f49"),
                         ("rl126_f49", "rl150_f49"), ("rl100_f49", "rl150_f49"), ("rl75_f49", "rl150_f49"),
                         ("rl126_f49", "rl150_f41"), ("rl100_f49", "rl150_f32"), ("rl75_f49", "rl150_f24"),
                         ("rl150_f41", "rl150_f49"), ("rl150_f32", "rl150_f49"), ("rl150_f24", "rl150_f49")],
                  "W2": [("orig_f55", "rl250_f55"), ("rl250_f55_s2", "rl250_f55"), ("rl150_eq", "rl250_f55")]},
    },
}
SPECS["read_length"]["pairs"]["N5"] = SPECS["read_length"]["pairs"]["N2"]


def copies(variable: str) -> dict[tuple[str, str], Path]:
    d = VARW / variable / "phase3" / "vntrlen"
    out = {}
    for f in sorted(d.glob("*.tsv")):
        if f.name == "run_log.tsv":
            continue
        src, tag = f.stem.split(".", 1)
        out[(src, tag)] = f
    return out


def calls(f: Path) -> pl.DataFrame:
    d = pl.read_csv(f, separator="\t", columns=["locus_id", "chrom", "est_units", "tier"],
                    schema_overrides={"tier": pl.Utf8, "chrom": pl.Utf8}, null_values=[""], infer_schema_length=0)
    return d.select("locus_id", "chrom", vntrlen=pl.when(pl.col("tier") == "NA").then(None)
                    .otherwise(pl.col("est_units")).cast(pl.Float64))


def score_rows(variable: str, cp: dict) -> pl.DataFrame:
    L = sr.loci()
    out = []
    truths = {}
    for (src, tag), f in cp.items():
        p = PERSON[src]
        if p not in truths:
            truths[p] = sr.truth({p}).join(L, on="locus_id", how="inner")
        d = truths[p].join(calls(f), on="locus_id", how="inner")
        for scope, dd in (("autosomes", d.filter(pl.col("chrom").is_in(AUTO))),
                          ("autosomes+chrX", d.filter(pl.col("chrom").is_in(AUTO + ["chrX"])))):
            s = gm.score(dd.filter(pl.col("vntrlen").is_finite()), "vntrlen", pooled=True)
            out.append(s.with_columns(source=pl.lit(src), person=pl.lit(p), tag=pl.lit(tag), scope=pl.lit(scope),
                                      call_rate=pl.lit(dd["vntrlen"].is_finite().mean())))
    return pl.concat(out, how="diagonal_relaxed").select("source", "person", "tag", "scope", "spread",
                                                         pl.exclude("source", "person", "tag", "scope", "spread"))


def rounded(f: Path) -> pl.DataFrame:
    return calls(f).select("locus_id", "chrom", u=pl.col("vntrlen").round().clip(lower_bound=0))


def agreement(variable: str, cp: dict) -> pl.DataFrame:
    spec = SPECS[variable]
    L = sr.loci().select("locus_id", "spread")
    rows = []
    for src, pairs in spec["pairs"].items():
        for tag, base in pairs:
            if (src, tag) not in cp or (src, base) not in cp:
                continue
            a = rounded(cp[(src, base)]).rename({"u": "a"})
            b = rounded(cp[(src, tag)]).select("locus_id", b="u")
            d = (a.join(b, on="locus_id").filter(pl.col("chrom").is_in(AUTO)).join(L, on="locus_id")
                 .filter(pl.col("a").is_not_null() & pl.col("b").is_not_null()))
            for sp, g in [("all", d)] + [(k, g) for (k,), g in d.group_by("spread")]:
                rows.append(dict(source=src, tag=tag, vs=base, spread=sp, n=g.height,
                                 same_units=(g["a"] == g["b"]).mean(),
                                 within_1=((g["a"] - g["b"]).abs() <= 1).mean(),
                                 mean_shift_units=(g["b"] - g["a"]).mean()))
    return pl.DataFrame(rows)


def features(variable: str, src: str, tag: str) -> pl.DataFrame:
    fs = sorted((VARW / variable / "phase3" / "vntrlen" / "features" / f"{src}.{tag}").glob("*.features.parquet"))
    if not fs:
        raise FileNotFoundError(f"{src}.{tag}")
    d = pl.read_parquet(fs[0], columns=["locus_id", "chrom", "nuis_depth_median", *SIGNALS.values()])
    dep = d["nuis_depth_median"].drop_nulls()[0]
    return d.filter(pl.col("chrom").is_in(AUTO)).select(
        "locus_id", *[(pl.col(c) / dep).alias(k) if k != "mapq0_share" else pl.col(c).alias(k)
                      for k, c in SIGNALS.items()], depth=pl.lit(dep))


def signals(variable: str, cp: dict) -> pl.DataFrame:
    spec = SPECS[variable]
    L = sr.loci().select("locus_id", "bp_per_unit")
    rows = []
    for src, pairs in spec["pairs"].items():
        p = PERSON[src]
        tr = sr.truth({p}).join(L, on="locus_id").select(
            "locus_id", bp=pl.col("truth") * pl.col("bp_per_unit") / 2)        # mean allele length, bp
        band = pl.lit(None, dtype=pl.Utf8)
        for lo, hi, lab in LEN_BANDS:
            band = pl.when((pl.col("bp") >= lo) & (pl.col("bp") < hi)).then(pl.lit(lab)).otherwise(band)
        tr = tr.with_columns(band=band)
        for tag, base in pairs:
            try:
                a, b = features(variable, src, base), features(variable, src, tag)
            except FileNotFoundError:
                continue
            d = a.join(b, on="locus_id", suffix="_b").join(tr, on="locus_id")
            for k in SIGNALS:
                eps = 1.0 / a["depth"][0] if k not in ("depth_in", "depth_beside", "mapq0_share") else 0.02
                if k == "mapq0_share":
                    eps = 0.01
                x = d.select("band", r=((pl.col(f"{k}_b") + eps) / (pl.col(k) + eps)).log())
                x = x.filter(pl.col("r").is_finite())
                for bd, g in [("all", x)] + [(bb, g) for (bb,), g in x.group_by("band")]:
                    r = g["r"].to_numpy()
                    rows.append(dict(source=src, tag=tag, vs=base, signal=k, length_band=bd, n=len(r),
                                     median_ratio=float(np.exp(np.median(r))) if len(r) else None,
                                     mean_ratio=float(np.exp(np.mean(r))) if len(r) else None,
                                     log_ratio_sd=float(np.std(r)) if len(r) else None))
    return pl.DataFrame(rows)


def checks(variable: str, cp: dict) -> pl.DataFrame:
    rows = []
    for (src, tag), f in cp.items():
        ri = f.with_suffix(".run_info.json")
        if not ri.exists():
            continue
        sc = list(json.loads(ri.read_text())["sample_conditions"].values())[0]
        pr, selfc, dc = sc["profile"], sc.get("self_calibration"), sc.get("depth_check")
        rows.append(dict(source=src, tag=tag, read_length=pr.get("read_length"), depth=pr.get("depth"),
                         insert_median=pr.get("insert_median"), gc_ratio=pr.get("gc_ratio"),
                         mapq0_frac=pr.get("mapq0_frac"), flags=";".join(sc.get("flags") or []),
                         mismatch_score=selfc.get("score") if isinstance(selfc, dict) else None,
                         mismatch_warn_score=selfc.get("warn_score") if isinstance(selfc, dict) else None,
                         sample_unlike_training="sample_unlike_training" in (sc.get("flags") or []),
                         depth_check_tuned_depth=dc.get("tuned_depth") if isinstance(dc, dict) else None))
    return pl.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("variable", choices=list(SPECS))
    a = ap.parse_args()
    cp = copies(a.variable)
    pre = FIG / f"variables_{a.variable}_phase3"
    score_rows(a.variable, cp).write_csv(f"{pre}_by_group.tsv", separator="\t", float_precision=4)
    agreement(a.variable, cp).write_csv(f"{pre}_agreement.tsv", separator="\t", float_precision=4)
    signals(a.variable, cp).write_csv(f"{pre}_signals.tsv", separator="\t", float_precision=4)
    checks(a.variable, cp).write_csv(f"{pre}_checks.tsv", separator="\t", float_precision=4)
    print(f"written {pre}_*.tsv ({len(cp)} copies)")


if __name__ == "__main__":
    main()

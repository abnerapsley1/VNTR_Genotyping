"""Sex chromosomes: how vntrlen's calls on chrX and chrY hold up in men and women.

The models were trained on "combined length" (both haplotypes).  On chrX, men have one copy, so
their truth has one haplotype and was left out of training and of Test 0's scoring.  Here the
shipped models are run on every chrX/chrY repeat for the 52 test people (from the research feature
tables, exactly as make_shipped_bundle.py made the test predictions), and calls are scored
against all long-read truth, including one-haplotype truth:
  women, chrX            truth = both haplotypes (as on autosomes)
  men, chrX (outside PAR) truth = the one X haplotype; scored as-is ("one copy") and doubled
                         ("two copies"), to see which the estimate tracks
  chrY                   men: the one Y haplotype; women: no Y, any call is spurious
PAR1/PAR2 (chrX:10,001-2,781,479 and chrX:155,701,383-156,030,895) are two-copy in everyone.

    python src/vntrlen/validation/score_sexchrom.py PED
PED: 1000 Genomes 3,202-sample pedigree file (see VNTR_AbsoluteGenotyping/scripts/make_samples_table.py)
-> validation/work/sexchrom/{calls.parquet, scores.tsv}
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import score  # noqa: E402
from vntrlen import conditions, stack, store  # noqa: E402
from vntrlen.genotype import add_curve_estimates, cap_estimates, sex_adjust, tiers  # noqa: E402

W = HERE.parents[1] / "VNTR_AbsoluteGenotyping" / "work"
SET = HERE.parents[2] / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1"
OUT = HERE / "work" / "sexchrom"
PAR = [(10_001, 2_781_479), (155_701_383, 156_030_895)]


def predictions(people: list[str], ms: store.ModelSet) -> pl.DataFrame:
    L = ms.loci.filter(pl.col("chrom").is_in(["chrX", "chrY"]))
    t_all, shifts = ms.conformal()
    st = ms.stack
    out = []
    for sid in people:
        full = pl.read_parquet(W / "features" / f"{sid}.parquet")
        sc = conditions.sex_chromosomes(full)          # copies of X / Y from this person's own reads
        f = full.filter(pl.col("locus_id").is_in(L["locus_id"].implode()))
        nuis = json.loads((W / "features" / f"{sid}.nuisance.json").read_text())
        for k, v in nuis.items():
            if k not in ("sample_id", "gc_depth_curve", "insert_hist"):
                f = f.with_columns(pl.lit(v, dtype=pl.Float64).alias(f"nuis_{k}"))
        f = add_curve_estimates(f.with_columns(sample_id=pl.lit(sid)), L, single_end=False)
        f = f.join(L.select(["locus_id", "chrom", "start", "end"] + [c for c in L.columns if c.startswith("cov_")]
                            + ["transfer_ood"]), on="locus_id", how="left", suffix="_l")
        f = stack.predict(stack.add_transfer(f, st), st, t_all, shifts)
        f = tiers(cap_estimates(f))
        na = pl.col("tier") == "NA"              # as the package: no estimate without reads
        f = f.with_columns([pl.when(na).then(None).otherwise(pl.col(k)).alias(k)
                            for k in ("est_units", "ci90_lo_units", "ci90_hi_units")]).with_columns(
            est_bp=pl.col("est_units"), ci90_lo_bp=pl.col("ci90_lo_units"), ci90_hi_bp=pl.col("ci90_hi_units"),
            flags=pl.lit("."), raw_est=pl.col("est_units"), raw_lo=pl.col("ci90_lo_units"),
            raw_hi=pl.col("ci90_hi_units"), raw_tier=pl.col("tier"))
        f = sex_adjust(f, sc)        # the package's handling (0.2.x); raw_* are the values before it
        out.append(f.select("sample_id", "locus_id", "chrom", "start", "end", "est_units", "ci90_lo_units",
                            "ci90_hi_units", "tier", "flags", "raw_est", "raw_lo", "raw_hi", "raw_tier",
                            x_copies=pl.lit(sc["x_copies"]), y_present=pl.lit(sc["y_present"]),
                            x_ratio=pl.lit(sc["x_ratio"]), y_ratio=pl.lit(sc["y_ratio"])))
    return pl.concat(out, how="diagonal_relaxed")


def truth(people: list[str]) -> pl.DataFrame:
    g = pl.scan_parquet(W / "ground_truth" / "gt_long.parquet").filter(
        pl.col("locus_id").str.starts_with("chrX:") | pl.col("locus_id").str.starts_with("chrY:"))
    g = g.with_columns(sample_id=pl.col("vamos_sample").str.split("__").list.get(1)
                       .str.replace(r"_(mat|pat|h1|h2|hap1|hap2)$", ""))
    g = g.filter(pl.col("sample_id").is_in(people)).collect()
    # one row per person and repeat: prefer the row with the most haplotypes called
    g = g.sort("n_haps_called", descending=True).unique(["sample_id", "locus_id"], keep="first")
    one = pl.coalesce("a1_units", "a2_units").cast(pl.Float64)
    return g.select("sample_id", "locus_id", "n_haps_called",
                    both=pl.col("combined_units").cast(pl.Float64), one=one)


def metrics(d: pl.DataFrame, t: str, pre: str = "") -> dict:
    e, lo, hi, tier = ("raw_est", "raw_lo", "raw_hi", "raw_tier") if pre else (
        "est_units", "ci90_lo_units", "ci90_hi_units", "tier")
    d = d.filter(pl.col(t).is_finite() & pl.col(e).is_finite())
    if d.height == 0:
        return {f"{pre}n_calls": 0}
    err = (d[e] - d[t]).abs()
    cov = ((d[t] >= d[lo]) & (d[t] <= d[hi])).mean()
    return {f"{pre}n_calls": d.height, f"{pre}mean_abs_err": err.mean(), f"{pre}within_1": (err <= 1).mean(),
            f"{pre}coverage90": cov, f"{pre}pass_rate": (d[tier] == "PASS").mean(),
            f"{pre}mean_signed": (d[e] - d[t]).mean()}


def main() -> None:
    ped = pl.read_csv(sys.argv[1], separator=" ", infer_schema=False).select(
        sample_id="SampleID", sex=pl.col("Sex").replace_strict({"1": "male", "2": "female"}))
    ref, loci = score.truth_and_loci()
    people = sorted(ref["sample_id"].unique().to_list())
    OUT.mkdir(parents=True, exist_ok=True)
    ms = store.ModelSet(SET)
    p = predictions(people, ms)
    par = pl.any_horizontal([(pl.col("chrom") == "chrX") & (pl.col("end") > s) & (pl.col("start") < e) for s, e in PAR])
    p = p.with_columns(region=pl.when(par).then(pl.lit("chrX PAR"))
                       .when(pl.col("chrom") == "chrX").then(pl.lit("chrX non-PAR")).otherwise(pl.lit("chrY")))
    d = p.join(ped, on="sample_id").join(truth(people), on=["sample_id", "locus_id"], how="left").join(
        loci, on="locus_id", how="left")
    d.write_parquet(OUT / "calls.parquet")
    rows = []
    for (region, sex), g in d.group_by("region", "sex", maintain_order=True):
        base = dict(region=region, sex=sex, n_repeats=g["locus_id"].n_unique(), n_people=g["sample_id"].n_unique(),
                    inferred=",".join(sorted({f"X{a}Y{'+' if b else '-' if b is False else '?'}"
                                              for a, b in zip(g["x_copies"].to_list(), g["y_present"].to_list())})))
        if sex == "female" and region == "chrY":     # no Y: count calls made (should be none)
            rows.append(dict(base, truth="none (no Y)", raw_n_calls=int(g["raw_est"].is_finite().sum()),
                             n_calls=int(g["est_units"].is_finite().sum())))
            continue
        if sex == "female" or region == "chrX PAR":
            h, t = g.filter(pl.col("n_haps_called") == 2), "both"
        else:                                        # men outside PAR: the one copy
            h, t = g.filter(pl.col("n_haps_called") == 1), "one"
        rows.append(dict(base, truth="both haplotypes" if t == "both" else "one haplotype",
                         **metrics(h, t, "raw_"), **metrics(h, t)))
    out = pl.DataFrame(rows, infer_schema_length=None).sort("region", "sex", "truth")
    out.write_csv(OUT / "scores.tsv", separator="\t", float_precision=4)
    pl.Config.set_tbl_width_chars(250)
    pl.Config.set_tbl_cols(20)
    print(out.with_columns(pl.col(pl.Float64).round(3)))


if __name__ == "__main__":
    main()

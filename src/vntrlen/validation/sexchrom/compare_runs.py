"""Sex-chromosome check (2026-12-31): why chrX/chrY calls differ between the original platform runs
(work/platform/<id>.tsv, run 2026-12-11/12) and the phase 1b re-runs
(work/simulation/compare/platform/vntrlen/<id>.tsv, 2026-12-30), and which is right.

Truth for a man's chrX outside the pseudoautosomal regions (and chrY) is the single copy that vamos
called on the long-read assembly (gt_long: n_haps_called == 1; the one called allele).  For women
(HG00514) chrX truth is the usual combined length of both copies (n_haps_called == 2).

    ~/miniconda3/envs/vntr_analysis/bin/python src/vntrlen/validation/sexchrom/compare_runs.py
-> work/sexchrom/run_diff.tsv     per dataset: how many chrX / chrY rows differ, median ratio new/old
   work/sexchrom/truth_check.tsv  per dataset x chromosome x run: accuracy against single-copy truth
   work/sexchrom/platform_score_effect.tsv  Test 2 scoring as score_platform.py (two-copy truth, all
        chromosomes): mean error of the original run vs the same run with only its chrX/chrY rows
        taken from the re-run (= the effect of the missing sex fix on the published platform numbers)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
VAL = HERE.parent
REPO = VAL.parents[2]
OLD = VAL / "work" / "platform"
NEW = VAL / "work" / "simulation" / "compare" / "platform" / "vntrlen"
GT = REPO / "src" / "VNTR_AbsoluteGenotyping" / "work" / "ground_truth" / "gt_long.parquet"
OUT = VAL / "work" / "sexchrom"
PEOPLE = {"A0": "HG002", "A1": "HG002", "A2": "HG002", "A3": "HG002", "D": "HG002", "F": "HG002",
          "C0": "HG005", "C1": "HG005", "C2": "HG005", "C3": "HG005", "E": "HG005", "G": "HG00514"}
MALE = {"HG002", "HG005"}
PAR = [(10_000, 2_781_479), (155_701_382, 156_030_895)]


def load(path: Path) -> pl.DataFrame:
    d = pl.read_csv(path, separator="\t", columns=["locus_id", "chrom", "start", "end", "est_units", "tier", "flags"],
                    schema_overrides={"chrom": pl.Utf8, "tier": pl.Utf8, "flags": pl.Utf8}, null_values=[""])
    d = d.with_columns(chrom=pl.coalesce(pl.col("chrom"), pl.col("locus_id").str.split(":").list.get(0)))
    par = pl.lit(False)
    for s, e in PAR:
        par = par | ((pl.col("end") > s) & (pl.col("start") < e))
    grp = (pl.when(pl.col("chrom") == "chrY").then(pl.lit("chrY"))
           .when((pl.col("chrom") == "chrX") & par).then(pl.lit("chrX_PAR"))
           .when(pl.col("chrom") == "chrX").then(pl.lit("chrX"))
           .otherwise(pl.lit("autosome")))
    return d.with_columns(grp=grp, est=pl.when(pl.col("tier") == "NA").then(None)
                          .otherwise(pl.col("est_units")).cast(pl.Float64))


def truth() -> pl.DataFrame:
    g = (pl.scan_parquet(GT)
         .with_columns(person=pl.col("vamos_sample").str.split("__").list.get(1)
                       .str.replace(r"_(mat|pat|h1|h2)$", ""))
         .filter(pl.col("person").is_in(list(set(PEOPLE.values())))).collect())
    one = pl.coalesce(pl.col("a1_units"), pl.col("a2_units")).cast(pl.Float64)
    return (g.with_columns(truth=pl.when(pl.col("person").is_in(list(MALE)) & (pl.col("n_haps_called") == 1))
                           .then(one)
                           .when(pl.col("n_haps_called") == 2).then(pl.col("combined_units").cast(pl.Float64))
                           .otherwise(None),
                           truth_copies=pl.col("n_haps_called"))
            .filter(pl.col("truth").is_not_null())
            .select("person", "locus_id", "truth", "truth_copies").unique(["person", "locus_id"]))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    tr = truth()
    diff_rows, acc_rows = [], []
    for did, person in PEOPLE.items():
        o, n = load(OLD / f"{did}.tsv"), load(NEW / f"{did}.tsv")
        j = o.join(n.select("locus_id", est_new="est", tier_new="tier", flags_new="flags"), on="locus_id")
        for grp, d in j.group_by("grp"):
            both = d.filter(pl.col("est").is_not_null() & pl.col("est_new").is_not_null() & (pl.col("est") > 0))
            differ = d.filter(~((pl.col("est") - pl.col("est_new")).abs() < 0.01)
                              | (pl.col("est").is_null() != pl.col("est_new").is_null()))
            diff_rows.append(dict(id=did, person=person, group=grp[0], n=d.height, n_differ=differ.height,
                                  n_old_called=d["est"].is_not_null().sum(),
                                  n_new_called=d["est_new"].is_not_null().sum(),
                                  median_ratio_new_old=(float((both["est_new"] / both["est"]).median())
                                                        if both.height else None)))
        t = j.join(tr.filter(pl.col("person") == person), on="locus_id")
        for grp, d in t.group_by("grp"):
            if grp[0] == "autosome":
                continue
            for run, col in (("original_2026-12-11", "est"), ("rerun_2026-12-30", "est_new")):
                x = d.filter(pl.col(col).is_not_null())
                if x.height == 0:
                    continue
                err = (x[col] - x["truth"]).to_numpy()
                acc_rows.append(dict(id=did, person=person, group=grp[0], run=run, n=x.height,
                                     truth_copies_mode=int(x["truth_copies"].mode()[0]),
                                     median_est_over_truth=float(np.median(x[col].to_numpy()
                                                                           / np.maximum(x["truth"].to_numpy(), 1))),
                                     mae_units=float(np.mean(np.abs(err))),
                                     median_abs_err_units=float(np.median(np.abs(err))),
                                     within_1_unit=float(np.mean(np.abs(err) <= 1))))
    pl.DataFrame(diff_rows).sort("id", "group").write_csv(OUT / "run_diff.tsv", separator="\t", float_precision=4)
    pl.DataFrame(acc_rows).sort("id", "group", "run").write_csv(OUT / "truth_check.tsv", separator="\t",
                                                                 float_precision=4)
    with pl.Config(tbl_rows=200, tbl_cols=20, tbl_width_chars=200):
        print(pl.DataFrame(diff_rows).sort("id", "group"))
        print(pl.DataFrame(acc_rows).sort("id", "group", "run"))


def platform_score_effect() -> None:
    sys.path.insert(0, str(VAL))
    import score  # noqa: E402
    import score_platform as sp  # noqa: E402
    tr = sp.truth(set(PEOPLE.values()))
    _, loci = score.truth_and_loci()
    sex = pl.col("locus_id").str.contains(r"^chr[XY]:")
    rows = []
    for did in PEOPLE:
        o, n = sp.calls(OLD / f"{did}.tsv"), sp.calls(NEW / f"{did}.tsv")
        fixed = pl.concat([o.filter(~sex), n.filter(sex)])
        r = dict(id=did, person=PEOPLE[did])
        for lab, d in (("original", o), ("original_sex_rows_fixed", fixed)):
            dd = d.join(tr, on=["sample_id", "locus_id"]).filter(pl.col("est_units").is_finite()).join(
                loci, on="locus_id", how="left")
            m = score.metrics(dd)
            r.update({f"n_{lab}": dd.height, f"n_sex_rows_{lab}": dd.filter(sex).height,
                      f"mae_{lab}": m["mean_abs_err"], f"within1_{lab}": m["within_1"]})
        rows.append(r)
    out = pl.DataFrame(rows).with_columns(mae_change=pl.col("mae_original_sex_rows_fixed") - pl.col("mae_original"))
    out.write_csv(OUT / "platform_score_effect.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=50, tbl_cols=20, tbl_width_chars=250):
        print(out)


if __name__ == "__main__":
    main()
    platform_score_effect()

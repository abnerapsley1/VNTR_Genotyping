"""Score Test 2 (same person, different sequencing) and the --realign check.

Truth: vamos combined length (both haplotypes called) from the long-read assemblies, for any
person in gt_long (HG002, HG005, HG00514 and the test people), the same definition as score.py.

For each dataset: accuracy against truth (score.metrics), overall and by repeat variability,
and agreement with the person's baseline dataset (same person, NovaSeq PCR-free, the
training conditions):
  shift_mean        mean (estimate - baseline estimate), units: a systematic shift
  diff_mean_abs     mean |estimate - baseline estimate|
  same_within_0_5   share of repeats whose estimates differ by <= 0.5 unit
  flags             sample-level condition flags vntrlen raised (from run_info.json)
  flags_shipped     the condition flags the shipped bundle's conditions.json gives the measured
                    sample profile (the validation home may hold model files installed before
                    conditions.json existed, in which case `flags` lacks them)

    python src/vntrlen/validation/score_platform.py platform        # work/platform/<id>.tsv
    python src/vntrlen/validation/score_platform.py platform-gc     # work/platform/gc_corrected/<id>.tsv (Test 4)
    python src/vntrlen/validation/score_platform.py realign         # work/realign/realigned/<sample>.tsv
    python src/vntrlen/validation/score_platform.py singleend       # work/singleend/<sample>.tsv
    python src/vntrlen/validation/score_platform.py aligners        # work/aligners/<aligner>/<sample>.tsv (Test 3)
                                                                    # (+ rows split near_alt / not_near_alt)
-> scores.tsv in that folder (+ printed table)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import score  # noqa: E402
from vntrlen import conditions  # noqa: E402
from run_platform import DATASETS  # noqa: E402

GT = HERE.parents[1] / "VNTR_AbsoluteGenotyping" / "work" / "ground_truth" / "gt_long.parquet"
BASELINE = {"HG002": "A0", "HG005": "C0"}
REF = HERE.parents[2] / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
SHIPPED_CONDITIONS = HERE.parents[2] / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1"


def truth(people: set[str]) -> pl.DataFrame:
    g = pl.scan_parquet(GT).filter(pl.col("n_haps_called") == 2).with_columns(
        sample_id=pl.col("vamos_sample").str.split("__").list.get(1).str.replace(r"_(mat|pat|h1|h2)$", ""))
    return (g.filter(pl.col("sample_id").is_in(list(people)))
            .select("sample_id", "locus_id", truth=pl.col("combined_units").cast(pl.Float64)).collect()
            .unique(["sample_id", "locus_id"]))


def calls(path: Path) -> pl.DataFrame:
    d = pl.read_csv(path, separator="\t", columns=["sample_id", "locus_id", "est_units", "ci90_lo_units",
                                                   "ci90_hi_units", "tier"],
                    schema_overrides={"sample_id": pl.Utf8, "tier": pl.Utf8}, null_values=[""])
    return d.with_columns([pl.when(pl.col("tier") == "NA").then(None).otherwise(pl.col(c)).cast(pl.Float64)
                           .alias(c) for c in ("est_units", "ci90_lo_units", "ci90_hi_units")])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("test", choices=["platform", "platform-gc", "realign", "aligners", "singleend"])
    a = ap.parse_args()
    if a.test in ("platform", "platform-gc"):   # platform-gc: Test 4, genotyped with --gc-correct
        folder = score.WORK / "platform" / ("gc_corrected" if a.test == "platform-gc" else "")
        files = {p.stem: p for p in sorted(folder.glob("*.tsv")) if p.stem in DATASETS}
        what = {k: DATASETS[k][1] for k in files}
        base_of = {k: BASELINE.get(DATASETS[k][0]) for k in files}
    elif a.test == "singleend":
        folder = score.WORK / "singleend"
        files = {f"{p.stem}_singleend": p for p in sorted(folder.glob("*.tsv")) if p.stem != "scores"}
        what = {k: "same reads, pairing removed" for k in files}
        base_of = {k: None for k in files}
    elif a.test == "aligners":
        folder = score.WORK / "aligners"
        files = {f"{p.stem}_{p.parent.name}": p for p in sorted(folder.glob("*/*.tsv")) if p.parent.name != "fastq"}
        what = {k: f"FASTQ realigned with {files[k].parent.name}" for k in files}
        base_of = {k: None for k in files}
    else:
        folder = score.WORK / "realign"
        files = {f"{p.stem}_realigned": p for p in sorted((folder / "realigned").glob("*.tsv"))}
        what = {k: "realigned by vntrlen" for k in files}
        base_of = {k: None for k in files}
    data = {k: calls(p) for k, p in files.items()}
    if a.test not in ("realign", "aligners", "singleend"):  # a test person's baseline: the shipped test scoring of their 1000 Genomes data
        ref, _ = score.truth_and_loci()
        for k in list(files):
            sid = DATASETS[k][0]
            if base_of[k] is None and sid in set(ref["sample_id"].unique().to_list()):
                data[f"{sid}_original"] = ref.filter(pl.col("sample_id") == sid).select(
                    "sample_id", "locus_id", "est_units", "ci90_lo_units", "ci90_hi_units", "tier")
                what[f"{sid}_original"] = "1000 Genomes NovaSeq 6000 PCR-free (shipped test scoring)"
                base_of[k], base_of[f"{sid}_original"] = f"{sid}_original", None
    if a.test in ("realign", "aligners", "singleend"):   # baseline: the shipped test scoring of the original alignment
        ref, _ = score.truth_and_loci()
        for k in list(files):
            sid = files[k].stem
            data[f"{sid}_original"] = ref.filter(pl.col("sample_id") == sid).select(
                "sample_id", "locus_id", "est_units", "ci90_lo_units", "ci90_hi_units", "tier")
            what[f"{sid}_original"] = "original 1000 Genomes alignment (shipped test scoring)"
            base_of[k], base_of[f"{sid}_original"] = f"{sid}_original", None
    people = {s for d in data.values() for s in d["sample_id"].unique().to_list()}
    tr = truth(people)
    _, loci = score.truth_and_loci()
    rows = []
    for k, d in data.items():
        flags = shipped = ""
        info = (None if a.test == "realign" or k not in files else
                files[k].with_suffix(".run_info.json"))
        if info and info.exists():
            sc = json.loads(info.read_text()).get("sample_conditions", {})
            flags = ",".join(f for v in sc.values() for f in v.get("flags", [])) or "."
            train = conditions.load(SHIPPED_CONDITIONS)
            reads = score.WORK / "platform" / "reads" / f"{k}.cram"
            for v in sc.values():          # runs made before the sequencer check: read it from the kept reads
                if "instrument" not in v.get("profile", {}) and reads.exists():
                    v["profile"]["instrument"] = conditions.instrument(str(reads), str(REF))
            shipped = ",".join(f for sid, v in sc.items()
                               for f in conditions.check(v.get("profile", {}), sid, train)) or "."
        dd = d.join(tr, on=["sample_id", "locus_id"]).filter(pl.col("est_units").is_finite()).join(
            loci, on="locus_id", how="left")
        extra = dict(dataset=k, what=what[k], flags=flags, flags_shipped=shipped)
        b = base_of.get(k)
        if b and b in data and b != k:
            j = d.join(data[b], on=["sample_id", "locus_id"], suffix="_b").filter(
                pl.col("est_units").is_finite() & pl.col("est_units_b").is_finite())
            diff = j["est_units"] - j["est_units_b"]
            extra.update(shift_mean=diff.mean(), diff_mean_abs=diff.abs().mean(),
                         same_within_0_5=(diff.abs() <= 0.5).mean())
        groups = ["all"] + score.LABELS + (["near_alt", "not_near_alt"] if a.test == "aligners" else [])
        if a.test == "aligners":
            pos = dd["locus_id"].str.extract_groups(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)$").struct.unnest()
            dd = dd.with_columns(near_alt=conditions.near_alt(pos.with_columns(pl.col("start", "end").cast(pl.Int64)).with_columns(pl.col("start") - 1)))
        for g in groups:
            sub = (dd if g == "all" else dd.filter(pl.col("near_alt")) if g == "near_alt"
                   else dd.filter(~pl.col("near_alt")) if g == "not_near_alt" else dd.filter(pl.col("spread") == g))
            if sub.height:
                rows.append(dict(extra, spread=g, **score.metrics(sub)) if g == "all"
                            else dict(dataset=k, what=what[k], spread=g, **score.metrics(sub)))
    out = pl.DataFrame(rows, infer_schema_length=None)
    out.write_csv(folder / "scores.tsv", separator="\t", float_precision=4)
    pl.Config.set_tbl_rows(200)
    pl.Config.set_tbl_width_chars(250)
    pl.Config.set_fmt_str_lengths(40)
    print(out.filter(pl.col("spread") == "all").drop("spread", "n_people").with_columns(pl.col(pl.Float64).round(3)))


if __name__ == "__main__":
    main()

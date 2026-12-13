"""Test 4, second half: does the GC correction leave ordinary samples alone?

Test people whose data match the training conditions (1000 Genomes NovaSeq 6000 PCR-free), chosen
across the range of GC coverage patterns among test people (the 3 lowest, 3 highest and 2 in
the middle of 52), are genotyped by vntrlen twice, without and with --gc-correct (the second
run reuses the first run's cached features), and scored against the long-read truth.

    python src/vntrlen/validation/run_gc_testpeople.py [SAMPLE ...]
-> validation/work/gc_test/{plain,gc}/<sample>.tsv, scores.tsv (+ printed table)
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
os.environ.setdefault("VNTRLEN_HOME", str(WORK / "home"))
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from vntrlen import genotype  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

REPO = HERE.parents[2]
REF = REPO / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
CRAMS = REPO / "data" / "Benchmark" / "cram"
OUT = WORK / "gc_test"
PEOPLE = ["HG02018", "HG02148", "HG01505", "HG01175", "HG00514", "HG02976", "HG03732", "HG02258"]


def run(people: list[str], workers: int) -> None:
    for sid in people:
        for mode in ("plain", "gc"):
            dest = OUT / mode / f"{sid}.tsv"
            if dest.exists():
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            run_dir = OUT / mode / f"_{sid}"
            res = genotype.run(str(REF), None, [Sample(sid, alignment=str(CRAMS / f"{sid}.cram"))], run_dir,
                               None, workers, 8, gc_correct=mode == "gc")
            res.write_csv(dest, separator="\t", float_precision=3)
            for f in run_dir.iterdir():
                f.unlink()
            run_dir.rmdir()


def score_all() -> None:
    import score
    import score_platform as sp
    _, loci = score.truth_and_loci()
    tr = sp.truth({f.stem for f in (OUT / "plain").glob("*.tsv")})
    rows = []
    for mode in ("plain", "gc"):
        for f in sorted((OUT / mode).glob("*.tsv")):
            d = sp.calls(f).join(tr, on=["sample_id", "locus_id"])
            d = d.filter(pl.col("est_units").is_finite()).join(loci, on="locus_id", how="left")
            for g, sub in [("all", d)] + [(k[0], s) for k, s in d.group_by("spread", maintain_order=True)]:
                rows.append(dict(sample=f.stem, mode=mode, spread=g, **score.metrics(sub)))
    tab = pl.DataFrame(rows)
    tab.write_csv(OUT / "scores.tsv", separator="\t", float_precision=4)
    pl.Config.set_tbl_rows(100)
    pl.Config.set_tbl_cols(20)
    print(tab.filter(pl.col("spread") == "all").pivot(on="mode", index="sample", values="mean_abs_err"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="*", default=PEOPLE)
    ap.add_argument("--workers", type=int, default=30)
    ap.add_argument("--score-only", action="store_true")
    a = ap.parse_args()
    if not a.score_only:
        run(a.people, a.workers)
    score_all()


if __name__ == "__main__":
    main()

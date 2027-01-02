"""Measure the training lab's data (1000 Genomes NYGC, NovaSeq 6000 PCR-free 2x150) with exactly the same
measures and windows as phase3_errors.py (section 8 step 1), so it can be set next to the Google-lab data.

Reads the public CRAMs remotely (AWS mirror, range requests over the 800 windows only).  Ten training people:
one man and one woman from each of the five continental groups, picked with a fixed seed.

    python training_lab_errors.py [--procs 4]     (vntrlen env python)
-> work/variables/machine/phase3/errors_training_lab.tsv  and  errors_training_lab_by_cycle.tsv  (new files)
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import sys
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase3_errors as pe  # noqa: E402

ROOT = Path(__file__).resolve().parents[4]
AG = ROOT / "src" / "VNTR_AbsoluteGenotyping"


def training_people() -> pl.DataFrame:
    s = pl.read_csv(AG / "docs" / "samples_used.csv")
    sp = pl.read_parquet(AG / "work" / "model" / "sample_split.parquet").select("sample_id", "fold")
    t = s.join(sp, on="sample_id").filter(pl.col("fold") == "train")
    return (t.sort("sample_id").group_by("superpopulation", "sex", maintain_order=True)
             .agg(pl.all().sample(1, seed=7)).explode(pl.exclude("superpopulation", "sex"))
             .sort("superpopulation", "sex"))


def _datasets() -> dict:
    d = {}
    for r in training_people().iter_rows(named=True):
        d[f"T_{r['sample_id']}"] = (r["sample_id"], f"1000 Genomes NYGC training ({r['superpopulation']}, {r['sex']})",
                                    r["short_read_url"])
    return d


def _path_of(p):
    return p                                              # remote URL


def _measure(did: str):
    pe.datasets = _datasets
    pe.path_of = _path_of
    return pe.measure(did)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    ids = list(_datasets())
    pe.windows()
    with mp.get_context("spawn").Pool(a.procs) as pool:
        res = pool.map(_measure, ids, chunksize=1)
    out = pe.OUT
    pl.DataFrame([r for r, _, _ in res]).write_csv(out / "errors_training_lab.tsv", separator="\t", float_precision=4)
    pl.DataFrame([dict(id=i, cycle=c + 1, bases=int(n), wrong=int(m)) for i, (_, cn, cm) in zip(ids, res)
                  for c, (n, m) in enumerate(zip(cn, cm)) if n > 0]).write_csv(
        out / "errors_training_lab_by_cycle.tsv", separator="\t")
    print(pl.read_csv(out / "errors_training_lab.tsv", separator="\t"))


if __name__ == "__main__":
    main()

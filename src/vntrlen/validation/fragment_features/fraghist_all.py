"""Section 10a, retrain step: fragment-length histograms for every short-read person (212 training, 26
interval group, 52 test) and the kept platform datasets (A0-A3, C0-C3, D, E, F, G), measured exactly as
fraghist.py does (5 bp bins to 3,000 bp; read1 of proper, primary, non-duplicate, MAPQ >= 30 pairs starting in
the same 800 ordinary windows).  People with a CRAM on this machine are read locally, the others remotely from
the public 1000 Genomes AWS mirror (range requests over the 800 windows only).  Resumable: one small file per
dataset in work/fragment_features/fraghist_all/, then merged.

    python fraghist_all.py [--procs 8]        (vntrlen env python)
-> work/fragment_features/fraghist_all.parquet   (dataset, bin_lo, n)   dataset = sample id or platform id
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import os
import time
from pathlib import Path

import numpy as np
import polars as pl

import fraghist as fh

ROOT = fh.HERE.parents[3]
AG = ROOT / "src" / "VNTR_AbsoluteGenotyping"
PARTS = fh.OUT / "fraghist_all"
KEEP = fh.HERE.parent / "work" / "platform" / "reads" / "keep"
PLATFORMS = ["A0", "A1", "A2", "A3", "C0", "C1", "C2", "C3", "D", "E", "F", "G"]


def sources() -> dict[str, str]:
    sp = pl.read_parquet(AG / "work" / "model" / "sample_split.parquet")
    urls = dict(pl.read_csv(AG / "docs" / "samples_used.csv").select("sample_id", "short_read_url").unique("sample_id")
                .iter_rows())
    d = {}
    for sid in sorted(sp["sample_id"]):
        local = [ROOT / "data" / "Benchmark" / x / f"{sid}.cram" for x in ("cram", "cram_pi")]
        hit = next((p for p in local if p.exists()), None)
        d[sid] = str(hit) if hit else urls[sid]
    for p in PLATFORMS:
        d[p] = str(next(x for x in (KEEP / f"{p}.cram", KEEP / f"{p}.bam") if x.exists()))
    return d


def one(item):
    name, path = item
    out = PARTS / f"{name}.npy"
    if out.exists():
        return name, "done before"
    t0 = time.time()
    for attempt in range(3):
        try:
            _, h = fh.hist((name, path))
            break
        except Exception as e:  # remote reads can drop; retry
            if attempt == 2:
                return name, f"FAILED {e!r}"
            time.sleep(30)
    np.save(PARTS / f"{name}.tmp.npy", h)
    os.replace(PARTS / f"{name}.tmp.npy", out)
    c = np.cumsum(h) / max(1, h.sum())
    return name, f"{int(h.sum())} pairs, median {fh.BIN * int(np.searchsorted(c, 0.5))} bp, {time.time() - t0:.0f}s"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=8)
    a = ap.parse_args()
    PARTS.mkdir(parents=True, exist_ok=True)
    os.chdir(PARTS)                     # remote CRAM indexes are downloaded into the working folder
    fh.pe.windows()
    items = list(sources().items())
    items.sort(key=lambda x: not x[1].startswith("http"))   # slow remote ones first
    with mp.get_context("spawn").Pool(a.procs) as pool:
        for name, msg in pool.imap_unordered(one, items):
            print(name, msg, flush=True)
    rows = []
    for name, _ in items:
        f = PARTS / f"{name}.npy"
        if f.exists():
            h = np.load(f)
            rows.append(pl.DataFrame(dict(dataset=name, bin_lo=np.arange(h.size) * fh.BIN, n=h.astype(np.int64))))
    pl.concat(rows).write_parquet(fh.OUT / "fraghist_all.parquet")
    print(f"{len(rows)} of {len(items)} datasets merged", flush=True)


if __name__ == "__main__":
    main()

"""Test 1 — read depth.  Genotype the 52 test people at reduced read depth with the
package itself (vntrlen genotype, shipped GRCh38 models) and keep the calls for scoring.

Depth is reduced on the fly (vntrlen.extract, VNTRLEN_DOWNSAMPLE): a fixed share of read
pairs is kept, chosen by a hash of the read name, so no thinned CRAMs are written.  The
share for a person is target depth / that person's measured median depth, so every
person ends up at the same target depth.  "full" keeps every read (package baseline).

    python src/vntrlen/validation/run_depth.py [--depths full 20 15 10 5] [--people HG00096 ...]
-> validation/work/depth/<depth>/<sample>.tsv   (one row per repeat: genotypes.tsv columns)
   validation/work/depth/run_log.tsv
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
ROOT = PKG.parents[1]
WORK = HERE / "work"
os.environ.setdefault("VNTRLEN_HOME", str(WORK / "home"))
sys.path.insert(0, str(PKG))
from vntrlen import checks, download, extract, genotype, store  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
CRAM = ROOT / "data" / "Benchmark" / "cram"
BUNDLE = ROOT / "data" / "vntrlen_bundle" / "vntrlen-shipped-GRCh38-v1.tar.gz"
PIPE = ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work"
SEED = 1


def test_people() -> list[str]:
    s = pl.read_parquet(PIPE / "model" / "sample_split.parquet")
    return sorted(s.filter(pl.col("fold") == "test")["sample_id"])


def measured_depth(sid: str) -> float:
    return json.load(open(PIPE / "features" / f"{sid}.nuisance.json"))["depth_median"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--depths", nargs="+", default=["full", "20", "15", "10", "5"])
    ap.add_argument("--people", nargs="+")
    ap.add_argument("--workers", type=int, default=30)
    a = ap.parse_args()

    if not store.all_sets(checks.reference_fingerprint(REF)):
        download.install_bundle(str(BUNDLE))
    people = a.people or test_people()
    out = WORK / "depth"
    log = out / "run_log.tsv"
    out.mkdir(parents=True, exist_ok=True)
    if not log.exists():
        log.write_text("depth\tsample_id\tmeasured_depth\tfraction\tseconds\tstatus\n")

    for d in a.depths:                          # depth-major: each finished depth is usable on its own
        (out / d).mkdir(exist_ok=True)
        for sid in people:
            dest = out / d / f"{sid}.tsv"
            if dest.exists():
                continue
            md = measured_depth(sid)
            frac = 1.0 if d == "full" else min(1.0, float(d) / md)
            if frac < 1.0:
                os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{SEED}"
            else:
                os.environ.pop(extract.DOWNSAMPLE_ENV, None)
            t0, status = time.time(), "ok"
            try:
                run_dir = out / d / f"_{sid}"
                res = genotype.run(str(REF), None, [Sample(sid, alignment=str(CRAM / f"{sid}.cram"))],
                                   run_dir, None, a.workers, 8)
                res.write_csv(dest, separator="\t", float_precision=3)
                for f in run_dir.iterdir():
                    f.unlink()
                run_dir.rmdir()
            except Exception as exc:  # noqa: BLE001 - log and continue with the next person
                status = f"error:{type(exc).__name__}:{exc}"[:200]
            with open(log, "a") as fh:
                fh.write(f"{d}\t{sid}\t{md:.2f}\t{frac:.4f}\t{time.time() - t0:.0f}\t{status}\n")
            print(f"{time.strftime('%F %T')} depth={d} {sid} frac={frac:.3f} {status}", flush=True)


if __name__ == "__main__":
    main()

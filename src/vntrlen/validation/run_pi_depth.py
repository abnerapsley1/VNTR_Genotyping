"""Depth-aware check, steps B-C: genotype the 26 people of the 90% prediction-interval group
(sample_split fold 'val') at full depth, 20x, 15x, 10x and 5x with the shipped models, keeping
each call's interval before the conformal shift (VNTRLEN_KEEP_RAW).  Reads: the repeat-region
copies from fetch_pi_regions.py; a person is run as soon as their copy is indexed.  Thinning is
the depth test's (run_depth.py): a hash-chosen share of read pairs, target / measured depth.

    python src/vntrlen/validation/run_pi_depth.py [--workers 12]
-> validation/work/depth_pi/<depth>/<sample>.tsv, validation/work/depth_pi/run_log.tsv
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_depth as rd  # noqa: E402  (sets VNTRLEN_HOME, imports vntrlen)
from vntrlen import checks, download, extract, genotype, store  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402
import polars as pl  # noqa: E402

CRAM = rd.ROOT / "data" / "Benchmark" / "cram_pi"
DEPTHS = ["full", "20", "15", "10", "5"]


def pi_people() -> list[str]:
    s = pl.read_parquet(rd.PIPE / "model" / "sample_split.parquet")
    return sorted(s.filter(pl.col("fold") == "val")["sample_id"])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--reverse", action="store_true", help="take people in reverse order (a second runner)")
    a = ap.parse_args()
    os.environ[genotype.KEEP_RAW_ENV] = "1"
    if not store.all_sets(checks.reference_fingerprint(rd.REF)):
        download.install_bundle(str(rd.BUNDLE))
    out = rd.WORK / "depth_pi"
    out.mkdir(parents=True, exist_ok=True)
    log = out / "run_log.tsv"
    if not log.exists():
        log.write_text("depth\tsample_id\tmeasured_depth\tfraction\tseconds\tstatus\n")
    todo = pi_people()[::-1] if a.reverse else pi_people()
    while todo:
        ready = [p for p in todo if (CRAM / f"{p}.cram.crai").exists()]
        if not ready:
            time.sleep(120)
            continue
        sid = ready[0]
        todo.remove(sid)
        try:   # one runner per person: several runners can share the queue
            os.close(os.open(out / f".lock_{sid}", os.O_CREAT | os.O_EXCL))
        except FileExistsError:
            continue
        md = rd.measured_depth(sid)
        for d in DEPTHS:
            (out / d).mkdir(exist_ok=True)
            dest = out / d / f"{sid}.tsv"
            if dest.exists():
                continue
            frac = 1.0 if d == "full" else min(1.0, float(d) / md)
            if frac < 1.0:
                os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{rd.SEED}"
            else:
                os.environ.pop(extract.DOWNSAMPLE_ENV, None)
            t0, status = time.time(), "ok"
            try:
                run_dir = out / d / f"_{sid}"
                if run_dir.exists():   # left by an interrupted run
                    for f in run_dir.iterdir():
                        f.unlink()
                    run_dir.rmdir()
                res = genotype.run(str(rd.REF), None, [Sample(sid, alignment=str(CRAM / f"{sid}.cram"))],
                                   run_dir, None, a.workers, 8)
                res.write_csv(dest, separator="\t", float_precision=4)
                for f in run_dir.iterdir():
                    f.unlink()
                run_dir.rmdir()
            except Exception as exc:  # noqa: BLE001
                status = f"error:{type(exc).__name__}:{exc}"[:200]
            with open(log, "a") as fh:
                fh.write(f"{d}\t{sid}\t{md:.2f}\t{frac:.4f}\t{time.time() - t0:.0f}\t{status}\n")
            print(f"{time.strftime('%F %T')} depth={d} {sid} frac={frac:.3f} {status}", flush=True)


if __name__ == "__main__":
    main()

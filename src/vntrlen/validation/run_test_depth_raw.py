"""Depth-aware check, step G inputs: the 52 test people at 5x, 10x, 15x and 20x again, this time
keeping each call's interval before the conformal shift (VNTRLEN_KEEP_RAW), which the first depth
test (run_depth.py) did not write.  Same thinning (hash of read name, seed 1) and models, so the
estimates are those of the first depth test.  Full depth needs no re-run: there the depth-aware
check was off and the intervals are the shipped ones (step D reproduced them exactly).
Step E2 (stable-repeat dial, 2026-12-23) holds stable repeats at full depth too, so full depth is
now also run (--depths full).  The check is always off here (depth_check=False); step G applies it.

Depth-major (5x first); several runners can share the queue (one lock file per depth x person).

    python src/vntrlen/validation/run_test_depth_raw.py [--workers 14] [--reverse] [--depths full 5 10 15 20]
-> validation/work/depth_raw/<depth>/<sample>.tsv, run_log.tsv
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

DEPTHS = ["5", "10", "15", "20"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--reverse", action="store_true", help="take people in reverse order (a second runner)")
    ap.add_argument("--depths", nargs="+", default=DEPTHS)
    a = ap.parse_args()
    os.environ[genotype.KEEP_RAW_ENV] = "1"
    if not store.all_sets(checks.reference_fingerprint(rd.REF)):
        download.install_bundle(str(rd.BUNDLE))
    out = rd.WORK / "depth_raw"
    out.mkdir(parents=True, exist_ok=True)
    log = out / "run_log.tsv"
    if not log.exists():
        log.write_text("depth\tsample_id\tmeasured_depth\tfraction\tseconds\tstatus\n")
    people = rd.test_people()[::-1] if a.reverse else rd.test_people()
    for d in a.depths:
        (out / d).mkdir(exist_ok=True)
        for sid in people:
            dest = out / d / f"{sid}.tsv"
            try:
                os.close(os.open(out / d / f".lock_{sid}", os.O_CREAT | os.O_EXCL))
            except FileExistsError:
                continue
            if dest.exists():
                continue
            md = rd.measured_depth(sid)
            frac = 1.0 if d == "full" else min(1.0, float(d) / md)
            if frac < 1.0:
                os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{rd.SEED}"
            else:
                os.environ.pop(extract.DOWNSAMPLE_ENV, None)
            t0, status = time.time(), "ok"
            try:
                run_dir = out / d / f"_{sid}"
                if run_dir.exists():
                    for f in run_dir.iterdir():
                        f.unlink()
                    run_dir.rmdir()
                res = genotype.run(str(rd.REF), None, [Sample(sid, alignment=str(rd.CRAM / f"{sid}.cram"))],
                                   run_dir, None, a.workers, 8, depth_check=False)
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

"""vntrlen on the pilot people's real and simulated CRAMs, with its own isolated model store
(VNTRLEN_HOME = work/simulation/home; the shipped bundle installed there), so the user's store is untouched.

  full   default settings (depth-aware check and mismatch check on), as `vntrlen genotype` does; the
         per-repeat signals and the sample profile are dumped (VNTRLEN_DUMP_FEATURES) for the
         signal comparison.
  thin   20/15/10/5x by vntrlen's hash thinning (VNTRLEN_DOWNSAMPLE, seed 1; share = target / the
         CRAM's own measured median depth), check off but raw intervals kept, exactly as the real
         depth test's run_test_depth_raw.py; the depth check is applied at scoring
         (score_robustness_depthcheck's way).

    python genotype_runs.py full real HG00514 ...           (vntrlen env python)
    python genotype_runs.py full standard HG00514 ...       (simulated, tag 'standard')
    python genotype_runs.py thin standard HG00514 ... [--depths 20 15 10 5]
-> work/simulation/vntrlen/<cond>/<depth>/<sample>.tsv  (+ <sample>.run_info.json for full)
   work/simulation/features/<cond>/<sample>.*.features.parquet / .nuisance.json
   work/simulation/vntrlen/run_log.tsv
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

from common import BUNDLE, CRAM, PKG, REF, WORK

os.environ["VNTRLEN_HOME"] = str(WORK / "home")
sys.path.insert(0, str(PKG))
from vntrlen import checks, download, extract, genotype, store  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

OUT = WORK / "vntrlen"
SEED = 1


def cram_of(cond: str, sid: str) -> Path:
    return CRAM / f"{sid}.cram" if cond == "real" else WORK / "cram" / cond / f"{sid}.cram"


def measured_depth(cond: str, sid: str) -> float:
    """The median depth vntrlen measured on this CRAM at full depth (from the full run's profile)."""
    f = sorted((WORK / "features" / cond).glob(f"{sid}.*.nuisance.json"))
    if not f:
        raise SystemExit(f"run 'full {cond} {sid}' first (its measured depth sets the thinning share)")
    return json.loads(f[0].read_text())["depth_median"]


def one(mode: str, cond: str, sid: str, depth: str, workers: int) -> None:
    dest = OUT / cond / depth / f"{sid}.tsv"
    if dest.exists():
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    run_dir = OUT / cond / depth / f"_{sid}"
    shutil.rmtree(run_dir, ignore_errors=True)
    os.environ.pop(extract.DOWNSAMPLE_ENV, None)
    os.environ.pop(genotype.KEEP_RAW_ENV, None)
    os.environ.pop(genotype.DUMP_FEATURES_ENV, None)
    frac, kw = 1.0, {}
    if mode == "full":
        os.environ[genotype.DUMP_FEATURES_ENV] = str(WORK / "features" / cond)
    else:
        frac = min(1.0, float(depth) / measured_depth(cond, sid))
        os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{SEED}"
        os.environ[genotype.KEEP_RAW_ENV] = "1"
        kw = dict(depth_check=False)
    t0, status = time.time(), "ok"
    try:
        res = genotype.run(str(REF), None, [Sample(sid, alignment=str(cram_of(cond, sid)))], run_dir, None,
                           workers, 8, **kw)
        res.write_csv(dest, separator="\t", float_precision=4)
        if mode == "full":
            shutil.copy(run_dir / "run_info.json", OUT / cond / depth / f"{sid}.run_info.json")
        shutil.rmtree(run_dir)
    except Exception as exc:  # noqa: BLE001
        status = f"error:{type(exc).__name__}:{exc}"[:300]
    log = OUT / "run_log.tsv"
    if not log.exists():
        log.write_text("mode\tcond\tdepth\tsample\tfraction\tseconds\tstatus\n")
    with open(log, "a") as fh:
        fh.write(f"{mode}\t{cond}\t{depth}\t{sid}\t{frac:.4f}\t{time.time() - t0:.0f}\t{status}\n")
    print(f"{time.strftime('%F %T')} {mode} {cond} {depth} {sid} frac={frac:.3f} {status}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["full", "thin"])
    ap.add_argument("cond", help="'real' or a simulation tag (e.g. standard)")
    ap.add_argument("people", nargs="+")
    ap.add_argument("--depths", nargs="+", default=["20", "15", "10", "5"])
    ap.add_argument("--workers", type=int, default=24)
    a = ap.parse_args()
    if not store.all_sets(checks.reference_fingerprint(REF)):
        download.install_bundle(str(BUNDLE))
    for sid in a.people:
        for d in (["full"] if a.mode == "full" else a.depths):
            one(a.mode, a.cond, sid, d, a.workers)


if __name__ == "__main__":
    main()

"""Phase 1b (docs/variable_decomposition_plan.md): vntrlen's per-repeat signals on the kept real
platform read copies (run_platform.py DATASETS; work/platform/reads/keep/).  The platform runs kept
only the calls, not the signals, so vntrlen is run again here with VNTRLEN_DUMP_FEATURES on, default
settings, the isolated model store of phase 1 (work/simulation/home).  Nothing existing is changed.

    python platform_features.py [A0 A1 ...] [--workers 16]          (vntrlen env python)
-> work/simulation/compare/platform/features/<id>/<person>.*.features.parquet (+ nuisance.json)
   work/simulation/compare/platform/vntrlen/<id>.tsv (calls; should equal work/platform/<id>.tsv)
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import PKG, REF, WORK  # noqa: E402

os.environ["VNTRLEN_HOME"] = str(WORK / "home")
sys.path.insert(0, str(PKG))
from vntrlen import genotype  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

PEOPLE = {"A0": "HG002", "A1": "HG002", "A2": "HG002", "A3": "HG002", "D": "HG002", "F": "HG002",
          "C0": "HG005", "C1": "HG005", "C2": "HG005", "C3": "HG005", "E": "HG005", "G": "HG00514"}
KEEP = PKG / "validation" / "work" / "platform" / "reads" / "keep"
OUT = WORK / "compare" / "platform"


def reads_of(did: str) -> Path:
    for ext in ("cram", "bam"):
        p = KEEP / f"{did}.{ext}"
        if p.exists():
            return p
    raise FileNotFoundError(did)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="*", default=list(PEOPLE))
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()
    for did in a.ids:
        dest = OUT / "vntrlen" / f"{did}.tsv"
        if dest.exists():
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        fdir = OUT / "features" / did
        fdir.mkdir(parents=True, exist_ok=True)
        os.environ[genotype.DUMP_FEATURES_ENV] = str(fdir)
        run_dir = OUT / "vntrlen" / f"_{did}"
        shutil.rmtree(run_dir, ignore_errors=True)
        t0, status = time.time(), "ok"
        try:
            res = genotype.run(str(REF), None, [Sample(PEOPLE[did], alignment=str(reads_of(did)))], run_dir,
                               None, a.workers, 8)
            res.write_csv(dest, separator="\t", float_precision=4)
            shutil.copy(run_dir / "run_info.json", OUT / "vntrlen" / f"{did}.run_info.json")
            shutil.rmtree(run_dir)
        except Exception as exc:  # noqa: BLE001
            status = f"error:{type(exc).__name__}:{exc}"[:300]
        print(f"{time.strftime('%F %T')} {did} {time.time() - t0:.0f}s {status}", flush=True)


if __name__ == "__main__":
    main()

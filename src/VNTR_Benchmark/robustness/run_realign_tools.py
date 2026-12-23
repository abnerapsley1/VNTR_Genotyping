"""The 'realigned by vntrlen' condition for GangSTR: a test person's original CRAM realigned by vntrlen's own
realignment step, exactly as src/vntrlen/validation/run_realign.py (align.realign_sample(sample, REF,
dir, threads, True, REF)), then GangSTR with run_gangstr.py settings on the realigned CRAM (the person's
original chunk count).  danbing-tk: n/a (alignment-free).  The realigned CRAM is deleted afterwards.

    python run_realign_tools.py [HG00099] [--threads 20] [--jobs 8]
-> work/robustness/gangstr/aligners/realigned/<sample>.tsv
"""
from __future__ import annotations

import argparse
import os
import time
from pathlib import Path

from common import CRAM, REF, ROOT, W, bam_read_group_sample, infer_sex, log, run_gangstr

VAL = ROOT / "src" / "vntrlen" / "validation"
os.environ.setdefault("VNTRLEN_HOME", str(VAL / "work" / "home"))
from vntrlen import align  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="*", default=["HG00099"])
    ap.add_argument("--threads", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    for sid in a.people:
        dest = W / "gangstr" / "aligners" / "realigned" / f"{sid}.tsv"
        if dest.exists():
            continue
        t0 = time.time()
        aln = align.realign_sample(Sample(sid, alignment=str(CRAM / f"{sid}.cram")), REF,
                                   W / "aligners" / "realigned", a.threads, True, str(REF))
        log(f"realign {sid}: {(time.time() - t0) / 60:.0f} min -> {aln}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        n = run_gangstr(Path(aln), sid, infer_sex(str(aln)), dest, a.jobs,
                        read_group_sample=bam_read_group_sample(str(aln)) or sid)
        log(f"realign {sid}: gangstr {n:,} records")
        for f in (Path(aln), Path(f"{aln}.crai")):
            f.unlink(missing_ok=True)


if __name__ == "__main__":
    main()

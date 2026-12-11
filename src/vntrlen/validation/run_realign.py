"""Check of --realign.  A test person's original 1000 Genomes CRAM is realigned by vntrlen's own
realignment step (the same steps an hg19 or CHM13 file goes through: reads taken from the file,
aligned with BWA-MEM, duplicates marked) and genotyped; the calls are then compared with the
original alignment's and with the long-read truth (score.py realign).

    python src/vntrlen/validation/run_realign.py HG00099 [--threads 30] [--keep]
-> validation/work/realign/realigned/<sample>.tsv, validation/work/realign/run_log.tsv
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
ROOT = PKG.parents[1]
WORK = HERE / "work"
os.environ.setdefault("VNTRLEN_HOME", str(WORK / "home"))
sys.path.insert(0, str(PKG))
from vntrlen import align, genotype  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
CRAM = ROOT / "data" / "Benchmark" / "cram"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="+")
    ap.add_argument("--threads", type=int, default=30)
    ap.add_argument("--keep", action="store_true", help="keep the realigned CRAM")
    a = ap.parse_args()
    out = WORK / "realign"
    (out / "realigned").mkdir(parents=True, exist_ok=True)
    log = out / "run_log.tsv"
    if not log.exists():
        log.write_text("sample\trealign_s\tgenotype_s\tstatus\n")
    for sid in a.people:
        t0, t1, status = time.time(), None, "ok"
        try:
            smp = Sample(sid, alignment=str(CRAM / f"{sid}.cram"))
            aln = align.realign_sample(smp, REF, out / "alignments", a.threads, True, str(REF))
            t1 = time.time()
            run_dir = out / f"_{sid}"
            res = genotype.run(str(REF), None, [Sample(sid, alignment=aln)], run_dir, None, a.threads, 8)
            res.write_csv(out / "realigned" / f"{sid}.tsv", separator="\t", float_precision=3)
            if not a.keep:
                for f in (Path(aln), Path(f"{aln}.crai")):
                    f.unlink(missing_ok=True)
        except Exception as exc:  # noqa: BLE001
            status = f"error:{type(exc).__name__}:{exc}"[:300]
        t2 = time.time()
        with open(log, "a") as fh:
            fh.write(f"{sid}\t{(t1 or t2) - t0:.0f}\t{t2 - (t1 or t2):.0f}\t{status}\n")
        print(f"{time.strftime('%F %T')} realign {sid} {status}", flush=True)


if __name__ == "__main__":
    main()

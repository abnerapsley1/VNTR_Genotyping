"""Phase 1 driver for the tuned simulator (attempt 3 settings), one person after another:
  learn models -> NEAT with real-level uniform errors (simulate.py --error-rate) + align  [tag <raw>]
  -> fragments touching repeats (repeat_dropout.py collect)
  -> sequence-dependent errors in repeats, changed pairs re-aligned (context_errors.py apply, HG00514's
     learned settings, no extra uniform errors: NEAT already added them)                [tag <out>]
  -> vntrlen full -> GangSTR full -> danbing-tk full + 20/15/10/5x -> GangSTR 20/15/10/5x -> vntrlen 20/15/10/5x
  -> delete the intermediates that are no longer needed (raw CRAM, split CRAMs; FASTQ after danbing-tk)

    python run_pilot_tuned.py HG01167 HG03704 ... [--threads 16] [--raw neat3] [--out tuned]
Each step skips work already done, so the driver can be restarted.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORK = HERE.parent / "work" / "simulation"
ENV = {"sim": "/data/miniconda3/envs/sim/bin/python", "vntrlen": "/data/miniconda3/envs/vntrlen/bin/python",
       "bench": "/data/miniconda3/envs/vntr_benchmark/bin/python"}
ERROR_RATE = "0.002"
PARAMS = "HG00514"


def step(env: str, *args: str) -> None:
    t0 = time.time()
    print(f"{time.strftime('%F %T')} start {' '.join(args)}", flush=True)
    r = subprocess.run([ENV[env], *args], cwd=HERE)
    print(f"{time.strftime('%F %T')} end ({r.returncode}) {' '.join(args)} {time.time() - t0:.0f}s", flush=True)
    if r.returncode:
        raise SystemExit(f"step failed: {args}")


def wait_truth(sid: str) -> None:
    """The fragments step needs the person's two haplotype alignments (truth.py run, running separately)."""
    while not all((WORK / "truth" / f"{sid}.{h}.bam.bai").exists() for h in (0, 1)):
        print(f"{time.strftime('%F %T')} waiting for {sid}'s haplotype alignments (truth.py)", flush=True)
        time.sleep(600)


def rm(p: Path) -> None:
    if p.is_dir():
        shutil.rmtree(p)
    elif p.exists():
        p.unlink()
    print(f"{time.strftime('%F %T')} deleted {p}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="+")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--raw", default="neat3")
    ap.add_argument("--out", default="tuned")
    a = ap.parse_args()
    t = str(a.threads)
    for sid in a.people:
        step("sim", "learn_models.py", sid)
        if not (WORK / "cram" / a.out / f"{sid}.cram.crai").exists():
            step("vntrlen", "simulate.py", sid, "--k", "1.0", "--threads", t, "--tag", a.raw,
                 "--error-rate", ERROR_RATE)
            wait_truth(sid)
            if not (WORK / "dropout" / a.raw / f"{sid}.fragment_repeats.parquet").exists():
                step("vntrlen", "repeat_dropout.py", "collect", sid, "--tag", a.raw, "--workers", "10")
            step("vntrlen", "context_errors.py", "apply", sid, "--tag", a.raw, "--params", PARAMS, "--base", "0",
                 "--out", a.out, "--threads", t)
        for p in (WORK / "cram" / a.raw / f"{sid}.cram", WORK / "cram" / a.raw / f"{sid}.cram.crai",
                  *[WORK / "context" / a.out / sid / f for f in ("rest.cram", "touch.cram", "touch_new.bam",
                                                                  "touch_new.bam.bai")]):
            rm(p)
        step("vntrlen", "genotype_runs.py", "full", a.out, sid, "--workers", t)
        step("bench", "tools.py", "gangstr", a.out, sid, "--depths", "full", "--jobs", "8")
        step("bench", "tools.py", "danbing", a.out, sid, "--depths", "full", "20", "15", "10", "5")
        rm(WORK / "reads" / a.raw / sid)
        step("bench", "tools.py", "gangstr", a.out, sid, "--depths", "20", "15", "10", "5", "--jobs", "8")
        step("vntrlen", "genotype_runs.py", "thin", a.out, sid, "--workers", t)


if __name__ == "__main__":
    main()

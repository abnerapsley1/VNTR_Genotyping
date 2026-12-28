"""Phase 1 driver for the tuned simulator (attempt 4 settings by default; --mutator context = attempt 3):
  learn models -> NEAT with real-level uniform errors (simulate.py --error-rate)          [tag <raw>, FASTQ]
  -> sequence-dependent errors in repeats added to the FASTQ (context_errors.py mutate, HG00514's learned
     settings, no extra uniform errors: NEAT already added them)                          [tag <out>, FASTQ]
  -> BWA as vntrlen does (simulate.py, align only)
  -> vntrlen full -> GangSTR full -> danbing-tk full + 20/15/10/5x -> GangSTR 20/15/10/5x -> vntrlen 20/15/10/5x
  -> delete the FASTQ once no longer needed (raw after the errors are added; tuned after danbing-tk)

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
    ap.add_argument("--mutator", choices=["seq", "context"], default="seq",
                    help="seq = seq_errors.py (attempt 4), context = context_errors.py (attempt 3)")
    a = ap.parse_args()
    t = str(a.threads)
    for sid in a.people:
        step("sim", "learn_models.py", sid)
        if not (WORK / "cram" / a.out / f"{sid}.cram.crai").exists():
            done = [WORK / "reads" / a.out / sid / f for f in ("context.json", "seq_errors.json")]
            if not any(f.exists() for f in done):
                step("vntrlen", "simulate.py", sid, "--k", "1.0", "--threads", t, "--tag", a.raw,
                     "--error-rate", ERROR_RATE, "--no-align")
                wait_truth(sid)
                if a.mutator == "seq":      # attempt 4: G-quadruplex pair loss + errors in repeat-like stretches
                    step("vntrlen", "seq_errors.py", "mutate", sid, "--tag", a.raw, "--params", PARAMS,
                         "--composition", PARAMS, "--base", "0", "--out", a.out, "--workers", "6")
                else:                       # attempt 3: errors in catalogue repeats only
                    step("vntrlen", "context_errors.py", "mutate", sid, "--tag", a.raw, "--params", PARAMS,
                         "--base", "0", "--out", a.out)
            rm(WORK / "reads" / a.raw / sid)
            step("vntrlen", "simulate.py", sid, "--k", "1.0", "--threads", t, "--tag", a.out)   # align only
        step("vntrlen", "genotype_runs.py", "full", a.out, sid, "--workers", t)
        step("bench", "tools.py", "gangstr", a.out, sid, "--depths", "full", "--jobs", "8")
        step("bench", "tools.py", "danbing", a.out, sid, "--depths", "full", "20", "15", "10", "5")
        rm(WORK / "reads" / a.out / sid)
        step("bench", "tools.py", "gangstr", a.out, sid, "--depths", "20", "15", "10", "5", "--jobs", "8")
        step("vntrlen", "genotype_runs.py", "thin", a.out, sid, "--workers", t)

if __name__ == "__main__":
    main()

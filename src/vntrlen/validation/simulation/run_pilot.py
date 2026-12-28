"""Phase 1 driver: for each person in turn, every step on the simulated standard data (each step skips
work already done, so the driver can be restarted):
  learn models -> simulate both copies + align (simulate.py) -> vntrlen full (genotype_runs.py)
  -> GangSTR full (tools.py) -> danbing-tk full + 20/15/10/5x (tools.py) -> GangSTR 20/15/10/5x
  -> vntrlen 20/15/10/5x (genotype_runs.py thin)

    python run_pilot.py HG00128 HG02818 ... [--threads 24]
Uses each env's own python (sim / vntrlen / vntr_benchmark).  Log: one line per step to stdout.
"""
from __future__ import annotations

import argparse
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENV = {"sim": "/data/miniconda3/envs/sim/bin/python", "vntrlen": "/data/miniconda3/envs/vntrlen/bin/python",
       "bench": "/data/miniconda3/envs/vntr_benchmark/bin/python"}


def step(env: str, *args: str) -> None:
    t0 = time.time()
    print(f"{time.strftime('%F %T')} start {' '.join(args)}", flush=True)
    r = subprocess.run([ENV[env], *args], cwd=HERE)
    print(f"{time.strftime('%F %T')} end ({r.returncode}) {' '.join(args)} {time.time() - t0:.0f}s", flush=True)
    if r.returncode:
        raise SystemExit(f"step failed: {args}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="+")
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--tag", default="standard")
    a = ap.parse_args()
    t = str(a.threads)
    for sid in a.people:
        step("sim", "learn_models.py", sid)
        step("vntrlen", "simulate.py", sid, "--k", "1.0", "--threads", t, "--tag", a.tag)
        step("vntrlen", "genotype_runs.py", "full", a.tag, sid, "--workers", t)
        step("bench", "tools.py", "gangstr", a.tag, sid, "--depths", "full", "--jobs", "8")
        step("bench", "tools.py", "danbing", a.tag, sid, "--depths", "full", "20", "15", "10", "5")
        step("bench", "tools.py", "gangstr", a.tag, sid, "--depths", "20", "15", "10", "5", "--jobs", "8")
        step("vntrlen", "genotype_runs.py", "thin", a.tag, sid, "--workers", t)


if __name__ == "__main__":
    main()

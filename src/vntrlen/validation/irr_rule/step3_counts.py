"""Plan 10b-4 step 3: in-repeat-read counts (shipped rule + kcov cut-offs) for every person the retrain and its
scoring need, in one pass per person (count_multi.py):

  train   212 training people, full depth.  35 from data/Benchmark/cram (also step 2's separation check); the other
          177 downloaded one at a time
          from the public 1000 Genomes AWS mirror (URL: research config/samples.tsv), counted, deleted.
  pi      26 interval-group people (data/Benchmark/cram_pi), full + 20/15/10/5x (vntrlen's thinning, seed 1 --
          the same reads as the cached signals used for interval calibration and the depth check)
  test    52 test people (data/Benchmark/cram), full + 20/15/10/5x

    python step3_counts.py local  [--workers 8]            the 35 local training people, pi, then test
    python step3_counts.py remote [--workers 8 --dl 2]     the 177 remote training people
-> src/vntrlen/validation/work/irr_rule/step3/<kind>/<sid>.<depth>.parquet
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import count_multi as cm  # noqa: E402
import jobs as J  # noqa: E402

ROOT = J.ROOT
OUT = J.VAL / "work" / "irr_rule" / "step3"
RESEARCH = ROOT / "src" / "VNTR_AbsoluteGenotyping"
CRAM_PI = ROOT / "data" / "Benchmark" / "cram_pi"
DL = Path(os.environ.get("IRR_DL", "/tmp/claude-1269393050/s/235247450906/scratchpad/irr_dl"))
DEPTHS = {"20": 20.0, "15": 15.0, "10": 10.0, "5": 5.0}


def split() -> dict[str, list[str]]:
    import polars as pl
    s = pl.read_parquet(RESEARCH / "work" / "model" / "sample_split.parquet")
    return {f: sorted(s.filter(pl.col("fold") == f)["sample_id"]) for f in ("train", "val", "test")}


def depth(sid: str) -> float:
    return json.load(open(RESEARCH / "work" / "features" / f"{sid}.nuisance.json"))["depth_median"]


def filters(sid: str, thinned: bool) -> list[tuple[str, float, int]]:
    f = [("full", 1.0, 1)]
    if thinned:
        d = depth(sid)
        f += [(k, min(1.0, v / d), 1) for k, v in DEPTHS.items()]   # as robust_retrain common.condition_file
    return f


def _done(kind: str, sid: str, fl) -> bool:
    return all((OUT / kind / f"{sid}.{nm}.parquet").exists() for nm, _, _ in fl)


def count(kind: str, sid: str, aln: Path, thinned: bool, workers: int) -> None:
    fl = filters(sid, thinned)
    if _done(kind, sid, fl):
        return
    t0 = time.time()
    cm.run(str(aln), OUT / kind, sid, fl, workers)
    with open(OUT / "log.tsv", "a") as fh:
        fh.write(f"{kind}\t{sid}\t{len(fl)}\t{(time.time() - t0) / 60:.1f}\t{time.strftime('%F %T')}\n")


def local(workers: int) -> None:
    sp = split()
    for sid in sp["train"]:                 # the 35 training people with a local CRAM (full depth only); first,
        if (J.CRAM / f"{sid}.cram").exists():   # as they are also step 2's design data for choosing the cut-off
            count("train", sid, J.CRAM / f"{sid}.cram", False, workers)
    for sid in sp["val"]:
        count("pi", sid, CRAM_PI / f"{sid}.cram", True, workers)
    for sid in sp["test"]:
        count("test", sid, J.CRAM / f"{sid}.cram", True, workers)


def urls() -> dict[str, str]:
    out = {}
    for line in open(RESEARCH / "config" / "samples.tsv"):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) > 3 and f[3].startswith("http"):
            out[f[0]] = f[3]
    return out


def remote(workers: int, n_dl: int) -> None:
    sp = split()
    u = urls()
    todo = [s for s in sp["train"] if not (J.CRAM / f"{s}.cram").exists()
            and not (OUT / "train" / f"{s}.full.parquet").exists()]
    DL.mkdir(parents=True, exist_ok=True)
    ready: list[str] = []
    lock = threading.Lock()
    sem = threading.Semaphore(n_dl)

    def fetch(sid):
        with sem:
            d = DL / sid
            d.mkdir(exist_ok=True)
            t = time.time()
            r = subprocess.run(f"curl -sS --retry 5 -o {d}/x.cram {u[sid]} && curl -sS --retry 5 -o {d}/x.cram.crai "
                               f"{u[sid]}.crai", shell=True)
            with open(OUT / "download_log.tsv", "a") as fh:
                fh.write(f"{sid}\t{r.returncode}\t{(d / 'x.cram').stat().st_size / 1e9 if (d / 'x.cram').exists() else 0:.1f}"
                         f"\t{(time.time() - t) / 60:.1f}\t{time.strftime('%F %T')}\n")
            with lock:
                ready.append(sid if r.returncode == 0 else f"!{sid}")
            # wait until the counter has taken it (keeps at most n_dl + 1 files on disk)
            while d.exists():
                time.sleep(10)

    threads = [threading.Thread(target=fetch, args=(s,), daemon=True) for s in todo]
    started = 0
    for th in threads[:n_dl + 1]:
        th.start()
        started += 1
    done = 0
    while done < len(todo):
        with lock:
            sid = ready.pop(0) if ready else None
        if sid is None:
            time.sleep(5)
            continue
        if sid.startswith("!"):
            sid = sid[1:]
            print(f"download failed: {sid}", flush=True)
        else:
            count("train", sid, DL / sid / "x.cram", False, workers)
        subprocess.run(["rm", "-rf", str(DL / sid)])
        done += 1
        if started < len(threads):
            threads[started].start()
            started += 1
        print(f"[{time.strftime('%H:%M')}] remote {done}/{len(todo)} {sid}", flush=True)


def test_reverse(workers: int) -> None:
    """A second local runner: the test people from the end of the list (meets local() in the middle)."""
    for sid in reversed(split()["test"]):
        count("test", sid, J.CRAM / f"{sid}.cram", True, workers)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["local", "remote", "test_reverse"])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--dl", type=int, default=2)
    a = ap.parse_args()
    (OUT).mkdir(parents=True, exist_ok=True)
    {"local": lambda: local(a.workers), "remote": lambda: remote(a.workers, a.dl),
     "test_reverse": lambda: test_reverse(a.workers)}[a.what]()


if __name__ == "__main__":
    main()

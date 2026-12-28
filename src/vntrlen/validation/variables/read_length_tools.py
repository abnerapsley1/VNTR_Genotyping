"""Variable decomposition, section 4 (read length): GangSTR and danbing-tk on the same copies as vntrlen
(read_length.py).  Run in the vntr_benchmark environment; helpers from src/VNTR_Benchmark/robustness/common.py.

  gangstr   on each condition's CRAM in work/variables/read_length/reads/<sample>/ (the copies vntrlen
            genotyped; arm-(b) twins thinned from rl150 by the same read-name hash, seed 1), as the depth
            test ran it: region BAM (repeats +/- 20 kb, common.thin_to_bams), run_gangstr.py settings, the
            person's original chunk count, read length and fragment size estimated by GangSTR from the BAM.
            -> work/variables/read_length/gangstr/<cond>/<sample>.tsv
  danbing   alignment-free, so on the whole genome as the depth test (run_depth_tools.danbing): the person's
            CRAM as name-collated FASTQ, one pass through fqroute into one FIFO per copy: rl126/rl100/rl75 (every
            read cut from its 3' end) and rl150_d126/d100/d75 (uncut, read pairs kept by the hash at L/150).
            No-change control (rl150) = the original full-depth run (work/danbing/align_290/<sample>.tr.kmers;
            byte-identical when rerun, robustness PROGRESS.md 2026-12-21).
            -> work/variables/read_length/danbing/<cond>/<sample>.tr.kmers (+ .depth.json, .done)

    python read_length_tools.py gangstr --people HG00099 [--jobs 16]
    python read_length_tools.py danbing [--people ...]
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark" / "robustness"))
from common import (CRAM, DANBING, REF, RPGG, SAMTOOLS, bam_read_group_sample, infer_sex, log,  # noqa: E402
                    run_gangstr, sh, thin_to_bams, write_json)

WORK = HERE.parent / "work" / "variables" / "read_length"
FQROUTE = WORK / "fqroute"
MEMBUF = ROOT / "src" / "VNTR_Benchmark" / "robustness" / "membuf"
DB_ORIG = ROOT / "src" / "VNTR_Benchmark" / "work" / "danbing" / "align_290"
LEVELS = [126, 100, 75]
FULL = 150
SEED = 1


def conditions() -> dict[str, tuple[str, float]]:
    c = {"orig": ("orig.cram", 1.0), f"rl{FULL}": (f"rl{FULL}.cram", 1.0)}
    c.update({f"rl{L}": (f"rl{L}.cram", 1.0) for L in LEVELS})
    c.update({f"rl{FULL}_d{L}": (f"rl{FULL}.cram", L / FULL) for L in LEVELS})
    return c


def gangstr(sid: str, jobs: int) -> None:
    rd = WORK / "reads" / sid
    conds = conditions()
    todo = {c: v for c, v in conds.items() if not (WORK / "gangstr" / c / f"{sid}.tsv").exists()}
    if not todo:
        return
    sex = infer_sex(str(CRAM / f"{sid}.cram"))
    tmp = Path("/dev/shm/vntrlen_rl_gs") / sid
    by_cram: dict[str, dict[str, float]] = {}
    for c, (cram, frac) in todo.items():
        by_cram.setdefault(cram, {})[c] = frac
    for cram, fracs in by_cram.items():
        t0 = time.time()
        thin_to_bams(str(rd / cram), fracs, tmp)
        rgs = bam_read_group_sample(str(rd / cram)) or sid
        for c in fracs:
            dest = WORK / "gangstr" / c / f"{sid}.tsv"
            dest.parent.mkdir(parents=True, exist_ok=True)
            n = run_gangstr(tmp / f"{c}.bam", sid, sex, dest, jobs, read_group_sample=rgs)
            log(f"gangstr {c} {sid} sex={sex} {n:,} records")
            for f in tmp.glob(f"{c}.bam*"):
                f.unlink()
        log(f"gangstr {sid} {cram} done in {time.time() - t0:.0f}s")
    shutil.rmtree(tmp, ignore_errors=True)


# danbing-tk threads per copy (scaled by bases, as run_depth_tools.THREADS)
DB_THREADS = {"rl126": 7, "rl100": 6, "rl75": 5, "rl150_d126": 7, "rl150_d100": 6, "rl150_d75": 5}


def danbing(sid: str) -> None:
    routes = {f"rl{L}": (L, 1.0) for L in LEVELS}
    routes.update({f"rl{FULL}_d{L}": (0, L / FULL) for L in LEVELS})
    out = {c: WORK / "danbing" / c / sid for c in routes}
    todo = [c for c in routes if not Path(f"{out[c]}.done").exists()]
    if not todo:
        return
    t0 = time.time()
    tmp = Path("/dev/shm/vntrlen_rl_db")
    tmp.mkdir(parents=True, exist_ok=True)
    fifo = {}
    for c in todo:
        out[c].parent.mkdir(parents=True, exist_ok=True)
        fifo[c] = tmp / f"{sid}.{c}.fq"
        fifo[c].unlink(missing_ok=True)
        os.mkfifo(fifo[c])
    procs = [subprocess.Popen(["bash", "-c", f"{MEMBUF} 4 < {fifo[c]} | nice -n 10 {DANBING} -gc 85 3 -kf 4 1 -cth 45 -k 21 "
                               f"-qs {RPGG} -fq /dev/stdin -p {DB_THREADS[c]} -o {out[c]} > /dev/null 2> {out[c]}.log"],
                              start_new_session=True) for c in todo]
    args = " ".join(f"{routes[c][0]} {routes[c][1]!r} {fifo[c]}" for c in todo)
    try:
        sh(f"{SAMTOOLS} collate -f -r 2000000 -@2 -u -O --reference {REF} {CRAM / (sid + '.cram')} {tmp / sid} | "
           f"{SAMTOOLS} fastq -n - 2>/dev/null | {FQROUTE} {SEED} {args}")
        for p in procs:
            if p.wait() != 0:
                raise RuntimeError(f"danbing-tk failed for {sid}")
    except Exception:
        for p in procs:
            try:
                os.killpg(p.pid, 15)
            except ProcessLookupError:
                pass
        for f in tmp.glob(f"{sid}*"):
            f.unlink()
        raise
    # depth: danbing's bias-corrected dosage divides the repeat's k-mer counts and the invariant k-mers'
    # counts by the same depth, so the depth value cancels; recorded for completeness (original x share of bases)
    for c in todo:
        fifo[c].unlink()
        L, frac = routes[c]
        share = (L / FULL) if L else frac
        write_json(Path(f"{out[c]}.depth.json"), dict(cut_to=L or FULL, fraction=frac, share_of_bases=share,
                                                      depth_mean=float(share), note="depth cancels in the "
                                                      "bias-corrected dosage; value = share of the original bases"))
        Path(f"{out[c]}.done").write_text(f"{time.time() - t0:.0f}\n")
    log(f"danbing {sid} {','.join(todo)} done in {time.time() - t0:.0f}s")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("tool", choices=["gangstr", "danbing"])
    ap.add_argument("--people", nargs="+")
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args()
    if a.tool == "danbing":
        from run_depth_tools import danbing_people
        people = a.people or danbing_people()
    else:
        people = a.people
    failed = False
    for sid in people:
        try:
            gangstr(sid, a.jobs) if a.tool == "gangstr" else danbing(sid)
        except Exception as exc:  # noqa: BLE001
            log(f"{a.tool} {sid} FAILED: {exc}")
            failed = True
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()

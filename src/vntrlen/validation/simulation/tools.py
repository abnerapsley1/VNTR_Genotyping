"""GangSTR and danbing-tk on simulated reads, exactly as the real depth test ran them
(src/VNTR_Benchmark/robustness/run_depth_tools.py; its helpers in robustness/common.py are reused,
nothing there is changed).

  gangstr  region BAM (repeats +/- 20 kb) of the simulated CRAM, thinned by vntrlen's rule (crcthin_bam,
           seed 1; share = target / the depth vntrlen measured on that CRAM; 'full' keeps all), then
           GangSTR with run_gangstr.py settings and the person's original chunk count.
  danbing  the simulated FASTQ (both copies) interleaved, read names without /1 /2 (as samtools fastq -n
           gives for real data, so the thinning hash and pairing match), thinned by crcthin into one FIFO
           per depth, each read by its own danbing-tk align (same flags) + the research pipeline's
           genome-wide MAPQ>=20 depth on the (thinned) simulated CRAM.

    python tools.py gangstr standard HG00514 [--depths full 20 15 10 5] [--jobs 8]   (vntr_benchmark env)
    python tools.py danbing standard HG00514 [--depths full 20 15 10 5]
-> work/simulation/gangstr/<tag>/<depth>/<sample>.tsv
   work/simulation/danbing/<tag>/<depth>/<sample>.tr.kmers (+ .depth.json, .done)
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORK = HERE.parent / "work" / "simulation"
# robustness/common.py (not this folder's common.py, which is therefore not imported here)
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark" / "robustness"))
from common import CRCTHIN, DANBING, RPGG, genome_depth, infer_sex, log, original_chunks, run_gangstr, sh, \
    thin_to_bams, write_json  # noqa: E402
import run_depth_tools as rdt  # noqa: E402

TMP = Path("/dev/shm/sim_tools")


def cram(tag: str, sid: str) -> Path:
    return WORK / "cram" / tag / f"{sid}.cram"


def fraction(tag: str, sid: str, d: str) -> float:
    if d == "full":
        return 1.0
    f = sorted((WORK / "features" / tag).glob(f"{sid}.*.nuisance.json"))
    if not f:
        raise SystemExit(f"vntrlen full run on {tag}/{sid} needed first (its measured depth sets the share)")
    return min(1.0, float(d) / json.loads(f[0].read_text())["depth_median"])


def gangstr(tag: str, sid: str, depths: list[str], jobs: int) -> None:
    out = {d: WORK / "gangstr" / tag / d / f"{sid}.tsv" for d in depths}
    todo = [d for d in depths if not out[d].exists()]
    if not todo:
        return
    tmp = TMP / f"gs_{tag}_{sid}"
    tmp.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    thin_to_bams(str(cram(tag, sid)), {d: fraction(tag, sid, d) for d in todo}, tmp)
    sex = infer_sex(str(cram(tag, sid)))
    for d in todo:
        out[d].parent.mkdir(parents=True, exist_ok=True)
        n = run_gangstr(tmp / f"{d}.bam", sid, sex, out[d], jobs, n_chunks=original_chunks(sid))
        log(f"gangstr {tag} depth={d} {sid} sex={sex} {n:,} records")
    shutil.rmtree(tmp)
    log(f"gangstr {tag} {sid} done in {time.time() - t0:.0f}s")


def danbing(tag: str, sid: str, depths: list[str]) -> None:
    out = {d: WORK / "danbing" / tag / d / sid for d in depths}
    todo = [d for d in depths if not Path(f"{out[d]}.done").exists()]
    if not todo:
        return
    t0 = time.time()
    TMP.mkdir(parents=True, exist_ok=True)
    fifo = {}
    for d in todo:
        out[d].parent.mkdir(parents=True, exist_ok=True)
        fifo[d] = TMP / f"db_{tag}_{sid}.{d}.fq"
        if fifo[d].exists():
            fifo[d].unlink()
        os.mkfifo(fifo[d])
    procs = [subprocess.Popen(["bash", "-c", f"{rdt.MEMBUF} 4 < {fifo[d]} | {DANBING} -gc 85 3 -kf 4 1 -cth 45 -k 21 "
                               f"-qs {RPGG} -fq /dev/stdin -p {rdt.THREADS[d]} -o {out[d]} > /dev/null 2> {out[d]}.log"],
                              start_new_session=True) for d in todo]
    # tuned data (context_errors.py): the source FASTQ with the changed pairs swapped for their new version
    ctx = WORK / "cram" / tag / f"{sid}.context.json"
    src_tag = json.loads(ctx.read_text())["source"] if ctx.exists() else tag
    rd = WORK / "reads" / src_tag / sid
    r1 = " ".join(str(rd / f"{sid}.{h}_r1.fastq.gz") for h in (0, 1))
    r2 = " ".join(str(rd / f"{sid}.{h}_r2.fastq.gz") for h in (0, 1))
    args = " ".join(f"{fraction(tag, sid, d)!r} {fifo[d]}" for d in todo)
    pr = ("awk -F'\\t' '{sub(/\\/1$/,\"\",$1); sub(/\\/2$/,\"\",$5); "
          "print $1\"\\n\"$2\"\\n+\\n\"$4\"\\n\"$5\"\\n\"$6\"\\n+\\n\"$8}'")
    stream = f"paste <(zcat {r1} | paste - - - -) <(zcat {r2} | paste - - - -) | {pr}"
    if ctx.exists():
        cd = WORK / "context" / tag / sid
        drop = ("awk -F'\\t' 'NR==FNR {skip[\"@\"$1]=1; next} {n=$1; sub(/\\/1$/,\"\",n); if (!(n in skip)) print}' "
                f"{cd / 'touch_names.txt'} -")
        stream = (f"{{ paste <(zcat {r1} | paste - - - -) <(zcat {r2} | paste - - - -) | {drop} | {pr}; "
                  f"paste <(zcat {cd / 'touch_r1.fq.gz'} | paste - - - -) <(zcat {cd / 'touch_r2.fq.gz'} | "
                  f"paste - - - -) | {pr}; }}")
    try:
        sh(f"{stream} | {CRCTHIN} fastq 1 {args}")
        for p in procs:
            if p.wait() != 0:
                raise RuntimeError(f"danbing-tk failed for {tag}/{sid}")
    except Exception:
        for p in procs:
            try:
                os.killpg(p.pid, 15)
            except ProcessLookupError:
                pass
        for f in fifo.values():
            f.unlink(missing_ok=True)
        raise
    for d in todo:
        fifo[d].unlink()
        write_json(Path(f"{out[d]}.depth.json"), dict(fraction=fraction(tag, sid, d),
                                                     **genome_depth(str(cram(tag, sid)), fraction(tag, sid, d))))
        Path(f"{out[d]}.done").write_text(f"{time.time() - t0:.0f}\n")
    log(f"danbing {tag} {sid} depths {','.join(todo)} done in {time.time() - t0:.0f}s")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("tool", choices=["gangstr", "danbing"])
    ap.add_argument("tag")
    ap.add_argument("people", nargs="+")
    ap.add_argument("--depths", nargs="+", default=["full"])
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    for sid in a.people:
        try:
            gangstr(a.tag, sid, a.depths, a.jobs) if a.tool == "gangstr" else danbing(a.tag, sid, a.depths)
        except Exception as exc:  # noqa: BLE001
            log(f"{a.tool} {a.tag} {sid} FAILED: {exc}")


if __name__ == "__main__":
    main()

"""Variable decomposition, section 4: read length (docs/variable_decomposition_plan.md).

From each test person's own 1000 Genomes CRAM (NovaSeq PCR-free 2x150, BWA-MEM ALT-aware), only the
reads vntrlen looks at are taken (catalogue repeats +/- _PAD and the depth windows, as run_platform.py /
fetch_pi_regions.py), with their mates wherever they map (samtools view --fetch-pairs).  Those read pairs
are cut from the 3' end to 126 / 100 / 75 bases and aligned again exactly as vntrlen's own --realign does
(align._bwa_to_cram: BWA-MEM -K 100000000 -Y, ALT-aware, fixmate, sort, markdup).  The no-change control
is the same reads aligned again uncut (150).

Copies per person (vntrlen calls in work/variables/read_length/vntrlen/<cond>/<sample>.tsv):
  orig          the region reads in their original alignment (checks the region cut; current code)
  rl150         no-change control: region read pairs aligned again, uncut
  rl126 rl100 rl75            arm (a), same read pairs, cut
  rl150_d126 rl150_d100 rl150_d75   arm (b) twins: rl150 thinned (vntrlen's read-pair hash thinning,
                seed 1) to L/150 of the pairs, i.e. the same bases sequenced as the cut copy

Stages (run as two loops so aligning the next person overlaps genotyping the last):
    python read_length.py regions
    python read_length.py align    [--people ...] [--threads 30]     -> reads/<sample>/{orig,rl*}.cram
    python read_length.py genotype [--people ...] [--workers 30]     -> vntrlen/<cond>/<sample>.tsv,
           then GangSTR (read_length_tools.py gangstr, vntr_benchmark env), then deletes reads/<sample>/
Environment: vntrlen (bwa, samtools 1.25, pysam).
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
VAL = HERE.parent
PKG = VAL.parent
ROOT = PKG.parents[1]
WORK = VAL / "work" / "variables" / "read_length"
os.environ.setdefault("VNTRLEN_HOME", str(WORK / "home"))     # isolated model store / cache
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(VAL))
from vntrlen import align, checks, download, extract, genotype, store  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
CRAM = ROOT / "data" / "Benchmark" / "cram"
BUNDLE = ROOT / "data" / "vntrlen_bundle" / "vntrlen-shipped-GRCh38-v1.tar.gz"
PIPE = ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work"
BED = WORK / "regions.bed"
FQROUTE = WORK / "fqroute"                      # built from variables/fqroute.c
SHM = Path("/dev/shm/vntrlen_rl")
LEVELS = [126, 100, 75]
FULL = 150
SEED = 1
SAMTOOLS = shutil.which("samtools") or "samtools"
TOOLS_PY = "/data/miniconda3/envs/vntr_benchmark/bin/python"


def conditions() -> dict[str, tuple[str, float]]:
    """condition -> (CRAM name in reads/<sample>/, share of read pairs kept)."""
    c = {"orig": ("orig.cram", 1.0), f"rl{FULL}": (f"rl{FULL}.cram", 1.0)}
    c.update({f"rl{L}": (f"rl{L}.cram", 1.0) for L in LEVELS})
    c.update({f"rl{FULL}_d{L}": (f"rl{FULL}.cram", L / FULL) for L in LEVELS})
    return c


def test_people() -> list[str]:
    import polars as pl
    s = pl.read_parquet(PIPE / "model" / "sample_split.parquet")
    return sorted(s.filter(pl.col("fold") == "test")["sample_id"])


def danbing_people() -> list[str]:
    import random
    return sorted(random.Random(1).sample(test_people(), 20))     # = run_depth_tools.danbing_people


def default_people() -> list[str]:
    d = danbing_people()
    return d + [p for p in test_people() if p not in d]


def sh(cmd: str, **kw) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, **kw)


def log(msg: str) -> None:
    print(f"{time.strftime('%F %T')} {msg}", flush=True)


def ensure_models() -> None:
    if not store.all_sets(checks.reference_fingerprint(REF)):
        download.install_bundle(str(BUNDLE))


def make_regions() -> None:
    from run_platform import regions_bed
    ensure_models()
    sq = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(f"{REF}.fai")]
    WORK.mkdir(parents=True, exist_ok=True)
    log(f"regions: {regions_bed(sq, BED) / 1e6:.0f} Mb -> {BED}")


# ------------------------------------------------------------------ stage A: region reads, cut, realign
def count(args: str) -> int:
    return int(sh(f"{SAMTOOLS} view -c {args}", capture_output=True, text=True).stdout.strip())


def prep(sid: str, rd: Path, threads: int) -> Path:
    """orig.cram (region reads + mates) and one interleaved FASTQ of complete primary pairs (in memory)."""
    orig = rd / "orig.cram"
    if not Path(f"{orig}.crai").exists():
        sh(f"{SAMTOOLS} view -@8 -C -T {REF} -P -M -L {BED} -o {orig}.part {CRAM / (sid + '.cram')}")
        os.replace(f"{orig}.part", orig)
        sh(f"{SAMTOOLS} index {orig}")
    stats = rd / "pairs.json"
    fq = SHM / f"{sid}.fq.zst"
    if fq.exists() and stats.exists():
        return fq
    SHM.mkdir(parents=True, exist_ok=True)
    single = SHM / f"{sid}.singletons.fq"
    r = sh(f"{SAMTOOLS} collate -f -r 2000000 -u -O -@{threads} --reference {REF} {orig} {SHM / (sid + '.collate')} | "
           f"{SAMTOOLS} fastq -@{threads} -F 0x900 -0 /dev/null -s {single} - | zstd -1 -T8 -q -f -o {fq}.part",
           capture_output=True, text=True)
    os.replace(f"{fq}.part", fq)
    n_single = sum(1 for _ in open(single)) // 4
    single.unlink()
    primary = count(f"-F 0x900 -T {REF} {orig}")
    in_regions = count(f"-F 0x900 -M -L {BED} -T {REF} {orig}")
    reads_out = int(sh(f"zstd -dc -q {fq} | wc -l", capture_output=True, text=True).stdout.split()[0]) // 4
    d = dict(primary_records=primary, primary_overlapping_regions=in_regions,
             mates_outside_regions=primary - in_regions, reads_in_complete_pairs=reads_out,
             singletons_dropped=n_single, fastq_log=r.stderr.strip()[-500:])
    stats.write_text(json.dumps(d, indent=1))
    log(f"{sid} prep: {d}")
    return fq


def align_person(sid: str, threads: int) -> None:
    rd = WORK / "reads" / sid
    if (rd / "aligned.done").exists() or (WORK / "done" / f"{sid}.done").exists():
        return
    rd.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    fq = prep(sid, rd, threads)
    times = {"prep_s": round(time.time() - t0)}
    for L in [FULL] + LEVELS:
        out = rd / f"rl{L}.cram"
        if Path(f"{out}.crai").exists():
            continue
        t1 = time.time()
        cut = 0 if L == FULL else L                      # control: uncut
        align._bwa_to_cram(sid, "-", f"zstd -dc -q {fq} | {FQROUTE} {SEED} {cut} 1.0 -", REF, out, threads, "-p ")
        times[f"align_{L}_s"] = round(time.time() - t1)
        log(f"{sid} aligned rl{L} in {times[f'align_{L}_s'] / 60:.0f} min")
    fq.unlink(missing_ok=True)
    (rd / "aligned.done").write_text(json.dumps(times))


# ------------------------------------------------------------------ stage B: genotype + GangSTR, clean up
def genotype_person(sid: str, workers: int, gangstr_jobs: int) -> None:
    rd = WORK / "reads" / sid
    done = WORK / "done" / f"{sid}.done"
    if done.exists():
        return
    runlog = WORK / "run_log.tsv"
    if not runlog.exists():
        runlog.write_text("sample_id\tcondition\tfraction\tseconds\tstatus\n")
    for cond, (cram, frac) in conditions().items():
        dest = WORK / "vntrlen" / cond / f"{sid}.tsv"
        if dest.exists():
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        if frac < 1.0:
            os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{SEED}"
        else:
            os.environ.pop(extract.DOWNSAMPLE_ENV, None)
        t0, status = time.time(), "ok"
        run_dir = WORK / "vntrlen" / cond / f"_{sid}"
        try:
            res = genotype.run(str(REF), None, [Sample(sid, alignment=str(rd / cram))], run_dir, None, workers, 8)
            res.write_csv(dest, separator="\t", float_precision=3)
            shutil.copy(run_dir / "run_info.json", dest.with_suffix(".run_info.json"))
            shutil.rmtree(run_dir)
        except Exception as exc:  # noqa: BLE001 - log and continue
            status = f"error:{type(exc).__name__}:{exc}"[:300]
        finally:
            os.environ.pop(extract.DOWNSAMPLE_ENV, None)
            for f in (Path(os.environ["VNTRLEN_HOME"]) / "cache" / "features").glob(f"{sid}.*"):
                f.unlink()                                 # features cache: not needed again
        with open(runlog, "a") as fh:
            fh.write(f"{sid}\t{cond}\t{frac:.4f}\t{time.time() - t0:.0f}\t{status}\n")
        log(f"{sid} vntrlen {cond} {status} ({time.time() - t0:.0f}s)")
    r = subprocess.run([TOOLS_PY, str(HERE / "read_length_tools.py"), "gangstr", "--people", sid,
                        "--jobs", str(gangstr_jobs)])
    ok = r.returncode == 0 and all((WORK / "gangstr" / c / f"{sid}.tsv").exists() for c in conditions())
    ok = ok and all((WORK / "vntrlen" / c / f"{sid}.tsv").exists() for c in conditions())
    if ok:
        shutil.rmtree(rd)
        done.parent.mkdir(exist_ok=True)
        done.write_text(time.strftime("%F %T\n"))
        log(f"{sid} genotyped (vntrlen + GangSTR); reads deleted")
    else:
        log(f"{sid} INCOMPLETE: reads kept in {rd}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["regions", "align", "genotype"])
    ap.add_argument("--people", nargs="+")
    ap.add_argument("--threads", type=int, default=30)
    ap.add_argument("--workers", type=int, default=30)
    ap.add_argument("--gangstr-jobs", type=int, default=16)
    ap.add_argument("--max-ahead", type=int, default=2, help="align: pause when this many people await genotyping")
    a = ap.parse_args()
    if a.stage == "regions":
        return make_regions()
    ensure_models()
    if not BED.exists() or not FQROUTE.exists():
        raise SystemExit("run 'regions' and build fqroute first")
    people = a.people or default_people()
    for sid in people:
        if a.stage == "align":
            while sum(1 for p in (WORK / "reads").glob("*/aligned.done")) >= a.max_ahead:
                time.sleep(60)                           # disk: at most max_ahead people's CRAMs waiting
            try:
                align_person(sid, a.threads)
            except Exception as exc:  # noqa: BLE001
                log(f"{sid} align FAILED: {exc}")
                (WORK / "reads" / sid / "align.failed").write_text(str(exc)[:2000])
        else:
            rd = WORK / "reads" / sid
            while not (rd / "aligned.done").exists() and not (WORK / "done" / f"{sid}.done").exists():
                if (rd / "align.failed").exists():
                    break
                time.sleep(60)
            if (rd / "align.failed").exists():
                log(f"{sid} skipped: alignment failed")
                continue
            genotype_person(sid, a.workers, a.gangstr_jobs)


if __name__ == "__main__":
    main()

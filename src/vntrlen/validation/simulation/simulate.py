"""Simulate a person's standard short reads from their two haplotype assemblies (NEAT 4.8.1 with the
person's learned models) and align them exactly as vntrlen does (vntrlen.align: BWA-MEM -K 100000000
-Y, ALT-aware, fixmate, sort, markdup -> CRAM).

Each haplotype is simulated at coverage k x (person's real median depth) / 2, 150 bp paired, NEAT's
own random variants off (the assemblies carry the person's variants).  k corrects for NEAT's coverage
being raw read coverage over every base of the assembly, while the real depth is the median MAPQ>=20,
non-duplicate depth (calibrate.py measures k).

    python simulate.py HG00514 [--k 1.0] [--threads 24] [--tag standard] [--regions BED_DIR]
                                                     (vntrlen env python; NEAT runs from the sim env)
-> work/simulation/reads/<tag>/<sample>/<sample>.<h>_r{1,2}.fastq.gz
   work/simulation/cram/<tag>/<sample>.cram (+ .crai)
   work/simulation/runs.tsv (one row per step: sample, tag, step, seconds, settings)
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

from common import PKG, REF, SIM, VNTRLEN_ENV, WORK, haplotypes, log, real_depth, sh

HERE = Path(__file__).resolve().parent
TMP = WORK / "tmp"


def record(sid: str, tag: str, step: str, seconds: float, **settings) -> None:
    f = WORK / "runs.tsv"
    if not f.exists():
        f.write_text("sample\ttag\tstep\tseconds\tsettings\n")
    with open(f, "a") as fh:
        fh.write(f"{sid}\t{tag}\t{step}\t{seconds:.0f}\t{json.dumps(settings)}\n")


def neat_config(fa: Path, sid: str, cov: float, seed: int, threads: int, models: Path, read_len: int = 150) -> str:
    return "\n".join([
        f"reference: {fa}",
        f"read_len: {read_len}",
        f"coverage: {cov:.4f}",
        "paired_ended: true",
        f"fragment_model: {models / 'fraglen.pickle.gz'}",
        f"gc_model: {models / 'gc.pickle.gz'}",
        f"error_model: {models / 'seqerr.p.gz'}",
        "mutation_rate: 0",
        "ploidy: 1",
        "produce_bam: false",
        "produce_vcf: false",
        "produce_fastq: true",
        f"threads: {threads}",
        f"rng_seed: {seed}",
    ]) + "\n"


def simulate_hap(sid: str, h: int, fa_gz: Path, cov: float, tag: str, threads: int, models: Path,
                 err_rate: float | None = None) -> list[Path]:
    out = WORK / "reads" / tag / sid
    fq = [out / f"{sid}.{h}_r1.fastq.gz", out / f"{sid}.{h}_r2.fastq.gz"]
    if all(f.exists() for f in fq):
        return fq
    out.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    fa = TMP / f"{sid}.{h}.{tag}.fa"
    t0 = time.time()
    if not Path(f"{fa}.fai").exists():   # plain, upper-case FASTA for NEAT
        sh(f"zcat -f {fa_gz} | awk '/^>/ {{print; next}} {{print toupper($0)}}' > {fa}.part && mv {fa}.part {fa} "
           f"&& {SIM}/samtools faidx {fa}")
    run = TMP / f"neat_{sid}_{h}_{tag}"
    if run.exists():
        shutil.rmtree(run)
    run.mkdir(parents=True)
    seed = int.from_bytes(f"{sid}{h}{tag}".encode(), "little") % (2 ** 31)
    (run / "config.yml").write_text(neat_config(fa, sid, cov, seed, threads, models))
    env = dict(os.environ, PYTHONPATH=str(HERE), PATH=f"{SIM}:{os.environ['PATH']}")
    # NEAT's run summary re-reads the whole FASTQ output to count reads (~15 min per whole haplotype,
    # one core); the count is not needed, so that one helper is switched off for the run (NEAT unchanged).
    launcher = ("import sys; import neat.read_simulator.utils.simulation_summary as s; "
                "s._count_reads = lambda *a: None; from neat.cli.cli import run; "
                "sys.argv = ['neat'] + sys.argv[1:]; sys.exit(run())")
    if err_rate is not None:
        # Tuning attempt 3: NEAT 4.8.1 rounds the expected errors per read to a whole number per chunk
        # (0.46 -> 0) and then adds one error with probability = the error rate, so reads get almost no
        # errors.  Here each read instead gets a Poisson(err_rate x read length) number of errors, placed
        # by NEAT as before (by its quality scores).  NEAT itself is unchanged; the run forks its workers,
        # so the patch reaches them.
        launcher = ("import sys; import neat.read_simulator.utils.read as R; "
                    "f = R.Read.finalize_read_and_write; "
                    f"R.Read.finalize_read_and_write = lambda self, em, qm, fh, qo, pf, ne, rng, nh='exclude': "
                    f"f(self, em, qm, fh, qo, pf, int(rng.poisson({err_rate} * em.read_length)), rng, nh); " + launcher)
    sh(f"cd {run} && {SIM}/python -c \"{launcher}\" --log-name {run}/neat.log read-simulator -c config.yml "
       f"-o {run}/out -p {sid}_{h} > {run}/stdout.log 2>&1", env=env)
    for i, f in enumerate(fq):
        (run / "out" / f"{sid}_{h}_r{i + 1}.fastq.gz").rename(f)
    summ = json.loads((run / "out" / "simulation_summary.json").read_text())
    (out / f"{sid}.{h}.simulation_summary.json").write_text(json.dumps(summ, indent=1))
    shutil.copy(run / "config.yml", out / f"{sid}.{h}.neat_config.yml")
    shutil.rmtree(run)
    fa.unlink()
    Path(f"{fa}.fai").unlink()
    record(sid, tag, f"neat_hap{h}", time.time() - t0, coverage=round(cov, 4), threads=threads,
           reads=summ["delivered"]["total_reads"], err_rate=err_rate)
    log(f"{sid} hap {h} ({tag}): done in {time.time() - t0:.0f}s")
    return fq


def align(sid: str, tag: str, fqs: list[Path], threads: int) -> Path:
    """vntrlen's own BWA path (vntrlen.align._bwa_to_cram), both haplotypes' reads together."""
    sys.path.insert(0, str(PKG))
    from vntrlen import align as al
    out = WORK / "cram" / tag / f"{sid}.cram"
    if out.exists() and Path(f"{out}.crai").exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    os.environ["PATH"] = f"{VNTRLEN_ENV}:{os.environ['PATH']}"
    r1 = " ".join(str(f) for f in fqs if "_r1." in f.name)
    r2 = " ".join(str(f) for f in fqs if "_r2." in f.name)
    t0 = time.time()
    al.ensure_bwa_index(REF)
    # BWA reads one R1 and one R2 stream: the two haplotypes' files are concatenated on the fly
    al._bwa_to_cram(sid, f"<(zcat {r1}) <(zcat {r2})", "", str(REF), out, threads)
    record(sid, tag, "align", time.time() - t0, threads=threads)
    log(f"{sid} ({tag}): aligned in {time.time() - t0:.0f}s -> {out}")
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="+")
    ap.add_argument("--k", type=float, default=1.0, help="coverage factor (calibrate.py)")
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--tag", default="standard")
    ap.add_argument("--models", default=None, help="model folder (default work/simulation/models/<sample>)")
    ap.add_argument("--no-align", action="store_true")
    ap.add_argument("--error-rate", type=float, default=None,
                    help="tuning attempt 3: sequencing errors per base, Poisson per read (default: NEAT as is)")
    a = ap.parse_args()
    for sid in a.people:
        cov = a.k * real_depth(sid) / 2
        models = Path(a.models) if a.models else WORK / "models" / sid
        fqs = []
        for h, fa in enumerate(haplotypes(sid)):
            fqs += simulate_hap(sid, h, fa, cov, a.tag, a.threads, models, a.error_rate)
        if not a.no_align:
            align(sid, a.tag, fqs, a.threads)


if __name__ == "__main__":
    main()

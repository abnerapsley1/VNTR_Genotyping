"""Tuning attempt 3 (phase 1): sequencing errors that depend on the sequence, as in real Illumina reads.

What real reads show inside catalogue repeats (repeat_read_stats.py, HG00514): in GC-rich repeats real reads
have 2-3x the mismatches of simulated reads, 25-33 soft-clipped bases per read (simulated: 1-2), and
0.4-0.6% of reads near them are unmapped (simulated: ~0).  That is the known Illumina behaviour in GC-rich
and repetitive sequence: base calling degrades and, once a read has gone through such sequence, the rest of
the read is often poor ("quality crash").

Model (per read, in sequencing order, cycle by cycle):
  * every base: substitution error with probability `base` (uniform errors; NEAT 4.8.1 makes almost none);
  * a base that lies in a catalogue repeat of GC bin g: extra substitution error with probability e[g], and
    the read "crashes" with probability h[g];
  * after a crash every base is wrong with probability `q` (0.25 = a random base).
Four GC bins (repeat GC <= .40, .40-.55, .55-.65, > .65).  e and h are learned by matching the real reads at
a sample of repeats (`fit`).

Only read pairs that touch a catalogue repeat on their haplotype change, so only those pairs are re-aligned
(BWA as vntrlen runs it) and put back into the CRAM in place of the old ones (`apply`).  BWA aligns pairs
independently, so this equals aligning everything again.

    python context_errors.py fit HG00514 [--tag standard]
    python context_errors.py apply HG00514 [--tag standard] [--params HG00514] [--base 0.002] [--out ctx]
(vntrlen env python; needs repeat_dropout.py collect first: the fragments touching repeats and the repeats
carried to the haplotypes)
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import subprocess
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl
import pysam

from common import CRAM, PKG, REF, VNTRLEN_ENV, WORK, log, sh

FEAT = "shipped_GRCh38_v1"
GC_EDGES = [0.4, 0.55, 0.65]
GC_LABELS = ["<=.40", ".40-.55", ".55-.65", ">.65"]
LEN_EDGES = [150, 500, 1500]
LEN_LABELS = ["<150", "150-500", "500-1500", "1500+"]
Q_CRASH = 0.25
BWA = f"{VNTRLEN_ENV}/bwa"
SAMTOOLS = f"{VNTRLEN_ENV}/samtools"
COMP = str.maketrans("ACGTN", "TGCAN")


def gbin(gc: float) -> int:
    return int(np.searchsorted(GC_EDGES, gc, side="left"))


def lifted(sid: str, tag: str) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """haplotype contig -> (starts, ends, GC bin) of the catalogue repeats on it (repeat_dropout collect)."""
    od = WORK / "dropout" / tag
    gc = pl.read_parquet(WORK / "features" / "real" / f"{sid}.{FEAT}.features.parquet",
                         columns=["locus_id", "array_gc"]).drop_nulls()
    gc = gc.with_columns(g=pl.col("array_gc").map_elements(gbin, return_dtype=pl.Int8))
    parts = []
    for h in (0, 1):
        f = od / f"{sid}.{h}.lifted.parquet"
        if not f.exists():          # not collected for this tag: carry the repeats over here (cached)
            f = WORK / "lifted" / f"{sid}.{h}.lifted.parquet"
            if not f.exists():
                import repeat_dropout as rd
                f.parent.mkdir(parents=True, exist_ok=True)
                rd.lift(sid, h, rd.catalogue(sid)).write_parquet(f)
        parts.append(pl.read_parquet(f))
    lf = pl.concat(parts)
    lf = lf.join(gc.select("locus_id", "g"), on="locus_id").sort("contig", "start")
    return {c[0]: (d["start"].to_numpy(), d["end"].to_numpy(), d["g"].to_numpy()) for c, d in lf.group_by("contig")}


def parse(name: str) -> tuple[str, int, int]:
    p = name[len("NEAT_generated_"):].rsplit("_", 4)
    return p[0], int(p[2]) - 1, int(p[3])     # fragment [start, end) on the haplotype contig, 0-based


def repeat_map(rep, contig: str, a: int, b: int) -> np.ndarray:
    """GC bin of each haplotype base a..b-1 that lies in a catalogue repeat, else -1."""
    out = np.full(b - a, -1, dtype=np.int8)
    if contig not in rep:
        return out
    st, en, g = rep[contig]
    i = int(np.searchsorted(st, b)) - 1
    for k in range(i, max(-1, i - 6), -1):
        if en[k] > a and st[k] < b:
            out[max(0, st[k] - a):min(b, en[k]) - a] = g[k]
    return out


def mutate(seq: str, gb: np.ndarray, rng: np.random.Generator, base: float, e: np.ndarray, h: np.ndarray) -> str:
    """seq and gb in sequencing order.  Returns the read with errors added."""
    n = len(seq)
    inrep = gb >= 0
    p_err = np.full(n, base)
    if inrep.any():
        gi = np.where(inrep, gb, 0)
        p_err = np.where(inrep, 1 - (1 - base) * (1 - e[gi]), p_err)
        hz = np.where(inrep, h[gi], 0.0)
        crash = rng.random(n) < hz
        if crash.any():
            c = int(np.argmax(crash))
            p_err[c + 1:] = Q_CRASH
    hit = rng.random(n) < p_err
    if not hit.any():
        return seq
    s = bytearray(seq.encode())
    for i in np.nonzero(hit)[0]:
        b = s[i]
        s[i] = b"ACGT"[(b"ACGT".find(bytes([b])) + 1 + int(rng.integers(3))) % 4] if b != 78 else b
    return s.decode()


def _err_pair(name: str, r1: str, r2: str, rep, base, e, h, seed: int) -> tuple[str, str]:
    contig, fs, fe = parse(name)
    rng = np.random.default_rng(zlib.crc32(f"{seed}{name}".encode()))
    L1, L2 = len(r1), len(r2)
    g1 = repeat_map(rep, contig, fs, fs + L1)                 # read 1: forward, from the fragment start
    g2 = repeat_map(rep, contig, fe - L2, fe)[::-1]           # read 2: reverse, from the fragment end
    if len(g1) < L1:
        g1 = np.pad(g1, (0, L1 - len(g1)), constant_values=-1)
    if len(g2) < L2:
        g2 = np.pad(g2, (0, L2 - len(g2)), constant_values=-1)
    return mutate(r1, g1[:L1], rng, base, e, h), mutate(r2, g2[:L2], rng, base, e, h)


# --- reads ---------------------------------------------------------------------------------------------------
def read_pairs(bam: Path) -> list[tuple[str, str, str, str, str]]:
    """(name, seq1, qual1, seq2, qual2), reads in sequencing orientation, from a name-collated BAM."""
    out, pend = [], {}
    with pysam.AlignmentFile(str(bam), check_sq=False) as a:
        for r in a.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary:
                continue
            s, q = r.query_sequence, pysam.qualities_to_qualitystring(r.query_qualities)
            if r.is_reverse:
                s, q = s.translate(COMP)[::-1], q[::-1]
            k = 1 if r.is_read1 else 2
            p = pend.pop(r.query_name, None)
            if p is None:
                pend[r.query_name] = (k, s, q)
            else:
                (k1, s1, q1), (k2, s2, q2) = sorted([p, (k, s, q)])
                out.append((r.query_name, s1, q1, s2, q2))
    return out


def write_fastq(pairs, rep, params: dict[str, tuple], base: float, f1: Path, f2: Path, seed: int = 1) -> None:
    """params: name prefix -> (e, h); each pair written once per prefix (prefix '' = the real name)."""
    with open(f1, "w") as o1, open(f2, "w") as o2:
        for name, s1, q1, s2, q2 in pairs:
            for pre, (e, h) in params.items():
                m1, m2 = _err_pair(name, s1, s2, rep, base, np.asarray(e), np.asarray(h), seed)
                o1.write(f"@{pre}{name}\n{m1}\n+\n{q1}\n")
                o2.write(f"@{pre}{name}\n{m2}\n+\n{q2}\n")


def bwa_sorted(sid: str, f1: Path, f2: Path, out: Path, threads: int) -> None:
    """BWA exactly as vntrlen.align does (without markdup: the simulation makes no duplicates)."""
    rg = f"@RG\\tID:{sid}\\tSM:{sid}\\tPL:ILLUMINA"
    sh(f"{BWA} mem -t {threads} -K 100000000 -Y -R '{rg}' {REF} {f1} {f2} 2> {out}.bwa.log | "
       f"{SAMTOOLS} fixmate -m -u -@ {threads} - - | {SAMTOOLS} sort -m 2G -@ {threads} -T {out}.tmp -o {out} - "
       f"&& {SAMTOOLS} index {out}")


# --- statistics at repeats (as repeat_read_stats.py) ---------------------------------------------------------
def classes(sid: str) -> pl.DataFrame:
    cat = pl.read_parquet(WORK / "features" / "real" / f"{sid}.{FEAT}.features.parquet",
                          columns=["locus_id", "chrom", "array_start0", "array_end0", "array_gc"]).drop_nulls()
    return cat.with_columns(L=pl.col("array_end0") - pl.col("array_start0")).with_columns(
        gcb=pl.col("array_gc").cut(GC_EDGES, labels=GC_LABELS).cast(pl.Utf8),
        lb=pl.col("L").cut(LEN_EDGES, labels=LEN_LABELS).cast(pl.Utf8))


def site_stats(path: str, rows, prefixes=("",)) -> list[dict]:
    """Per repeat and name prefix: inside reads' mismatches / indels / clipped bp / MAPQ0, nearby reads'
    unmapped and clipped counts."""
    out = []
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a:
        for lid, c, s, e, gcb, lb in rows:
            acc = {p: dict(in_n=0, in_bp=0, in_mm=0, in_indel=0, in_clip=0, in_mq0=0, near_n=0, near_un=0,
                           near_clipped=0) for p in prefixes}
            for r in a.fetch(c, max(0, s - 1000), e + 1000):
                if r.is_secondary or r.is_supplementary or r.is_duplicate:
                    continue
                p = next((x for x in prefixes if x and r.query_name.startswith(x)), "")
                if p not in acc:
                    continue
                d = acc[p]
                d["near_n"] += 1
                if r.is_unmapped:
                    d["near_un"] += 1
                    continue
                ct = r.cigartuples
                sc = sum(n for op, n in ct if op == 4)
                d["near_clipped"] += sc > 0
                if r.get_overlap(s, e) >= 0.9 * (r.reference_end - r.reference_start):
                    ind = [n for op, n in ct if op in (1, 2)]
                    d["in_n"] += 1
                    d["in_bp"] += r.query_alignment_length
                    d["in_mm"] += r.get_tag("NM") - sum(ind)
                    d["in_indel"] += len(ind)
                    d["in_clip"] += sc
                    d["in_mq0"] += r.mapping_quality == 0
            for p, d in acc.items():
                out.append(dict(locus_id=lid, gcb=gcb, lb=lb, prefix=p, **d))
    return out


def summarise(d: pl.DataFrame, by: list[str]) -> pl.DataFrame:
    return d.group_by(by).agg(
        repeats=pl.len(), inside_reads=pl.col("in_n").sum(),
        mismatch_per_kb=1000 * pl.col("in_mm").sum() / pl.col("in_bp").sum(),
        indels_per_read=pl.col("in_indel").sum() / pl.col("in_n").sum(),
        clip_bp_per_read=pl.col("in_clip").sum() / pl.col("in_n").sum(),
        mapq0_share=pl.col("in_mq0").sum() / pl.col("in_n").sum(),
        unmapped_pct=100 * pl.col("near_un").sum() / pl.col("near_n").sum(),
        clipped_pct=100 * pl.col("near_clipped").sum() / pl.col("near_n").sum()).sort(by)


def _site_job(args):
    return site_stats(*args)


def stats_parallel(path: str, rows, prefixes, workers: int) -> pl.DataFrame:
    jobs = [(path, rows[i:i + 40], prefixes) for i in range(0, len(rows), 40)]
    res = []
    with ProcessPoolExecutor(workers) as ex:
        for part in ex.map(_site_job, jobs):
            res += part
    return pl.DataFrame(res)


# --- fit -----------------------------------------------------------------------------------------------------
E_GRID = [0.0, 0.004, 0.01, 0.02]
H_GRID = [0.0, 0.0015, 0.004, 0.008]
TARGETS = ["mismatch_per_kb", "clip_bp_per_read", "clipped_pct", "unmapped_pct"]


def fit(sid: str, tag: str, base: float, per_class: int, threads: int) -> None:
    od = WORK / "context" / tag / sid
    od.mkdir(parents=True, exist_ok=True)
    cat = classes(sid).filter(pl.col("lb") != "<150")
    samp = pl.concat([g.sample(min(g.height, per_class), seed=7) for _, g in cat.group_by("gcb", "lb")])
    rows = list(samp.select("locus_id", "chrom", pl.col("array_start0").cast(pl.Int64), pl.col("array_end0").cast(pl.Int64),
                            "gcb", "lb").iter_rows())
    # the simulated pairs near the sampled repeats (both mates within the window)
    names = od / "fit_regions.bed"
    names.write_text("".join(f"{c}\t{max(0, int(s) - 1500)}\t{int(e) + 1500}\n" for _, c, s, e, _, _ in rows))
    src = WORK / "cram" / tag / f"{sid}.cram"
    sh(f"{SAMTOOLS} view -@ {threads} -u -F 0x900 -M -L {names} -T {REF} {src} | "
       f"{SAMTOOLS} collate -@ {threads} -u -o {od}/fit_pairs.bam - {od}/collate_tmp")
    pairs = read_pairs(od / "fit_pairs.bam")
    log(f"{sid}: {len(pairs):,} simulated pairs near {len(rows)} sampled repeats")
    rep = lifted(sid, tag)
    grid = {f"P{i:02d}_": ([e] * 4, [h] * 4) for i, (e, h) in enumerate(itertools.product(E_GRID, H_GRID))}
    f1, f2 = od / "fit_r1.fq", od / "fit_r2.fq"
    write_fastq(pairs, rep, grid, base, f1, f2)
    t0 = time.time()
    bwa_sorted(sid, f1, f2, od / "fit_aligned.bam", threads)
    log(f"{sid}: {len(pairs) * len(grid):,} pairs aligned in {time.time() - t0:.0f}s")
    sim = stats_parallel(str(od / "fit_aligned.bam"), rows, tuple(grid), threads)
    real = stats_parallel(str(CRAM / f"{sid}.cram"), rows, ("",), threads)
    rs = summarise(real, ["gcb"]).select("gcb", *[pl.col(t).alias(f"real_{t}") for t in TARGETS])
    ss = summarise(sim, ["prefix", "gcb"])
    j = ss.join(rs, on="gcb")
    # distance: squared log ratio over the four targets (+1 to keep zeros finite)
    j = j.with_columns(dist=pl.sum_horizontal([((pl.col(t) + 1) / (pl.col(f"real_{t}") + 1)).log() ** 2
                                               for t in TARGETS]))
    j = j.with_columns(e=pl.col("prefix").map_elements(lambda p: grid[p][0][0], return_dtype=pl.Float64),
                       h=pl.col("prefix").map_elements(lambda p: grid[p][1][0], return_dtype=pl.Float64))
    j.write_csv(od / "fit_grid.tsv", separator="\t", float_precision=4)
    best = j.sort("dist").group_by("gcb", maintain_order=True).first().sort("gcb")
    with pl.Config(tbl_rows=40, tbl_cols=20, tbl_width_chars=250, float_precision=3):
        print(best.select("gcb", "e", "h", "dist", *[c for t in TARGETS for c in (t, f"real_{t}")]))
    e = [float(best.filter(pl.col("gcb") == g)["e"][0]) for g in GC_LABELS]
    h = [float(best.filter(pl.col("gcb") == g)["h"][0]) for g in GC_LABELS]
    out = WORK / "models" / sid / "context_errors.json"
    out.write_text(json.dumps(dict(gc_bins=GC_LABELS, e=e, h=h, q=Q_CRASH, base=base, learned_on=sid, tag=tag,
                                   e_grid=E_GRID, h_grid=H_GRID), indent=1))
    log(f"-> {out}: e={e} h={h}")


# --- apply ---------------------------------------------------------------------------------------------------
def fastq_only(sid: str, tag: str, params: str, base: float, out_tag: str) -> None:
    """Re-write the changed pairs' FASTQ (same seed, so the same errors as `apply` gave them)."""
    m = json.loads((WORK / "models" / params / "context_errors.json").read_text())
    od = WORK / "context" / out_tag / sid
    if not (od / "touch_collated.bam").exists():
        sh(f"{SAMTOOLS} collate -u --reference {REF} -o {od}/touch_collated.bam {od}/touch.cram {od}/collate_tmp")
    pairs = read_pairs(od / "touch_collated.bam")
    f1, f2 = od / "touch_r1.fq", od / "touch_r2.fq"
    write_fastq(pairs, lifted(sid, tag), {"": (m["e"], m["h"])}, base, f1, f2)
    sh(f"gzip -f {f1} & gzip -f {f2} & wait")
    (od / "touch_collated.bam").unlink()
    log(f"{sid}: {len(pairs):,} changed pairs written as FASTQ")


def _mutate_hap(args) -> int:
    sid, h, src, dst, params, base, tag = args
    m = json.loads((WORK / "models" / params / "context_errors.json").read_text())
    e, hz = np.asarray(m["e"]), np.asarray(m["h"])
    rep = lifted(sid, tag)
    i1 = subprocess.Popen(["pigz", "-dc", "-p", "2", str(src[0])], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    i2 = subprocess.Popen(["pigz", "-dc", "-p", "2", str(src[1])], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    o = [open(f"{d}.part", "wb") for d in dst]
    z = [subprocess.Popen(["pigz", "-p", "3", "-c"], stdin=subprocess.PIPE, stdout=o[k], text=True,
                          bufsize=1 << 20) for k in range(2)]
    n_changed = 0
    a1, a2 = i1.stdout, i2.stdout
    w1, w2 = z[0].stdin, z[1].stdin
    starts = {c: v[0] for c, v in rep.items()}
    while True:
        h1 = a1.readline()
        if not h1:
            break
        s1, p1, q1 = a1.readline(), a1.readline(), a1.readline()
        h2, s2, p2, q2 = a2.readline(), a2.readline(), a2.readline(), a2.readline()
        name = h1[1:].split("/", 1)[0].rstrip()
        contig, fs, fe = parse(name)
        st = starts.get(contig)
        touch = False
        if st is not None:
            k = int(np.searchsorted(st, fe)) - 1
            en = rep[contig][1]
            touch = any(en[j] > fs for j in range(k, max(-1, k - 6), -1))
        if touch or base > 0:
            m1, m2 = _err_pair(name, s1.rstrip(), s2.rstrip(), rep, base, e, hz, 1)
            s1, s2 = m1 + "\n", m2 + "\n"
            n_changed += touch
        w1.write(h1 + s1 + p1 + q1)
        w2.write(h2 + s2 + p2 + q2)
    for p in (i1, i2):
        if p.wait():
            raise RuntimeError(f"pigz -d failed for {src}")
    for k in range(2):
        z[k].stdin.close()
        if z[k].wait():
            raise RuntimeError("pigz failed")
        o[k].close()
        os.replace(f"{dst[k]}.part", dst[k])
    return n_changed


def mutate_fastq(sid: str, src_tag: str, params: str, base: float, out_tag: str) -> None:
    """Sequence-dependent errors added to the simulated FASTQ before alignment (same model and seed rule
    as `apply`; reads that touch no catalogue repeat are copied unchanged unless base > 0)."""
    sd, od = WORK / "reads" / src_tag / sid, WORK / "reads" / out_tag / sid
    od.mkdir(parents=True, exist_ok=True)
    jobs = []
    for h in (0, 1):
        src = [sd / f"{sid}.{h}_r{k}.fastq.gz" for k in (1, 2)]
        dst = [od / f"{sid}.{h}_r{k}.fastq.gz" for k in (1, 2)]
        if not all(d.exists() for d in dst):
            jobs.append((sid, h, src, dst, params, base, src_tag))
    lifted(sid, src_tag)            # carry the repeats over once, before the two workers start
    t0 = time.time()
    with ProcessPoolExecutor(2) as ex:
        n = sum(ex.map(_mutate_hap, jobs))
    (od / "context.json").write_text(json.dumps(dict(params=params, base=base, source=src_tag, pairs_changed=n)))
    log(f"{sid}: {n:,} pairs touching repeats given sequence-dependent errors in {time.time() - t0:.0f}s")


def apply(sid: str, tag: str, params: str, base: float, out_tag: str, threads: int) -> None:
    m = json.loads((WORK / "models" / params / "context_errors.json").read_text())
    od = WORK / "context" / out_tag / sid
    od.mkdir(parents=True, exist_ok=True)
    src = WORK / "cram" / tag / f"{sid}.cram"
    names = od / "touch_names.txt"
    if not names.exists():
        fr = pl.read_parquet(WORK / "dropout" / tag / f"{sid}.fragment_repeats.parquet", columns=["name"]).unique()
        fr.write_csv(names, include_header=False)
    t0 = time.time()
    touch, rest = od / "touch.cram", od / "rest.cram"
    if not rest.exists():   # selected pairs -> touch, all other records -> rest (both CRAM)
        sh(f"{SAMTOOLS} view -@ {threads} -N {names} -T {REF} -C -o {touch} -U {rest}.part {src} "
           f"&& mv {rest}.part {rest}")
        log(f"{sid}: split in {time.time() - t0:.0f}s")
    sh(f"{SAMTOOLS} collate -@ {threads} --reference {REF} -u -o {od}/touch_collated.bam {touch} "
       f"{od}/collate_tmp")
    pairs = read_pairs(od / "touch_collated.bam")
    rep = lifted(sid, tag)
    f1, f2 = od / "touch_r1.fq", od / "touch_r2.fq"
    write_fastq(pairs, rep, {"": (m["e"], m["h"])}, base, f1, f2)
    log(f"{sid}: {len(pairs):,} pairs touching repeats given errors ({time.time() - t0:.0f}s)")
    bwa_sorted(sid, f1, f2, od / "touch_new.bam", threads)
    out = WORK / "cram" / out_tag / f"{sid}.cram"
    out.parent.mkdir(parents=True, exist_ok=True)
    sh(f"{SAMTOOLS} merge -@ {threads} -f --reference {REF} -O cram -o {out}.part {rest} {od}/touch_new.bam "
       f"&& mv {out}.part {out} && {SAMTOOLS} index -@ {threads} {out}")
    (WORK / "cram" / out_tag / f"{sid}.context.json").write_text(json.dumps(dict(params=params, e=m["e"], h=m["h"],
                                                                                   base=base, source=tag)))
    # the changed pairs are kept (gzip) for danbing-tk, which reads FASTQ (tools.py swaps them in)
    sh(f"gzip -f {f1} & gzip -f {f2} & wait")
    (od / "touch_collated.bam").unlink()
    log(f"{sid}: wrote {out} ({time.time() - t0:.0f}s)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["fit", "apply", "fastq", "mutate"])
    ap.add_argument("sample")
    ap.add_argument("--tag", default="standard")
    ap.add_argument("--params", default=None)
    ap.add_argument("--base", type=float, default=0.002, help="uniform error per base added to the touched reads")
    ap.add_argument("--per-class", type=int, default=40)
    ap.add_argument("--out", default="ctx")
    ap.add_argument("--threads", type=int, default=16)
    a = ap.parse_args()
    if a.cmd == "fit":
        fit(a.sample, a.tag, a.base, a.per_class, a.threads)
    elif a.cmd == "mutate":
        mutate_fastq(a.sample, a.tag, a.params or a.sample, a.base, a.out)
    elif a.cmd == "fastq":
        fastq_only(a.sample, a.tag, a.params or a.sample, a.base, a.out)
    else:
        apply(a.sample, a.tag, a.params or a.sample, a.base, a.out, a.threads)


if __name__ == "__main__":
    main()

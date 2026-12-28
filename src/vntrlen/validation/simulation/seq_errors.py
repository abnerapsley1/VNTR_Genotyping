"""Tuning attempt 4 (phase 1): sequence-driven Illumina behaviour applied to every simulated read pair, in the
FASTQ, before alignment (vectorised; replaces the catalogue-only post-alignment step of attempt 3).

1. Losses of G-quadruplex-rich fragments.  Real Illumina has fewer fragments with dense runs of 3+ G (or C on
   the other strand): 0.83 of the simulated count at 6-8 runs per 100 bp, 0.64 at 8-11, 0.42 at 11-15
   (frag_gc.py, same genome, HG00514).  A simulated pair is kept with the real/simulated ratio of its density
   bin (capped at 1; density over both reads, `g4` -> models/<sid>/g4_keep.json).  Tried first and not used:
   G/C counts of the first 25 bases (`table`, mild), tandem content (`table2`, no loss), single 8-mers
   (`kmers`, at most 0.7).
2. Sequence-dependent errors (attempt 3's model, learned on HG00514's repeats), now on every read: a base is
   "difficult" if it lies in a catalogue repeat on the haplotype the read came from, or if the read itself is in
   a tandem stretch at that point (homopolymer of 8+, or 12+ bases repeating with period 2-6); its GC level
   (repeat GC, or GC of the last 12 bases) selects e and h (extra error, crash chance); after a crash a base is
   wrong with probability 0.25.  Every base also gets `base` uniform errors (0 when NEAT added them already).

    python seq_errors.py table HG00514                 -> models/<sid>/composition_keep.json (from scores/first25_all_*)
    python seq_errors.py mutate HG00514 --tag standard --out seq4 [--base 0.002] [--params HG00514]
(vntrlen env).  Output FASTQ: reads/<out>/<sid>/; then simulate.py <sid> --tag <out> aligns them.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import subprocess
import time
import zlib
from pathlib import Path

import numpy as np
import polars as pl

from common import WORK, log
from context_errors import GC_EDGES, lifted, parse

Q_CRASH = 0.25
L_READ = 150
LUT = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    LUT[ch] = i
BASES = np.frombuffer(b"ACGTN", dtype=np.uint8)
BATCH = 200_000


# --- composition table ---------------------------------------------------------------------------------------
def table(sid: str) -> None:
    sc = WORK / "scores"
    cols = ["g", "c", "unmapped", "n"]
    r = pl.read_csv(sc / f"first25_all_real_{sid}.tsv", separator="\t", has_header=False, new_columns=cols)
    s = pl.read_csv(sc / f"first25_all_sim_{sid}.tsv", separator="\t", has_header=False, new_columns=cols)
    r, s = r.group_by("g", "c").agg(pl.col("n").sum()), s.group_by("g", "c").agg(pl.col("n").sum())
    j = r.join(s, on=["g", "c"], how="full", suffix="_s", coalesce=True).fill_null(0)
    j = j.with_columns(ratio=(pl.col("n") / pl.col("n").sum()) / (pl.col("n_s") / pl.col("n_s").sum()))
    # cells with too few simulated reads borrow the ratio of the cell with the same G + C total (pooled)
    pool = (j.with_columns(t=pl.col("g") + pl.col("c")).group_by("t")
            .agg(pr=(pl.col("n").sum() / j["n"].sum()) / (pl.col("n_s").sum() / j["n_s"].sum()), ps=pl.col("n_s").sum()))
    j = (j.with_columns(t=pl.col("g") + pl.col("c")).join(pool, on="t")
         .with_columns(k=pl.when(pl.col("n_s") >= 200).then(pl.col("ratio")).otherwise(pl.col("pr")))
         .with_columns(k=pl.col("k").clip(0.02, 1.0)))
    K = np.ones((8, 8))
    for g, c, k in j.select("g", "c", "k").iter_rows():
        if g < 8 and c < 8:
            K[g, c] = k
    out = WORK / "models" / sid / "composition_keep.json"
    out.write_text(json.dumps(dict(K=K.round(4).tolist(), learned_on=sid, note="rows: G count // 3 in the first 25 "
                                   "sequenced bases; columns: C count // 3; keep probability"), indent=1))
    with np.printoptions(precision=2, suppress=True, linewidth=150):
        print(K)
    log(f"-> {out}")


# --- low-complexity table (attempt 4b) ------------------------------------------------------------------------
T_EDGES = [1, 11, 26, 41]                 # tandem bases among the first 50 sequenced: 0, 1-10, 11-25, 26-40, 41-50
G_EDGES = [0.2, 0.4, 0.55, 0.7]           # G+C share of the first 50 sequenced bases


def lowcx_cells(codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    f = codes[:, :50]
    t = (tandem_bins(f) >= 0).sum(axis=1)
    gc = ((f == 1) | (f == 2)).mean(axis=1)
    return np.searchsorted(T_EDGES, t, side="right"), np.searchsorted(G_EDGES, gc, side="right")


def _count_cram(args) -> np.ndarray:
    path, region_list, frac = args
    import pysam
    from common import REF
    out = np.zeros((5, 5), dtype=np.int64)
    comp = str.maketrans("ACGTN", "TGCAN")
    buf = []
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a:
        for reg in region_list:
            for r in a.fetch(reg) if reg != "*" else a.fetch("*"):
                if r.is_secondary or r.is_supplementary or r.is_duplicate:
                    continue
                if zlib.crc32(r.query_name.encode()) >= frac * 2 ** 32:
                    continue
                s = r.query_sequence
                if s is None or len(s) < 50:
                    continue
                if r.is_reverse:
                    s = s.translate(comp)[::-1]
                buf.append(s[:50])
                if len(buf) >= 100_000:
                    c = LUT[np.frombuffer("".join(buf).encode(), dtype=np.uint8).reshape(-1, 50)]
                    t, g = lowcx_cells(c)
                    np.add.at(out, (t, g), 1)
                    buf = []
    if buf:
        c = LUT[np.frombuffer("".join(buf).encode(), dtype=np.uint8).reshape(-1, 50)]
        t, g = lowcx_cells(c)
        np.add.at(out, (t, g), 1)
    return out


def table2(sid: str, tag: str, frac: float, workers: int) -> None:
    """Real vs simulated reads by low-complexity content of the first 50 sequenced bases (same read-name hash
    sample of every read, unmapped included) -> keep table K2[tandem bin, GC bin]."""
    import pysam
    from concurrent.futures import ProcessPoolExecutor
    from common import CRAM, REF
    res = {}
    for src, p in (("real", CRAM / f"{sid}.cram"), ("sim", WORK / "cram" / tag / f"{sid}.cram")):
        with pysam.AlignmentFile(str(p), reference_filename=str(REF)) as a:
            regs = [c for c in a.references]
        big = [c for c in regs if not ("_" in c or c in ("chrM", "chrEBV"))]
        small = [c for c in regs if c not in big]
        jobs = [(str(p), [c], frac) for c in big] + [(str(p), small + ["*"], frac)]
        with ProcessPoolExecutor(workers) as ex:
            res[src] = sum(ex.map(_count_cram, jobs))
    r, s_ = res["real"].astype(float), res["sim"].astype(float)
    ratio = (r / r.sum()) / np.maximum(s_ / s_.sum(), 1e-12)
    K2 = np.where(s_ >= 200, np.minimum(ratio, 1.0), 1.0)
    out = WORK / "models" / sid / "lowcx_keep.json"
    out.write_text(json.dumps(dict(K2=K2.round(4).tolist(), real=r.astype(int).tolist(), sim=s_.astype(int).tolist(),
                                   t_edges=T_EDGES, gc_edges=G_EDGES, learned_on=sid, tag=tag, sample=frac,
                                   note="rows: tandem bases among the first 50 sequenced (0, 1-10, 11-25, 26-40, "
                                        "41-50); columns: GC of those 50 (<.2, .2-.4, .4-.55, .55-.7, >.7)"), indent=1))
    with np.printoptions(precision=3, suppress=True, linewidth=150):
        print("real\n", r.astype(int), "\nsim\n", s_.astype(int), "\nratio\n", ratio, "\nK2\n", K2)
    log(f"-> {out}")


# --- 8-mer representation (attempt 4) -----------------------------------------------------------------------
KMER = 8
NK = 4 ** KMER


def kmer_codes(codes: np.ndarray) -> np.ndarray:
    """8-mer integer codes along each read (B x (L-7)); -1 where the 8-mer has an N."""
    B, L = codes.shape
    c = codes.astype(np.int32)
    n = c >= 4
    v = np.zeros((B, L - KMER + 1), dtype=np.int32)
    bad = np.zeros((B, L - KMER + 1), dtype=bool)
    for j in range(KMER):
        v = v * 4 + np.where(n[:, j:L - KMER + 1 + j], 0, c[:, j:L - KMER + 1 + j])
        bad |= n[:, j:L - KMER + 1 + j]
    return np.where(bad, -1, v)


def _kcount(args) -> np.ndarray:
    path, region_list, frac = args
    import pysam
    from common import REF
    out = np.zeros(NK, dtype=np.int64)
    comp = str.maketrans("ACGTN", "TGCAN")
    buf = []

    def flush():
        k = kmer_codes(LUT[np.frombuffer("".join(buf).encode(), dtype=np.uint8).reshape(-1, 50)]).ravel()
        out[:] += np.bincount(k[k >= 0], minlength=NK)
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a:
        for reg in region_list:
            for r in a.fetch(reg) if reg != "*" else a.fetch("*"):
                if r.is_secondary or r.is_supplementary or r.is_duplicate:
                    continue
                if zlib.crc32(r.query_name.encode()) >= frac * 2 ** 32:
                    continue
                s = r.query_sequence
                if s is None or len(s) < 50:
                    continue
                if r.is_reverse:
                    s = s.translate(comp)[::-1]
                buf.append(s[:50])
                if len(buf) >= 100_000:
                    flush()
                    buf = []
    if buf:
        flush()
    return out


def kmer_table(sid: str, tag: str, frac: float, workers: int) -> None:
    """Real vs simulated 8-mer counts in the first 50 sequenced bases of a read-name hash sample of every read
    (unmapped included) -> log keep ratio per 8-mer, capped at 0 (ratio 1)."""
    import pysam
    from concurrent.futures import ProcessPoolExecutor
    from common import CRAM, REF
    res = {}
    for src, p in (("real", CRAM / f"{sid}.cram"), ("sim", WORK / "cram" / tag / f"{sid}.cram")):
        with pysam.AlignmentFile(str(p), reference_filename=str(REF)) as a:
            regs = list(a.references)
        big = [c for c in regs if not ("_" in c or c in ("chrM", "chrEBV"))]
        small = [c for c in regs if c not in big]
        jobs = [(str(p), [c], frac) for c in big] + [(str(p), small + ["*"], frac)]
        with ProcessPoolExecutor(workers) as ex:
            res[src] = sum(ex.map(_kcount, jobs))
    r, sm = res["real"].astype(float), res["sim"].astype(float)
    ratio = (r / r.sum()) / np.maximum(sm / sm.sum(), 1e-12)
    ok = sm >= 50
    logk = np.where(ok, np.minimum(np.log(np.maximum(ratio, 1e-3)), 0.0), 0.0).astype(np.float32)
    out = WORK / "models" / sid / "kmer_keep.npz"
    np.savez_compressed(out, logk=logk, real=res["real"], sim=res["sim"])
    order = np.argsort(logk)[:15]
    dec = lambda k: "".join("ACGT"[(k >> (2 * (KMER - 1 - i))) & 3] for i in range(KMER))
    for k in order:
        print(dec(k), int(r[k]), int(sm[k]), round(float(np.exp(logk[k])), 3))
    w = sm / sm.sum()
    print("share of simulated 8-mers with keep < 0.8:", round(float(w[np.exp(logk) < 0.8].sum()), 4),
          "< 0.5:", round(float(w[np.exp(logk) < 0.5].sum()), 4))
    log(f"-> {out}")


# --- G-quadruplex losses (attempt 4) ------------------------------------------------------------------------
G4_EDGES = [1, 2, 3, 4, 6, 8, 11, 15]       # as frag_gc.py


def runs3(codes: np.ndarray, base: int) -> np.ndarray:
    """Number of runs of 3+ of `base` in each read."""
    a3 = window_all(codes == base, 3)
    start = a3.copy()
    start[:, 1:] &= ~a3[:, :-1]
    return start.sum(axis=1)


def g4_bins(c1: np.ndarray, c2: np.ndarray) -> np.ndarray:
    """G4 density bin of each pair: runs of 3+ G (or C) per 100 bp over both reads, on the haplotype strand
    (read 2 is the reverse strand, so its G runs are C runs of the haplotype)."""
    g = runs3(c1, 2) + runs3(c2, 1)
    c = runs3(c1, 1) + runs3(c2, 2)
    dens = 100 * np.maximum(g, c) / (c1.shape[1] + c2.shape[1])
    return np.searchsorted(G4_EDGES, dens, side="right")


def g4_table(sid: str, tag: str) -> None:
    d = pl.read_csv(WORK / "scores" / f"frag_g4_{sid}_{tag}.tsv", separator="\t")
    t = d.group_by("g4_bin").agg(pl.col("real", "sim").sum()).sort("g4_bin")
    t = t.with_columns(ratio=(pl.col("real") / pl.col("real").sum()) / (pl.col("sim") / pl.col("sim").sum()))
    keep = [min(1.0, float(r)) if s_ >= 200 else 1.0 for r, s_ in zip(t["ratio"], t["sim"])]
    out = WORK / "models" / sid / "g4_keep.json"
    out.write_text(json.dumps(dict(edges=G4_EDGES, keep=[round(k, 4) for k in keep], learned_on=sid, tag=tag,
                                   real=t["real"].to_list(), sim=t["sim"].to_list()), indent=1))
    print(t.with_columns(keep=pl.Series(keep)))
    log(f"-> {out}")


# --- vectorised errors --------------------------------------------------------------------------------------
def window_all(eq: np.ndarray, need: int) -> np.ndarray:
    """True where the last `need` columns (inclusive) are all True."""
    cs = np.cumsum(eq, axis=1, dtype=np.int16)
    out = np.zeros(eq.shape, dtype=bool)
    out[:, need - 1] = cs[:, need - 1] == need
    out[:, need:] = (cs[:, need:] - cs[:, :-need]) == need
    return out


def tandem_bins(codes: np.ndarray) -> np.ndarray:
    """GC bin (0-3) of each base in a tandem stretch of the read (sequencing order), else -1:
    a homopolymer of 8+ (7 equal neighbours) or 12+ bases repeating with period 2-6."""
    B, L = codes.shape
    tand = np.zeros((B, L), dtype=bool)
    valid = codes < 4
    for p, need in ((1, 7), (2, 12), (3, 12), (4, 12), (5, 12), (6, 12)):
        eq = np.zeros((B, L), dtype=bool)
        np.equal(codes[:, p:], codes[:, :-p], out=eq[:, p:])
        eq[:, p:] &= valid[:, p:]
        tand |= window_all(eq, need)
    gc = (codes == 1) | (codes == 2)
    cs = np.cumsum(gc, axis=1, dtype=np.int16)
    w = 12
    cnt = np.empty((B, L), dtype=np.int16)        # G+C among the last 12 bases (fewer at the read start)
    cnt[:, w:] = cs[:, w:] - cs[:, :-w]
    cnt[:, :w] = np.round(cs[:, :w] * (w / np.arange(1, w + 1))).astype(np.int16)
    gb = ((cnt >= 5).astype(np.int8) + (cnt >= 7) + (cnt >= 8))   # 12 x [0.40, 0.55, 0.65] -> 4.8, 6.6, 7.8
    return np.where(tand, gb, np.int8(-1)).astype(np.int8)


def catalogue_bins(rep, contigs: list[str], a: np.ndarray, reverse: bool) -> np.ndarray:
    """GC bin of each read base lying in a catalogue repeat on its haplotype (sequencing order), else -1.
    a = haplotype position of the read's first sequenced base (forward reads) or of its last base + 1
    (reverse reads: read 2 is sequenced from the fragment end backwards)."""
    B = len(a)
    out = np.full((B, L_READ), -1, dtype=np.int8)
    pos = (a[:, None] - 1 - np.arange(L_READ)) if reverse else (a[:, None] + np.arange(L_READ))
    lo, hi = pos.min(axis=1), pos.max(axis=1) + 1
    con = np.asarray(contigs)
    for c in np.unique(con):
        if c not in rep:
            continue
        st, en, g = rep[c]
        rows = np.nonzero(con == c)[0]
        top = np.searchsorted(st, hi[rows]) - 1
        for k in range(4):
            j = top - k
            ok = (j >= 0)
            jj = np.where(ok, j, 0)
            hit = ok & (en[jj] > lo[rows]) & (st[jj] < hi[rows])
            if not hit.any():
                continue
            r = rows[hit]
            js = jj[hit]
            m = (pos[r] >= st[js][:, None]) & (pos[r] < en[js][:, None])
            sub = out[r]
            sub[m] = np.broadcast_to(g[js][:, None], m.shape)[m]
            out[r] = sub
    return out


def add_errors(codes: np.ndarray, gb: np.ndarray, rng, base: float, e: np.ndarray, h: np.ndarray) -> np.ndarray:
    B, L = codes.shape
    inrep = gb >= 0
    gi = np.where(inrep, gb, 0)
    p = np.where(inrep, (1 - (1 - base) * (1 - e[gi])).astype(np.float32), np.float32(base))
    hz = np.where(inrep, h[gi].astype(np.float32), np.float32(0))
    crash = rng.random((B, L), dtype=np.float32) < hz
    has = crash.any(axis=1)
    first = np.where(has, crash.argmax(axis=1), L)
    p[np.arange(L)[None, :] > first[:, None]] = Q_CRASH
    hit = (rng.random((B, L), dtype=np.float32) < p) & (codes < 4)
    out = codes.copy()
    out[hit] = (codes[hit] + rng.integers(1, 4, size=int(hit.sum()), dtype=np.uint8)) % 4
    return out


def first25_bins(codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    f = codes[:, :25]
    return np.minimum((f == 2).sum(axis=1) // 3, 7), np.minimum((f == 1).sum(axis=1) // 3, 7)


def process_batch(L1: list[str], L2: list[str], rep, rng, base, e, h, K) -> tuple[str, str, int, int]:
    """L1, L2: the batch's FASTQ lines (4 per read) of read 1 and read 2."""
    hd1, sq1, pl1, ql1 = L1[0::4], L1[1::4], L1[2::4], L1[3::4]
    hd2, sq2, pl2, ql2 = L2[0::4], L2[1::4], L2[2::4], L2[3::4]
    n = len(hd1)
    c1 = LUT[np.frombuffer("".join(sq1).encode(), dtype=np.uint8).reshape(n, L_READ + 1)[:, :L_READ]]
    c2 = LUT[np.frombuffer("".join(sq2).encode(), dtype=np.uint8).reshape(n, L_READ + 1)[:, :L_READ]]
    # pair kept with the probability learned for its G-quadruplex density (before errors are added)
    keep = rng.random(n) < K[g4_bins(c1, c2)]
    org = [parse(x[1:].split("/", 1)[0].rstrip()) for x in hd1]
    contigs = [o[0] for o in org]
    fs = np.fromiter((o[1] for o in org), dtype=np.int64, count=n)
    fe = np.fromiter((o[2] for o in org), dtype=np.int64, count=n)
    b1 = catalogue_bins(rep, contigs, fs, False)
    b2 = catalogue_bins(rep, contigs, fe, True)
    b1 = np.where(b1 >= 0, b1, tandem_bins(c1))
    b2 = np.where(b2 >= 0, b2, tandem_bins(c2))
    nl = np.full((n, 1), 10, dtype=np.uint8)
    m1 = np.hstack([BASES[add_errors(c1, b1, rng, base, e, h)], nl]).tobytes().decode()
    m2 = np.hstack([BASES[add_errors(c2, b2, rng, base, e, h)], nl]).tobytes().decode()
    w = L_READ + 1
    ks = np.nonzero(keep)[0].tolist()
    o1 = "".join(hd1[i] + m1[i * w:(i + 1) * w] + pl1[i] + ql1[i] for i in ks)
    o2 = "".join(hd2[i] + m2[i * w:(i + 1) * w] + pl2[i] + ql2[i] for i in ks)
    return o1, o2, n, len(ks)


_W: dict = {}


def _init(sid, tag, params, kmodel, base):
    m = json.loads((WORK / "models" / params / "context_errors.json").read_text())
    _W.update(rep=lifted(sid, tag), e=np.asarray(m["e"]), h=np.asarray(m["h"]), base=base,
              K=np.asarray(json.loads((WORK / "models" / kmodel / "g4_keep.json").read_text())["keep"]))


def _batch(args):
    L1, L2, seed = args
    rng = np.random.default_rng(seed)
    return process_batch(L1, L2, _W["rep"], rng, _W["base"], _W["e"], _W["h"], _W["K"])


def _hap(args) -> tuple[int, int]:
    """One haplotype: a reader feeding batches to `workers` processes, results written in order."""
    sid, h_, src, dst, params, base, tag, kmodel, workers = args
    import multiprocessing as mp
    i1 = subprocess.Popen(["pigz", "-dc", "-p", "2", str(src[0])], stdout=subprocess.PIPE, text=True, bufsize=1 << 22)
    i2 = subprocess.Popen(["pigz", "-dc", "-p", "2", str(src[1])], stdout=subprocess.PIPE, text=True, bufsize=1 << 22)
    fo = [open(f"{d}.part", "wb") for d in dst]
    z = [subprocess.Popen(["pigz", "-p", "4", "-c"], stdin=subprocess.PIPE, stdout=fo[k], text=True,
                          bufsize=1 << 22) for k in range(2)]
    a1, a2 = i1.stdout, i2.stdout

    def batches():
        bi = 0
        while True:
            L1 = list(itertools.islice(a1, 4 * BATCH))
            L2 = list(itertools.islice(a2, 4 * BATCH))
            if not L1:
                return
            if len(L1) != len(L2):
                raise RuntimeError("read 1 and read 2 files differ in length")
            yield L1, L2, zlib.crc32(f"{sid}.{h_}.{bi}".encode())
            bi += 1
    n_in = n_out = 0
    with mp.get_context("spawn").Pool(workers, initializer=_init, initargs=(sid, tag, params, kmodel, base)) as pool:
        for o1, o2, n, k in pool.imap(_batch, batches(), chunksize=1):
            z[0].stdin.write(o1)
            z[1].stdin.write(o2)
            n_in += n
            n_out += k
    for p in (i1, i2):
        if p.wait():
            raise RuntimeError(f"pigz -d failed for {src}")
    for k in range(2):
        z[k].stdin.close()
        if z[k].wait():
            raise RuntimeError("pigz failed")
        fo[k].close()
        os.replace(f"{dst[k]}.part", dst[k])
    return n_in, n_out


def mutate(sid: str, src_tag: str, params: str, kmodel: str, base: float, out_tag: str, workers: int = 6) -> None:
    sd, od = WORK / "reads" / src_tag / sid, WORK / "reads" / out_tag / sid
    od.mkdir(parents=True, exist_ok=True)
    jobs = []
    for h_ in (0, 1):
        src = [sd / f"{sid}.{h_}_r{k}.fastq.gz" for k in (1, 2)]
        dst = [od / f"{sid}.{h_}_r{k}.fastq.gz" for k in (1, 2)]
        if not all(d.exists() for d in dst):
            jobs.append((sid, h_, src, dst, params, base, src_tag, kmodel, workers))
    lifted(sid, src_tag)
    t0 = time.time()
    import threading
    res = [None] * len(jobs)

    def run(i):
        res[i] = _hap(jobs[i])
    ts = [threading.Thread(target=run, args=(i,)) for i in range(len(jobs))]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    if any(r is None for r in res):
        raise SystemExit("a haplotype failed")
    n_in, n_out = sum(r[0] for r in res), sum(r[1] for r in res)
    (od / "seq_errors.json").write_text(json.dumps(dict(params=params, composition=kmodel, base=base, source=src_tag,
                                                        pairs_in=n_in, pairs_kept=n_out)))
    log(f"{sid}: {n_out:,} of {n_in:,} pairs kept, errors added, in {time.time() - t0:.0f}s")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["table", "table2", "kmers", "g4", "mutate"])
    ap.add_argument("--frac", type=float, default=0.02)
    ap.add_argument("sample")
    ap.add_argument("--tag", default="standard")
    ap.add_argument("--params", default="HG00514")
    ap.add_argument("--composition", default="HG00514")
    ap.add_argument("--base", type=float, default=0.0)
    ap.add_argument("--out", default="seq4")
    ap.add_argument("--workers", type=int, default=6, help="processes per haplotype")
    a = ap.parse_args()
    if a.cmd == "table":
        table(a.sample)
    elif a.cmd == "g4":
        g4_table(a.sample, a.tag)
    elif a.cmd == "kmers":
        kmer_table(a.sample, a.tag, a.frac, a.workers * 2)
    elif a.cmd == "table2":
        table2(a.sample, a.tag, a.frac, a.workers * 2)
    else:
        mutate(a.sample, a.tag, a.params, a.composition, a.base, a.out, a.workers)


if __name__ == "__main__":
    main()

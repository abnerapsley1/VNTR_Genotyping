"""Invariant k-mers of our danbing-tk graph, for danbing-tk's bias correction.

danbing-tk (Lu et al. 2023, Genome Research) corrects each person's k-mer
counts at each repeat with "invariant k-mers": repeat k-mers that occur the
same number of times in every assembly haplotype used to build the graph.  The
authors ship this list (`ikmer.meta`) only for their own graph, so we rebuild
it for ours (209 training people, 418 haplotypes) the way the paper defines it:

  for each graph locus, count every repeat k-mer in every haplotype's repeat
  sequence (rpgg_290/trfa/*.tr.fasta, with the 700 bp flanks removed exactly as
  vntr2kmers_thread does); a k-mer of pan.tr.kmers is invariant when its count
  is the same (and > 0) in every haplotype that has the locus.

K-mer indices follow pan.reindex.tr.kmers, the order danbing-tk align writes
each sample's *.tr.kmers in (same k-mers per locus as pan.tr.kmers, different
order within a locus; checked: a sample's read counts track the reindexed
graph counts, rank r 0.74, not pan.tr.kmers, rank r 0.14).  Its diploid
  count (2 x the haplotype count) is what danbing-tk-pred divides by.

Haplotypes where the graph has no copy of a locus ("." in OrthoMap.v2.tsv) are
skipped for that locus, since there is nothing to count.

K-mer encoding follows danbing-tk's kmer.hpp: A,C,G,T = 0..3, canonical =
min(forward, reverse complement); only upper-case ACGT form k-mers.

Writes work/danbing/biascorr/ikmer.meta (danbing-tk-pred's binary format, see
tools/danbing-tk/src/pred.h::read_ikmer) and ikmer.npz (index, count, per-locus
cumulative counts) for our own use.

    python src/VNTR_Benchmark/danbing_invariant_kmers.py [--threads 24]
"""
import argparse
import struct
from multiprocessing import Pool
from pathlib import Path

import numpy as np

DB = Path(__file__).resolve().parent / "work" / "danbing"
RPGG = DB / "rpgg_290"
OUT = DB / "biascorr"
K, FS = 21, 700
LOCUS_SHIFT = 42  # key = locus << 42 | kmer (21-mer uses 42 bits)

LUT = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    LUT[b] = i


def read_pan():
    """Sorted (locus,kmer) keys of pan.reindex.tr.kmers, the order index of each, and k-mers per locus."""
    kmers, nk, cur = [], [], -1
    with open(RPGG / "pan.reindex.tr.kmers") as fh:
        for line in fh:
            if line[0] == ">":
                nk.append(0)
                cur += 1
            elif line.strip():
                kmers.append(int(line.split("\t", 1)[0]))
                nk[cur] += 1
    nk = np.asarray(nk, dtype=np.int64)
    loc = np.repeat(np.arange(nk.size, dtype=np.uint64), nk)
    keys = (loc << np.uint64(LOCUS_SHIFT)) | np.asarray(kmers, dtype=np.uint64)
    order = np.argsort(keys, kind="stable")
    return keys[order], order, nk


def canon_kmers(seq: bytes) -> np.ndarray:
    """Canonical k-mers of the repeat part (flanks of FS bp removed) of one record."""
    s = LUT[np.frombuffer(seq, dtype=np.uint8)]
    s = s[FS:len(s) - FS]  # k-mer start positions FS .. len-FS-K, as in VNTR2kmers_thread
    n = s.size - K + 1
    if n <= 0:
        return np.empty(0, dtype=np.uint64)
    bad = (s == 4).astype(np.int64)
    badwin = np.convolve(bad, np.ones(K, dtype=np.int64), "valid") > 0
    v = np.where(s == 4, 0, s).astype(np.uint64)
    f = np.zeros(n, dtype=np.uint64)
    r = np.zeros(n, dtype=np.uint64)
    for j in range(K):
        f = (f << np.uint64(2)) | v[j:j + n]
        r = r | ((np.uint64(3) - v[j:j + n]) << np.uint64(2 * j))
    return np.minimum(f, r)[~badwin]


def hap_counts(args):
    """Counts of each pan k-mer in one haplotype (in pan sorted-key order) and the loci it has."""
    hi, fasta, loci = args
    keys = np.load(OUT / "_pankeys.npy", mmap_mode="r")
    parts, j, seq = [], 0, []

    def flush():
        km = canon_kmers(b"".join(seq))
        parts.append((np.uint64(loci[j]) << np.uint64(LOCUS_SHIFT)) | km)

    with open(fasta, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                if seq:
                    flush()
                    j += 1
                seq = []
            else:
                seq.append(line.strip())
        if seq:
            flush()
            j += 1
    if j != len(loci):
        raise ValueError(f"{fasta.name}: {j} records vs {len(loci)} loci in OrthoMap")
    u, c = np.unique(np.concatenate(parts), return_counts=True)
    pos = np.searchsorted(keys, u)
    pos = np.clip(pos, 0, keys.size - 1)
    hit = keys[pos] == u
    out = np.zeros(keys.size, dtype=np.uint16)
    out[pos[hit]] = np.minimum(c[hit], 65535)
    return hi, out, int((~hit).sum()), int(u.size)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--limit", type=int, default=0, help="only the first N haplotypes (testing)")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    keys, order, nk = read_pan()
    np.save(OUT / "_pankeys.npy", keys)
    nloc = nk.size
    print(f"pan.reindex.tr.kmers: {nloc:,} loci, {keys.size:,} k-mers", flush=True)
    key_loc = (keys >> np.uint64(LOCUS_SHIFT)).astype(np.int64)

    genomes = [g.strip() for g in open(DB / "genomes_290.txt") if g.strip()]
    omap = np.loadtxt(RPGG / "OrthoMap.v2.tsv", dtype=str, delimiter="\t")
    assert omap.shape == (nloc, 2 * len(genomes)), omap.shape
    jobs = []
    for gi, g in enumerate(genomes):
        for h in (0, 1):
            hi = 2 * gi + h
            jobs.append((hi, RPGG / "trfa" / f"{g}.{h}.tr.fasta", np.nonzero(omap[:, hi] != ".")[0]))
    if a.limit:
        jobs = jobs[:a.limit]

    loci_of = {j[0]: j[2] for j in jobs}
    lo = np.full(keys.size, 65535, dtype=np.uint16)
    hi_ = np.zeros(keys.size, dtype=np.uint16)
    nmiss = nall = 0
    with Pool(a.threads) as pool:
        for n, (hi, cnt, miss, tot) in enumerate(pool.imap_unordered(hap_counts, jobs), 1):
            present = np.zeros(nloc, dtype=bool)
            present[loci_of[hi]] = True
            m = present[key_loc]
            np.minimum(lo, np.where(m, cnt, 65535).astype(np.uint16), out=lo)
            np.maximum(hi_, np.where(m, cnt, 0).astype(np.uint16), out=hi_)
            nmiss += miss
            nall += tot
            if n % 20 == 0 or n == len(jobs):
                print(f"{n}/{len(jobs)} haplotypes; k-mers not in graph so far {nmiss:,}/{nall:,}", flush=True)

    inv = (lo == hi_) & (lo > 0)
    # back to pan.reindex.tr.kmers order
    inv_o = np.zeros(keys.size, dtype=bool)
    cnt_o = np.zeros(keys.size, dtype=np.uint16)
    inv_o[order] = inv
    cnt_o[order] = lo
    iki = np.nonzero(inv_o)[0].astype(np.uint32)
    ikmc = (2 * cnt_o[iki]).astype(np.uint32)  # diploid count
    if ikmc.max() > 255:
        print(f"{int((ikmc > 255).sum())} invariant k-mers with diploid count > 255 dropped (uint8 format)")
        keep = ikmc <= 255
        iki, ikmc = iki[keep], ikmc[keep]
    locus_of = np.repeat(np.arange(nloc), nk)
    nik_per = np.bincount(locus_of[iki], minlength=nloc)
    nk_cum = np.cumsum(nk).astype(np.uint32)
    nik_cum = np.cumsum(nik_per).astype(np.uint32)
    print(f"invariant k-mers {iki.size:,}/{keys.size:,}; loci with >=1: {(nik_per > 0).sum():,}/{nloc:,}")

    with open(OUT / "ikmer.meta", "wb") as f:
        f.write(struct.pack("<QQQ", keys.size, iki.size, nloc))
        f.write(nk_cum.astype("<u4").tobytes())
        f.write(nik_cum.astype("<u4").tobytes())
        rec = np.zeros(iki.size, dtype=[("i", "<u4"), ("c", "u1")])
        rec["i"], rec["c"] = iki, ikmc
        f.write(rec.tobytes())
    np.savez(OUT / "ikmer.npz", iki=iki, ikmc=ikmc, nk=nk, nik=nik_per)
    (OUT / "_pankeys.npy").unlink()


if __name__ == "__main__":
    main()

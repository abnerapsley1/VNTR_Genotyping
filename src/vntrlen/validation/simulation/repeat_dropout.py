"""Tuning attempt 2 (phase 1): make simulated fragments that lie in GC-rich tandem repeats as rare as they
are in real Illumina data, by removing simulated read pairs according to their true origin.

Model: a simulated fragment is kept with probability
    keep = exp(-lambda[gc] * bp)
where bp is the number of the fragment's bases that lie in a catalogue repeat (on the haplotype the fragment
came from) and lambda[gc] is a per-base loss rate for that repeat's GC content (5 GC bins).  lambda is
learned from one person by matching the simulated array depth to the real array depth, per GC bin and
repeat-length bin (the length bins are pooled into one lambda per GC bin).  Long repeats show the rate
directly (whole fragment inside: keep = exp(-lambda * fragment length)); short repeats test that the same
rate also holds when the fragment only partly overlaps.

Removing read pairs from the existing simulated CRAM is the same as removing them before alignment
(BWA aligns pairs independently; the simulator makes no duplicates), so no re-simulation is needed.

    python repeat_dropout.py collect HG00514 [--tag standard]   fragments that touch catalogue repeats
    python repeat_dropout.py fit HG00514 [--tag standard]       learn lambda -> models/<sid>/dropout.json
    python repeat_dropout.py apply HG00128 --model HG00514 [--tag standard] [--out dropout]
                                                               -> cram/<out>/<sid>.cram (pairs removed)
(vntrlen env python)

Origin: NEAT names each pair NEAT_generated_<contig>_<chunk>_<fragment start>_<fragment end>_<n>
(0-based, haplotype contig forward strand).  The catalogue repeats are carried to each haplotype through
the haplotype's alignment to GRCh38 (truth.py).  Fragments are collected from the simulated CRAM within
1 kb of each repeat plus all unmapped pairs; a fragment from a repeat that was aligned more than 1 kb from
every catalogue repeat is not seen (rare; it keeps keep = 1).
"""
from __future__ import annotations

import argparse
import bisect
import json
import math
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl
import pysam

from common import REF, SIM, WORK, haplotypes, log, sh

GC_BINS = [0.4, 0.5, 0.6, 0.7]            # -> 5 bins: <=.4, .4-.5, .5-.6, .6-.7, >.7
LEN_BINS = [150, 500, 1500]
PAD = 1000
FEAT = "shipped_GRCh38_v1"


def gc_bin(gc: float) -> int:
    return bisect.bisect_left(GC_BINS, gc)


def catalogue(sid: str) -> pl.DataFrame:
    f = pl.read_parquet(WORK / "features" / "real" / f"{sid}.{FEAT}.features.parquet",
                        columns=["locus_id", "chrom", "array_start0", "array_end0", "array_gc"])
    return f.drop_nulls().with_columns(gcb=pl.col("array_gc").map_elements(gc_bin, return_dtype=pl.Int32))


# --- carry the repeats to each haplotype --------------------------------------------------------------------
def lift(sid: str, h: int, cat: pl.DataFrame) -> pl.DataFrame:
    """Catalogue arrays (GRCh38) -> (contig, start, end, locus_id, gcb) on haplotype h."""
    bam = WORK / "truth" / f"{sid}.{h}.bam"
    if not Path(f"{haplotypes(sid)[h]}.fai").exists():
        sh(f"{SIM}/samtools faidx {haplotypes(sid)[h]}")
    clen = dict(l.split("\t")[:2] for l in open(f"{haplotypes(sid)[h]}.fai"))
    by_chr: dict[str, list] = {}
    for lid, c, s, e, g in cat.select("locus_id", "chrom", "array_start0", "array_end0", "gcb").iter_rows():
        by_chr.setdefault(c, []).append((s, e, lid, g))
    for v in by_chr.values():
        v.sort()
    rows = []
    with pysam.AlignmentFile(str(bam)) as a:
        for r in a.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.reference_name not in by_chr:
                continue
            rs, re_ = r.reference_start, r.reference_end
            regs = by_chr[r.reference_name]
            i = bisect.bisect_left(regs, (rs - 100_000,))
            hits = []
            for x in regs[i:]:
                if x[0] >= re_:
                    break
                if x[0] >= rs and x[1] <= re_:   # whole array inside this alignment
                    hits.append(x)
            if not hits:
                continue
            ct = r.cigartuples
            lead_hard = ct[0][1] if ct[0][0] == 5 else 0
            rpos, qpos, ops, rp, qp = [], [], [], rs, lead_hard
            for op, n in ct:
                rpos.append(rp)
                qpos.append(qp)
                ops.append(op)
                if op in (0, 7, 8):
                    rp += n
                    qp += n
                elif op in (2, 3):
                    rp += n
                elif op in (1, 4):
                    qp += n
            rpos_a = np.array(rpos)
            L = int(clen[r.query_name])

            def q_at(x: int) -> int:
                k = int(np.searchsorted(rpos_a, x, side="right") - 1)
                return int(qpos[k] + (x - rpos[k] if ops[k] in (0, 7, 8) else 0))
            for s, e, lid, g in hits:
                qs, qe = q_at(s), q_at(e)
                if r.is_reverse:
                    qs, qe = L - qe, L - qs
                if qe > qs:
                    rows.append((r.query_name, qs, qe, lid, g))
    return pl.DataFrame(rows, schema=["contig", "start", "end", "locus_id", "gcb"], orient="row")


# --- fragments near the repeats -----------------------------------------------------------------------------
def parse(name: str) -> tuple[str, int, int]:
    p = name[len("NEAT_generated_"):].rsplit("_", 4)
    return p[0], int(p[2]), int(p[3])


def _scan(args) -> list:
    cram, chrom, loci = args
    out = []
    with pysam.AlignmentFile(cram, reference_filename=str(REF)) as a:
        for lid, s, e in loci:
            for r in a.fetch(chrom, max(0, s - PAD), e + PAD):
                if r.is_secondary or r.is_supplementary:
                    continue
                ov = r.get_overlap(s, e) if r.reference_end and r.reference_start < e and r.reference_end > s else 0
                out.append((r.query_name, lid, ov or 0, r.is_duplicate))
    return out


def collect(sid: str, tag: str, workers: int) -> None:
    od = WORK / "dropout" / tag
    od.mkdir(parents=True, exist_ok=True)
    cat = catalogue(sid)
    lifted = []
    for h in (0, 1):
        f = od / f"{sid}.{h}.lifted.parquet"
        if not f.exists():
            lift(sid, h, cat).write_parquet(f)
        lifted.append(pl.read_parquet(f).with_columns(hap=pl.lit(h)))
        log(f"{sid} hap {h}: {lifted[-1].height:,} repeats carried to the haplotype")
    cram = str(WORK / "cram" / tag / f"{sid}.cram")
    jobs = []
    for c, g in cat.group_by("chrom"):
        rows = list(g.select("locus_id", "array_start0", "array_end0").iter_rows())
        for i in range(0, len(rows), 500):
            jobs.append((cram, c[0], rows[i:i + 500]))
    t0 = time.time()
    recs = []
    with ProcessPoolExecutor(workers) as ex:
        for part in ex.map(_scan, jobs, chunksize=1):
            recs += part
    log(f"{sid}: {len(recs):,} read records near repeats in {time.time() - t0:.0f}s")
    reads = pl.DataFrame(recs, schema=["name", "aligned_locus", "array_bp", "dup"], orient="row")
    # unmapped pairs too (their origin may be a repeat)
    un = pysam.AlignmentFile(cram, reference_filename=str(REF))
    names = {r.query_name for r in un.fetch("*")}
    un.close()
    log(f"{sid}: {len(names):,} unmapped read names")
    allnames = pl.concat([reads.select("name"), pl.DataFrame({"name": list(names)})]).unique()
    origin = [parse(n) for n in allnames["name"]]
    frag = allnames.with_columns(contig=pl.Series([o[0] for o in origin]),
                                 fs=pl.Series([o[1] for o in origin]), fe=pl.Series([o[2] for o in origin]))
    # repeat bp in each fragment on its haplotype (by contig): the up to 4 repeats starting nearest before
    # the fragment's end are checked (catalogue repeats rarely nest or crowd closer than that)
    lf = pl.concat(lifted).sort("contig", "start")
    parts = []
    for (c,), fr in frag.group_by("contig"):
        iv = lf.filter(pl.col("contig") == c)
        if not iv.height:
            continue
        st, en = iv["start"].to_numpy(), iv["end"].to_numpy()
        fs, fe = fr["fs"].to_numpy(), fr["fe"].to_numpy()
        top = np.searchsorted(st, fe) - 1
        for k in range(4):
            j = top - k
            ok = j >= 0
            jj = np.where(ok, j, 0)
            hit = ok & (st[jj] < fe) & (en[jj] > fs)
            if hit.any():
                sel = np.nonzero(hit)[0]
                parts.append(pl.DataFrame({
                    "name": fr["name"].to_numpy()[sel], "locus_id": iv["locus_id"].to_numpy()[jj[sel]],
                    "gcb": iv["gcb"].to_numpy()[jj[sel]],
                    "rep_bp": np.minimum(en[jj[sel]], fe[sel]) - np.maximum(st[jj[sel]], fs[sel]),
                    "frag_len": fe[sel] - fs[sel]}))
    ov = pl.concat(parts)
    ov.write_parquet(od / f"{sid}.fragment_repeats.parquet")
    reads.write_parquet(od / f"{sid}.reads_near.parquet")
    log(f"{sid}: {ov['name'].n_unique():,} fragments touch a catalogue repeat on their haplotype")


# --- learn lambda -------------------------------------------------------------------------------------------
def keep_expr(lam: list[float]) -> pl.Expr:
    rate = pl.lit(0.0)
    for g, v in enumerate(lam):
        rate = pl.when(pl.col("gcb") == g).then(pl.lit(v)).otherwise(rate)
    return (-(rate * pl.col("rep_bp"))).exp()


def fragment_keep(ov: pl.DataFrame, lam: list[float]) -> pl.DataFrame:
    """Per fragment: keep probability over all repeats it overlaps (product)."""
    return (ov.with_columns(lk=-(keep_expr(lam).log()))
            .group_by("name").agg(keep=(-pl.col("lk").sum()).exp()))


def fit(sid: str, tag: str) -> None:
    from scipy.optimize import minimize_scalar
    od = WORK / "dropout" / tag
    ov = pl.read_parquet(od / f"{sid}.fragment_repeats.parquet")
    reads = pl.read_parquet(od / f"{sid}.reads_near.parquet").filter(~pl.col("dup") & (pl.col("array_bp") > 0))
    cat = catalogue(sid).with_columns(L=pl.col("array_end0") - pl.col("array_start0"))
    cat = cat.with_columns(lb=pl.col("L").cut(LEN_BINS, labels=["<150", "150-500", "500-1500", "1500+"]))
    feat = lambda d: pl.read_parquet(WORK / "features" / d / f"{sid}.{FEAT}.features.parquet",
                                     columns=["locus_id", "array_depth_d0"])
    dep = (feat("real").join(feat(tag), on="locus_id", suffix="_sim").join(cat, on="locus_id")
           .with_columns(w=pl.col("L")))
    # array-depth weight of each read = its aligned bp in the array of the repeat it was fetched for
    base = reads.rename({"aligned_locus": "locus_id"})
    lam = [0.0] * 5
    res = {}
    for g in range(5):
        cls = dep.filter(pl.col("gcb") == g)
        real = cls.group_by("lb").agg(real=(pl.col("array_depth_d0") * pl.col("w")).sum(),
                                      sim=(pl.col("array_depth_d0_sim") * pl.col("w")).sum())
        rb = base.join(cls.select("locus_id", "lb"), on="locus_id")
        # the fragment's repeat bp in its own repeats (any GC; other bins at their current lambda)
        fo = ov.filter(pl.col("name").is_in(rb["name"].unique().implode()))

        def loss(x: float) -> float:
            l2 = lam.copy()
            l2[g] = x
            k = fragment_keep(fo, l2)
            r = (rb.join(k, on="name", how="left").with_columns(pl.col("keep").fill_null(1.0))
                 .group_by("lb").agg(ratio=(pl.col("array_bp") * pl.col("keep")).sum() / pl.col("array_bp").sum()))
            j = real.join(r, on="lb").with_columns(new=pl.col("sim") * pl.col("ratio"))
            # each length bin counts equally; squared log ratio new/real
            return float(((j["new"] / j["real"]).log() ** 2).mean())
        best = minimize_scalar(loss, bounds=(0.0, 3e-3), method="bounded", options={"xatol": 1e-6})
        lam[g] = float(best.x)
        l2 = lam.copy()
        k = fragment_keep(fo, l2)
        r = (rb.join(k, on="name", how="left").with_columns(pl.col("keep").fill_null(1.0))
             .group_by("lb").agg(ratio=(pl.col("array_bp") * pl.col("keep")).sum() / pl.col("array_bp").sum()))
        j = real.join(r, on="lb").with_columns(before=pl.col("sim") / pl.col("real"),
                                               after=pl.col("sim") * pl.col("ratio") / pl.col("real")).sort("lb")
        res[g] = dict(lam=lam[g], by_length={a: [round(b, 3), round(c, 3)] for a, b, c in
                                              j.select("lb", "before", "after").iter_rows()})
        log(f"GC bin {g}: lambda {lam[g]:.2e}/bp; sim/real array depth before -> after: {res[g]['by_length']}")
    out = WORK / "models" / sid / "dropout.json"
    out.write_text(json.dumps(dict(gc_bins=GC_BINS, lam=lam, fit=res, learned_on=sid, tag=tag), indent=1))
    log(f"-> {out}")


# --- apply --------------------------------------------------------------------------------------------------
def u01(name: str) -> float:
    return zlib.crc32(("drop" + name).encode()) / 2 ** 32


def apply(sid: str, model: str, tag: str, out_tag: str, threads: int) -> None:
    m = json.loads((WORK / "models" / model / "dropout.json").read_text())
    od = WORK / "dropout" / tag
    ov = pl.read_parquet(od / f"{sid}.fragment_repeats.parquet")
    k = fragment_keep(ov, m["lam"])
    u = pl.Series([u01(n) for n in k["name"]])
    drop = k.filter(u >= k["keep"])
    dl = od / f"{sid}.drop_{out_tag}.txt"
    drop.select("name").write_csv(dl, include_header=False)
    log(f"{sid}: {drop.height:,} of {k.height:,} fragments touching repeats removed (model {model})")
    out = WORK / "cram" / out_tag / f"{sid}.cram"
    out.parent.mkdir(parents=True, exist_ok=True)
    src = WORK / "cram" / tag / f"{sid}.cram"
    t0 = time.time()
    sh(f"{SIM}/samtools view -@ {threads} -N ^{dl} -T {REF} -C -o {out}.part {src} && mv {out}.part {out} "
       f"&& {SIM}/samtools index -@ {threads} {out}")
    (WORK / "cram" / out_tag / f"{sid}.dropout.json").write_text(json.dumps(dict(model=model, lam=m["lam"],
                                                                                   removed=drop.height)))
    log(f"{sid}: wrote {out} in {time.time() - t0:.0f}s")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["collect", "fit", "apply"])
    ap.add_argument("sample")
    ap.add_argument("--tag", default="standard")
    ap.add_argument("--model", default=None)
    ap.add_argument("--out", default="dropout")
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    if a.cmd == "collect":
        collect(a.sample, a.tag, a.workers)
    elif a.cmd == "fit":
        fit(a.sample, a.tag)
    else:
        apply(a.sample, a.model or a.sample, a.tag, a.out, a.workers)


if __name__ == "__main__":
    main()

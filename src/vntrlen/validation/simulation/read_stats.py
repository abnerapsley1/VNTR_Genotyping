"""Read-level comparison of a person's real and simulated CRAMs over the same 300 random 50 kb autosomal
windows: mismatch rate per aligned base (NM minus indel bases; includes the person's own variants, which
both have), indel events per read, soft-clipped share of reads, MAPQ-0 share, proper-pair share,
duplicate share, and the error rate by position in the read (mismatches per base, first vs last 10
cycles).  Primary, mapped reads; MAPQ >= 30 for the error measures.

    python read_stats.py HG00514 [--tag standard]        (sim env)
-> work/simulation/scores/read_stats_<tag>.tsv (one row per person x source, appended / replaced)
"""
from __future__ import annotations

import argparse
import random

import numpy as np
import polars as pl
import pysam

from common import CRAM, REF, WORK

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def stats(path, n_win=300, wbp=50_000, seed=11) -> dict:
    ref = pysam.FastaFile(str(REF))
    lens = {c: ref.get_reference_length(c) for c in AUTOSOMES}
    rng = random.Random(seed)
    tot = sum(lens.values())
    wins = []
    for _ in range(n_win):
        x = rng.uniform(0, tot)
        for c in AUTOSOMES:
            if x < lens[c]:
                wins.append((c, int(x), min(lens[c], int(x) + wbp)))
                break
            x -= lens[c]
    wins.sort()
    n = n_q = mm = alb = ind = clip = mq0 = prop = dup = 0
    pos_mm = np.zeros(151)
    pos_n = np.zeros(151)
    with pysam.AlignmentFile(str(path), "rc", reference_filename=str(REF)) as a:
        for c, s, e in wins:
            off = max(0, s - 2000)
            ws = ref.fetch(c, off, min(lens[c], e + 2000)).upper()
            for r in a.fetch(c, s, e):
                if r.is_unmapped or r.is_secondary or r.is_supplementary or r.reference_start < s:
                    continue
                n += 1
                dup += r.is_duplicate
                if r.is_duplicate:
                    continue
                mq0 += r.mapping_quality == 0
                prop += r.is_proper_pair
                ct = r.cigartuples or []
                clip += any(op == 4 for op, _ in ct)
                if r.mapping_quality < 30:
                    continue
                n_q += 1
                ins_del = sum(l for op, l in ct if op in (1, 2))
                ind += sum(1 for op, _ in ct if op in (1, 2))
                al = sum(l for op, l in ct if op in (0, 7, 8))
                alb += al
                mm += max(0, r.get_tag("NM") - ins_del) if r.has_tag("NM") else 0
                if n_q % 20 == 0 and r.query_sequence:            # per-cycle mismatches on a subsample
                    q = r.query_sequence
                    for qp, rp in r.get_aligned_pairs(matches_only=True):
                        k = rp - off
                        if k < 0 or k >= len(ws) or ws[k] == "N":
                            continue
                        cyc = (r.query_length - 1 - qp) if r.is_reverse else qp
                        if cyc < 151:
                            pos_n[cyc] += 1
                            pos_mm[cyc] += q[qp] != ws[k]
    with np.errstate(invalid="ignore", divide="ignore"):
        pr = pos_mm / pos_n
    return dict(reads=n, mismatch_per_base=mm / max(1, alb), indels_per_read=ind / max(1, n_q),
                clipped_share=clip / max(1, n - dup), mapq0_share=mq0 / max(1, n - dup),
                proper_pair_share=prop / max(1, n - dup), duplicate_share=dup / max(1, n),
                mismatch_first10=float(np.nanmean(pr[:10])), mismatch_last10=float(np.nanmean(pr[140:150])))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="+")
    ap.add_argument("--tag", default="standard")
    a = ap.parse_args()
    out = WORK / "scores" / f"read_stats_{a.tag}.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    old = pl.read_csv(out, separator="\t") if out.exists() else None
    rows = []
    for sid in a.people:
        for src, p in (("real", CRAM / f"{sid}.cram"), ("simulated", WORK / "cram" / a.tag / f"{sid}.cram")):
            rows.append(dict(sample_id=sid, source=src, **stats(p)))
            print(rows[-1], flush=True)
    new = pl.DataFrame(rows)
    if old is not None:
        new = pl.concat([old.filter(~pl.col("sample_id").is_in(a.people)), new], how="diagonal_relaxed")
    new.write_csv(out, separator="\t", float_precision=5)


if __name__ == "__main__":
    main()

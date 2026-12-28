"""Read-level comparison inside catalogue repeats, real vs simulated (diagnosis for the tuning attempts).

For a random sample of catalogue repeats in each (repeat GC bin x repeat length bin), reads are taken from
both CRAMs over the repeat +/- 1 kb.  Per class:
  inside reads    reads whose aligned bases lie >= 90% inside the repeat (non-duplicate, primary)
  per inside read mismatches (NM minus indel bases), indel events, soft-clipped bp, MAPQ 0 share
  near reads      all primary non-duplicate reads in the window: mate-unmapped share, soft-clipped share
Mismatches include the person's own variants (both sources have them), so the real-minus-simulated
difference is the sequencing error the simulation lacks.

    python repeat_read_stats.py HG00514 [--tag standard] [--per-class 300]       (vntrlen env)
-> work/simulation/scores/repeat_read_stats_<sid>_<tag>.tsv
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor

import polars as pl
import pysam

from common import CRAM, REF, WORK

FEAT = "shipped_GRCh38_v1"


def _one(args):
    path, rows = args
    out = []
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a:
        for lid, c, s, e, gcb, lb in rows:
            ins = dict(n=0, bp=0, mm=0, indel=0, clip=0, mq0=0)
            near = dict(n=0, mate_un=0, clipped=0, unmapped=0)
            for r in a.fetch(c, max(0, s - 1000), e + 1000):
                if r.is_secondary or r.is_supplementary or r.is_duplicate:
                    continue
                near["n"] += 1
                if r.is_unmapped:          # placed at its mate's position
                    near["unmapped"] += 1
                    continue
                near["mate_un"] += r.mate_is_unmapped
                ct = r.cigartuples
                sc = sum(n for op, n in ct if op == 4)
                near["clipped"] += sc > 0
                al = r.query_alignment_length
                if al and r.get_overlap(s, e) >= 0.9 * (r.reference_end - r.reference_start):
                    ind = [n for op, n in ct if op in (1, 2)]
                    ins["n"] += 1
                    ins["bp"] += al
                    ins["mm"] += r.get_tag("NM") - sum(ind)
                    ins["indel"] += len(ind)
                    ins["clip"] += sc
                    ins["mq0"] += r.mapping_quality == 0
            out.append(dict(locus_id=lid, gcb=gcb, lb=lb, **{f"in_{k}": v for k, v in ins.items()},
                            **{f"near_{k}": v for k, v in near.items()}))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("sample")
    ap.add_argument("--tag", default="standard")
    ap.add_argument("--per-class", type=int, default=300)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    cat = pl.read_parquet(WORK / "features" / "real" / f"{a.sample}.{FEAT}.features.parquet",
                          columns=["locus_id", "chrom", "array_start0", "array_end0", "array_gc"]).drop_nulls()
    cat = cat.with_columns(L=pl.col("array_end0") - pl.col("array_start0"))
    cat = cat.with_columns(gcb=pl.col("array_gc").cut([0.4, 0.55, 0.65], labels=["<=.40", ".40-.55", ".55-.65", ">.65"])
                           .cast(pl.Utf8),
                           lb=pl.col("L").cut([150, 500, 1500], labels=["<150", "150-500", "500-1500", "1500+"])
                           .cast(pl.Utf8))
    samp = pl.concat([g.sample(min(g.height, a.per_class), seed=5) for _, g in cat.group_by("gcb", "lb")])
    rows = list(samp.select("locus_id", "chrom", "array_start0", "array_end0", "gcb", "lb").iter_rows())
    res = []
    for src, p in (("real", CRAM / f"{a.sample}.cram"), (a.tag, WORK / "cram" / a.tag / f"{a.sample}.cram")):
        jobs = [(str(p), rows[i:i + 100]) for i in range(0, len(rows), 100)]
        with ProcessPoolExecutor(a.workers) as ex:
            for part in ex.map(_one, jobs):
                res += [dict(r, source=src) for r in part]
    d = pl.DataFrame(res)
    t = (d.group_by("source", "gcb", "lb")
         .agg(repeats=pl.len(), inside_reads=pl.col("in_n").sum(),
              mismatch_per_kb=1000 * pl.col("in_mm").sum() / pl.col("in_bp").sum(),
              indels_per_read=pl.col("in_indel").sum() / pl.col("in_n").sum(),
              clip_bp_per_read=pl.col("in_clip").sum() / pl.col("in_n").sum(),
              mapq0_share=pl.col("in_mq0").sum() / pl.col("in_n").sum(),
              near_reads=pl.col("near_n").sum(),
              mate_unmapped_pct=100 * pl.col("near_mate_un").sum() / pl.col("near_n").sum(),
              unmapped_pct=100 * pl.col("near_unmapped").sum() / pl.col("near_n").sum(),
              clipped_pct=100 * pl.col("near_clipped").sum() / pl.col("near_n").sum())
         .sort("gcb", "lb", "source"))
    out = WORK / "scores" / f"repeat_read_stats_{a.sample}_{a.tag}.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    t.write_csv(out, separator="\t", float_precision=4)
    with pl.Config(tbl_rows=60, tbl_cols=20, tbl_width_chars=250, float_precision=3):
        print(t)


if __name__ == "__main__":
    main()

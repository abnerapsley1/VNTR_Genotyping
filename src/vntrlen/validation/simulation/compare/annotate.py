"""Phase 1b: describe every catalogue repeat by measurable traits (one row per repeat).

Traits (all from GRCh38, the shipped catalogue or public annotation; none from HG00514's reads):
  - size and motif: reference span, motif length (period), motif GC, motif class
  - base make-up: GC of the array and of +/-150 bp and +/-500 bp flanks; G-runs / C-runs (3+ of the same
    letter) per 100 bp in the array and in array +/-150; CpG per 100 bp; longest single-letter run; share of
    the array in single-letter runs of 6+; share of 50 bp windows below 20% or above 80% GC
  - purity: share of array positions where the base equals the base one motif length further on
  - look-alikes: the array's first and middle 150 bp and each 150 bp flank are aligned to the full GRCh38
    analysis set with bwa mem -a; count of near-perfect hits (score >= 90% of the length) away from the repeat,
    on primary chromosomes and on alt/decoy/HLA contigs
  - segmental duplication identity / copy number, transposable-element share, distance to recombination
    hotspot (from the shipped catalogue annotation, cov_mr_*)
  - distance to the centromere (UCSC hg38 cytoband 'acen') and to the chromosome end
  - the long-read panel's typical length and spread at the repeat
  - per person (HG00514, HG002, HG005): long-read length on each copy minus the reference span

    python annotate.py [--threads 12]          (vntr_analysis env python; bwa from the vntrlen env)
-> work/simulation/compare/repeat_traits.parquet
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import polars as pl
import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import GT, REF, ROOT, WORK  # noqa: E402

OUT = WORK / "compare"
LOCI = ROOT / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
if not LOCI.exists():
    LOCI = WORK / "home" / "models" / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
CYTO = Path("/data/miniconda3/pkgs/bioframe-0.8.0-pyhdfd78af_0/site-packages/bioframe/io/data/hg38.cytoband.tsv")
BWA = "/data/miniconda3/envs/vntrlen/bin/bwa"
G_RUN = re.compile(r"G{3,}")
C_RUN = re.compile(r"C{3,}")
HOMO6 = re.compile(r"(A{6,}|C{6,}|G{6,}|T{6,})")
TRUTH_PEOPLE = {"HG00514": ("HGSVC-phase3__HG00514_h1", "HGSVC-phase3__HG00514_h2"),
                "HG002": ("HPRC-phase2__HG002_mat", "HPRC-phase2__HG002_pat"),
                "HG005": ("HPRC-phase2__HG005_mat", "HPRC-phase2__HG005_pat")}


def gc(s: str) -> float:
    n = sum(1 for c in s if c in "ACGT")
    return (s.count("G") + s.count("C")) / n if n else float("nan")


def longest_run(s: str) -> int:
    best, cur, prev = 0, 0, ""
    for c in s:
        cur = cur + 1 if c == prev else 1
        prev = c
        best = max(best, cur)
    return best


def purity(s: str, p: int) -> float:
    if len(s) <= p or p < 1:
        return float("nan")
    a = np.frombuffer(s.encode(), dtype=np.uint8)
    return float((a[:-p] == a[p:]).mean())


def extreme_windows(s: str, w: int = 50) -> tuple[float, float]:
    if len(s) < w:
        g = gc(s)
        return float(g < 0.2), float(g > 0.8)
    lo = hi = n = 0
    for i in range(0, len(s) - w + 1, w // 2):
        g = gc(s[i:i + w])
        lo += g < 0.2
        hi += g > 0.8
        n += 1
    return lo / n, hi / n


def motif_class(cons: str) -> str:
    if not cons:
        return "unknown"
    g = gc(cons)
    if g >= 0.65:
        return "GC-rich motif"
    if g <= 0.35:
        return "AT-rich motif"
    return "mixed motif"


def sequence_traits(L: pl.DataFrame) -> pl.DataFrame:
    fa = pysam.FastaFile(str(REF))
    rows = []
    for r in L.iter_rows(named=True):
        c, s, e, p = r["chrom"], int(r["start"]), int(r["end"]), int(r["period"])
        clen = fa.get_reference_length(c)
        arr = fa.fetch(c, s, e).upper()
        f150 = fa.fetch(c, max(0, s - 150), s).upper() + fa.fetch(c, e, min(clen, e + 150)).upper()
        f500 = fa.fetch(c, max(0, s - 500), s).upper() + fa.fetch(c, e, min(clen, e + 500)).upper()
        wide = fa.fetch(c, max(0, s - 150), min(clen, e + 150)).upper()
        n = max(len(arr), 1)
        lo, hi = extreme_windows(arr)
        cons = (r["motifs"] or "").split(",")[0]
        rows.append(dict(
            locus_id=r["locus_id"], arr_gc=gc(arr), flank150_gc=gc(f150), flank500_gc=gc(f500),
            arr_grun_per100=100 * len(G_RUN.findall(arr)) / n, arr_crun_per100=100 * len(C_RUN.findall(arr)) / n,
            arr_gcrun_per100=100 * (len(G_RUN.findall(arr)) + len(C_RUN.findall(arr))) / n,
            wide_gcrun_per100=100 * (len(G_RUN.findall(wide)) + len(C_RUN.findall(wide))) / max(len(wide), 1),
            arr_cpg_per100=100 * arr.count("CG") / n, arr_longest_homopolymer=longest_run(arr),
            arr_homopolymer6_share=sum(len(m) for m in HOMO6.findall(arr)) / n,
            arr_lowgc_window_share=lo, arr_highgc_window_share=hi, arr_purity=purity(arr, p),
            motif_gc=gc(cons) if cons else float("nan"), motif_class=motif_class(cons),
            arr_n_share=arr.count("N") / n))
    return pl.DataFrame(rows)


def lookalikes(L: pl.DataFrame, threads: int) -> pl.DataFrame:
    """Near-perfect hits elsewhere for 150 bp pieces of each repeat (bwa mem -a)."""
    fa = pysam.FastaFile(str(REF))
    fq = OUT / "lookalike_pieces.fa"
    sam = OUT / "lookalike_pieces.sam.gz"
    if not sam.exists():
        with open(fq, "w") as fh:
            for r in L.iter_rows(named=True):
                c, s, e = r["chrom"], int(r["start"]), int(r["end"])
                clen = fa.get_reference_length(c)
                pieces = {"lf": (max(0, s - 150), s), "rf": (e, min(clen, e + 150)),
                          "a1": (s, min(e, s + 150))}
                if e - s >= 300:
                    m = (s + e) // 2
                    pieces["am"] = (m - 75, m + 75)
                for k, (a, b) in pieces.items():
                    seq = fa.fetch(c, a, b).upper()
                    if len(seq) >= 40 and seq.count("N") < 5:
                        fh.write(f">{r['locus_id']}|{k}|{c}|{a}|{b}\n{seq}\n")
        subprocess.run(f"{BWA} mem -a -t {threads} -v 1 {REF} {fq} | gzip -1 > {sam}.part && mv {sam}.part {sam}",
                       shell=True, check=True, executable="/bin/bash")
    recs = []
    with pysam.AlignmentFile(str(sam), "r", check_sq=False) as f:
        for a in f:
            if a.is_unmapped:
                continue
            lid, k, c, s0, e0 = a.query_name.split("|")
            qlen = int(e0) - int(s0)
            asc = a.get_tag("AS")
            if asc < 0.9 * qlen:
                continue
            rn = a.reference_name
            same = rn == c and a.reference_end > int(s0) - 2000 and a.reference_start < int(e0) + 2000
            if same:
                continue
            primary_chrom = re.fullmatch(r"chr([0-9]+|X|Y)", rn) is not None
            recs.append((lid, k, primary_chrom))
    d = pl.DataFrame(recs, schema=["locus_id", "piece", "primary"], orient="row")
    agg = d.group_by("locus_id").agg(
        look_flank_primary=((pl.col("piece").is_in(["lf", "rf"])) & pl.col("primary")).sum(),
        look_flank_altdecoy=((pl.col("piece").is_in(["lf", "rf"])) & ~pl.col("primary")).sum(),
        look_array_primary=((pl.col("piece").is_in(["a1", "am"])) & pl.col("primary")).sum(),
        look_array_altdecoy=((pl.col("piece").is_in(["a1", "am"])) & ~pl.col("primary")).sum())
    return L.select("locus_id").join(agg, on="locus_id", how="left").fill_null(0)


def position_traits(L: pl.DataFrame) -> pl.DataFrame:
    cy = pl.read_csv(CYTO, separator="\t")
    cen = cy.filter(pl.col("stain") == "acen").group_by("chrom").agg(cs=pl.col("start").min(), ce=pl.col("end").max())
    clen = cy.group_by("chrom").agg(clen=pl.col("end").max())
    mid = (pl.col("start") + pl.col("end")) / 2
    return (L.select("locus_id", "chrom", "start", "end").join(cen, on="chrom", how="left").join(clen, on="chrom", how="left")
            .with_columns(cen_dist_mb=pl.when(mid < pl.col("cs")).then(pl.col("cs") - mid)
                          .when(mid > pl.col("ce")).then(mid - pl.col("ce")).otherwise(0) / 1e6,
                          end_dist_mb=pl.min_horizontal(mid, pl.col("clen") - mid) / 1e6)
            .select("locus_id", "cen_dist_mb", "end_dist_mb"))


def person_lengths(L: pl.DataFrame) -> pl.DataFrame:
    g = pl.scan_parquet(GT)
    out = L.select("locus_id", ref_span=(pl.col("end") - pl.col("start")))
    for pid, (h1, h2) in TRUTH_PEOPLE.items():
        x = (g.filter(pl.col("vamos_sample").is_in([h1, h2])).select("locus_id", "vamos_sample", "a1_bp").collect()
             .pivot(on="vamos_sample", index="locus_id", values="a1_bp"))
        x = x.select("locus_id", pl.col(h1).alias("h1"), pl.col(h2).alias("h2"))
        out = out.join(x, on="locus_id", how="left").with_columns(
            **{f"{pid}_len_minus_ref": (pl.col("h1") + pl.col("h2")) / 2 - pl.col("ref_span"),
               f"{pid}_longer_copy_bp": pl.max_horizontal("h1", "h2")}).drop("h1", "h2")
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=12)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    L = pl.read_parquet(LOCI)
    keep = ["locus_id", "chrom", "start", "end", "period", "motifs", "cov_consensus_gc", "cov_mr_segdup_identity",
            "cov_mr_segdup_cnv", "cov_is_segdup", "cov_mr_te_frac_locus", "cov_mr_motif_entropy",
            "cov_mr_dist_to_recomb", "cov_n_motifs", "cov_mean_combined_bp", "cov_panel_core90_units", "bp_per_unit"]
    base = L.select([c for c in keep if c in L.columns])
    print("sequence traits ...", flush=True)
    s = sequence_traits(base)
    print("look-alikes ...", flush=True)
    la = lookalikes(base, a.threads)
    pos = position_traits(base)
    pl_ = person_lengths(base)
    t = (base.drop("motifs").join(s, on="locus_id").join(la, on="locus_id").join(pos, on="locus_id")
         .join(pl_, on="locus_id"))
    t.write_parquet(OUT / "repeat_traits.parquet")
    print(t.shape, "->", OUT / "repeat_traits.parquet")
    print(t.describe())


if __name__ == "__main__":
    main()

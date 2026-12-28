"""Repeat lengths in the downloaded assemblies (truth for simulated reads), and the check that they
are the assembly versions the long-read truth (gt_long.parquet) came from.

gt_long.parquet was made by the research pipeline (pipeline/ground_truth/parse_vamos.py) from a
published vamos call set (data/1000Genomes/vamosExpanded_v3.0_GRCh38_oriMotifs.vcf, vamos 2.2.0, one
column per assembly haplotype).  Its producers' exact assembly files and alignment settings are not
recorded there, so the check is empirical: the downloaded haplotypes are aligned to GRCh38 (primary
chromosomes) with minimap2 (-ax asm20 --eqx; supplementary alignments hard-clipped, as -Y made
the BAM ~40 GB per haplotype by repeating whole contig sequences), vamos (2.1.7, contig mode, the same motif file restricted to the shipped
catalogue) is run on them, and each haplotype's repeat lengths are compared with gt_long's.

    python truth.py motifs                     -> work/simulation/truth/catalogue_motifs.tsv
    python truth.py run HG00514 [--hap 0 1] [--threads 16]
                                               -> truth/<s>.<h>.bam, <s>.<h>.vcf, <s>.<h>.parquet
    python truth.py compare                    -> truth/assembly_truth.parquet, truth/agreement.tsv
(run with the vntr_benchmark python: it imports the research pipeline's vamos parser)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import polars as pl

from common import ASM, GT, PEOPLE, ROOT, SIM, VAMOS_MOTIFS, WORK, haplotypes, log, sh

sys.path.insert(0, str(ROOT / "src" / "VNTR_AbsoluteGenotyping"))
from pipeline.ground_truth import parse_vamos as pv  # noqa: E402

T = WORK / "truth"
PRIMARY = WORK / "ref" / "GRCh38_primary.fa"     # chr1-22, X, Y, M of the analysis set (no ALT/decoy)
LOCI = ROOT / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
MOTIFS = T / "catalogue_motifs.tsv"


def motifs() -> None:
    """vamos motif rows of the shipped catalogue repeats (bundle start + 1 == vamos POS, end == END: the
    locus_id coordinates, as parse_vamos's join; all 60,504 catalogue repeats are exact matches)."""
    L = pl.read_parquet(LOCI, columns=["locus_id", "chrom", "start", "end"]).with_columns(pl.col("start") + 1)
    m = (pl.read_csv(VAMOS_MOTIFS, separator="\t", has_header=False, columns=[0, 1, 2, 3],
                     infer_schema_length=0, quote_char=None)
         .select(chrom="column_0", start=pl.col("column_1").cast(pl.Int64), end=pl.col("column_2").cast(pl.Int64),
                 motifs="column_3"))
    j = L.join(m, on=["chrom", "start", "end"], how="inner").unique(["chrom", "start", "end"])
    log(f"{j.height:,} of {L.height:,} catalogue repeats found in the vamos motif file")
    T.mkdir(parents=True, exist_ok=True)
    j.sort("chrom", "start").select("chrom", "start", "end", "motifs").write_csv(MOTIFS, separator="\t",
                                                                                 include_header=False)


def run(sid: str, hap: int, threads: int) -> None:
    fa = haplotypes(sid)[hap]
    bam, vcf = T / f"{sid}.{hap}.bam", T / f"{sid}.{hap}.vcf"
    if not bam.exists():
        log(f"{sid}.{hap}: minimap2 asm20 -> GRCh38 primary")
        sh(f"{SIM}/minimap2 -t {threads} -ax asm20 --eqx --secondary=no -R '@RG\\tID:{sid}_{hap}\\tSM:{sid}_{hap}' "
           f"{PRIMARY} {fa} 2> {T}/{sid}.{hap}.minimap2.log | "
           f"{SIM}/samtools sort -@4 -m 4G -o {bam}.part - && mv {bam}.part {bam} && {SIM}/samtools index {bam}")
    if not vcf.exists():
        log(f"{sid}.{hap}: vamos --contig")
        sh(f"{SIM}/vamos --contig -b {bam} -r {MOTIFS} -s {sid}_{hap} -t {threads} -o {vcf}.part "
           f"> {T}/{sid}.{hap}.vamos.log 2>&1 && mv {vcf}.part {vcf}")
    parse(sid, hap)


def parse(sid: str, hap: int) -> pl.DataFrame:
    out = T / f"{sid}.{hap}.parquet"
    if out.exists() and pl.read_parquet(out).height:     # (an empty one is from the first parser: redo)
        return pl.read_parquet(out)
    L = pl.read_parquet(LOCI, columns=["locus_id", "chrom", "start", "end"])
    key = {(c, s + 1, e): lid for lid, c, s, e in L.iter_rows()}     # bundle start is 0-based; vamos POS 1-based
    rows = []
    # vamos 2.1.7 contig mode writes the haplotype's annotation as ALTANNO_H1 (GT 1/1); the population
    # call set (vamos 2.2.0) has ALTANNO + per-sample GT.  Lengths with parse_vamos's own allele maths.
    for line in open(T / f"{sid}.{hap}.vcf"):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        lid = key.get((f[0], int(f[1]), int(info["END"])))
        ann = info.get("ALTANNO_H1", info.get("ALTANNO"))
        if lid is None or ann is None or ann == ".":
            continue
        units, bp = pv._allele_lengths([ann.split(",")[0]], info["RU"].split(","))
        rows.append((lid, units[0], bp[0]))
    d = pl.DataFrame(rows, schema=["locus_id", "units", "bp"], orient="row")
    d.write_parquet(out)
    log(f"{sid}.{hap}: {d.height:,} catalogue repeats called")
    return d


def compare() -> None:
    """Per person: assembly-derived combined length (both haplotypes called) vs gt_long."""
    sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark"))
    import fit_danbing_length as fdl
    smap = {s["sample_id"]: fdl._clean_vamos_col(s["vamos_column"]) for s in fdl.load_samples(fdl.load_config(None))}
    gt = pl.read_parquet(GT, columns=["locus_id", "vamos_sample", "a1_units", "a2_units", "combined_units",
                                      "combined_bp", "n_haps_called"])
    L = pl.read_parquet(LOCI, columns=["locus_id"])
    parts, rows = [], []
    for sid in PEOPLE:
        fs = [T / f"{sid}.{h}.parquet" for h in (0, 1)]
        if not all(f.exists() for f in fs):
            continue
        h0, h1 = (pl.read_parquet(f) for f in fs)
        a = (L.join(h0.rename({"units": "u0", "bp": "b0"}), on="locus_id", how="left")
             .join(h1.rename({"units": "u1", "bp": "b1"}), on="locus_id", how="left")
             .with_columns(sample_id=pl.lit(sid), asm_units=pl.col("u0") + pl.col("u1"),
                           asm_bp=pl.col("b0") + pl.col("b1")))
        g = gt.filter(pl.col("vamos_sample") == smap[sid]).select(
            "locus_id", gt_units="combined_units", gt_bp="combined_bp", gt_haps="n_haps_called",
            gt_a1="a1_units", gt_a2="a2_units")
        a = a.join(g, on="locus_id", how="left")
        parts.append(a)
        both = a.filter(pl.col("asm_units").is_not_null() & pl.col("gt_units").is_not_null())
        same_pair = both.filter(((pl.col("u0") == pl.col("gt_a1")) & (pl.col("u1") == pl.col("gt_a2")))
                                | ((pl.col("u0") == pl.col("gt_a2")) & (pl.col("u1") == pl.col("gt_a1"))))
        rows.append(dict(
            sample_id=sid, catalogue=a.height,
            asm_called=a.filter(pl.col("asm_units").is_not_null()).height,
            gt_called=a.filter(pl.col("gt_units").is_not_null()).height,
            both_called=both.height,
            same_combined_units=(both["asm_units"] == both["gt_units"]).mean(),
            same_combined_bp=(both["asm_bp"] == both["gt_bp"]).mean(),
            within_1_unit=((both["asm_units"] - both["gt_units"]).abs() <= 1).mean(),
            same_both_alleles=same_pair.height / max(1, both.height),
            asm_only=a.filter(pl.col("asm_units").is_not_null() & pl.col("gt_units").is_null()).height,
            gt_only=a.filter(pl.col("asm_units").is_null() & pl.col("gt_units").is_not_null()).height))
    pl.concat(parts).write_parquet(T / "assembly_truth.parquet")
    r = pl.DataFrame(rows)
    r.write_csv(T / "agreement.tsv", separator="\t", float_precision=4)
    print(r)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["motifs", "run", "compare"])
    ap.add_argument("people", nargs="*")
    ap.add_argument("--hap", nargs="+", type=int, default=[0, 1])
    ap.add_argument("--threads", type=int, default=16)
    a = ap.parse_args()
    if a.cmd == "motifs":
        motifs()
    elif a.cmd == "run":
        for sid in a.people or list(PEOPLE):
            for h in a.hap:
                run(sid, h, a.threads)
    else:
        compare()


if __name__ == "__main__":
    main()

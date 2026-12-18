"""Every variable the shipped vntrlen model uses, with its provenance.

    python src/VNTR_AbsoluteGenotyping/scripts/make_variable_provenance.py
-> src/VNTR_AbsoluteGenotyping/docs/model_variables.csv

Membership in each model component is read from the shipped model files (stack.json,
new_repeat.json) and vntrlen/curves.py, so the list matches what the model uses.  Definitions
follow pipeline/features/signals.py + nuisance.py (short-read measurements, identical in
vntrlen/extract.py), pipeline/covariates/build_locus_covariates.py + model/panel_stats.py
(per-repeat covariates) and scripts/annotation_feature_map.py.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "src" / "vntrlen"))
from vntrlen import curves  # noqa: E402

SET = REPO / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1"
OUT = ROOT / "docs" / "model_variables.csv"

# ---- data sources -------------------------------------------------------------------------
SR = "Short reads: the person's aligned BAM/CRAM (or FASTQ, aligned by vntrlen with BWA-MEM)"
SR_FILE = ("1000 Genomes NYGC CRAMs (training/test; docs/samples_used.csv); "
           "at use: the user's --reads file")
REF = "Reference genome (GRCh38 FASTA)"
REF_FILE = "GRCh38_full_analysis_set_plus_decoy_hla.fa"
BED = "Repeat catalogue (TRCompDB/vamos repeat coordinates and motifs on GRCh38)"
BED_FILE = "data/VNTRAnnotations/v1_VNTR_Annotations_03_07_2026.bed (shipped as default_repeats_GRCh38.bed)"
LR = "Long-read assemblies (vamos genotypes of 416 haplotype-resolved assemblies, TRCompDB)"
LR_FILE = ("data/1000Genomes/vamosExpanded_v3.0_GRCh38_oriMotifs.vcf; panel statistics recomputed without "
           "the validation/test people (pipeline/model/panel_stats.py); shipped in loci.parquet")
TSV = "Repeat catalogue annotation (TRCompDB motif table)"
TSV_FILE = "data/1000Genomes/vamosExpanded_v3.0_GRCh38_oriMotifs.tsv; shipped in loci.parquet"
MR = ("TRCompDB per-repeat annotation table (values compiled by TRCompDB from GRCh38 annotation tracks "
      "and its repeat catalogue)")
MR_FILE = ("data/1000Genomes/mutRate_GRCh38_masterFile.tsv (best overlap >= 0.5); shipped as "
           "trcompdb_annotation.parquet")
MODEL = "Derived inside the model (from the variables above)"

SIG_CODE = "pipeline/features/signals.py (vntrlen/extract.py)"
NUIS_CODE = "pipeline/features/nuisance.py (vntrlen/extract.py)"
COV_CODE = "pipeline/covariates/build_locus_covariates.py (vntrlen/annotate.py at use)"
PANEL_CODE = "pipeline/model/panel_stats.py"

TIER = {"0": "all reads", "1": "reads with mapping quality 1+", "20": "reads with mapping quality 20+",
        "60": "reads with mapping quality 60 (uniquely placed)"}
NORM = " Divided by the flank depth (mapping quality 20+, 2 kb each side), so it does not depend on sequencing depth."


def describe(v: str) -> tuple[str, str, str, str, str]:
    """(family, data source, source file, computed by, plain description)."""
    m = re.fullmatch(r"array_depth_d(\d+)", v)
    if m:
        return ("Read depth", SR, SR_FILE, SIG_CODE,
                f"Average read depth across the repeat, counting {TIER[m[1]]}. A longer repeat collects more reads.")
    m = re.fullmatch(r"array_reads_d(\d+)", v)
    if m:
        return ("Read depth", SR, SR_FILE, SIG_CODE, f"Number of reads that overlap the repeat ({TIER[m[1]]}).")
    m = re.fullmatch(r"flank_depth_d(\d+)_w(\d+)", v)
    if m:
        return ("Read depth", SR, SR_FILE, SIG_CODE,
                f"Average read depth in the {m[2]} bp on each side of the repeat ({TIER[m[1]]}): the local "
                "baseline the repeat is compared with.")
    m = re.fullmatch(r"depth_ratio_d(\d+)_w(\d+)", v)
    if m:
        return ("Read depth", SR, SR_FILE, SIG_CODE,
                f"Depth inside the repeat divided by depth in the {m[2]} bp around it ({TIER[m[1]]}). Above 1 "
                "means more reads than expected, i.e. the repeat is longer than in the reference.")
    if v.startswith("nuis_"):
        d = {"nuis_depth_mean": "Average sequencing depth of the whole sample (mapping quality 20+).",
             "nuis_depth_median": "Median sequencing depth of the whole sample (mapping quality 20+).",
             "nuis_depth_sd": "How much depth varies across the sample's genome.",
             "nuis_insert_median": "The sample's typical DNA fragment length (read-pair insert size).",
             "nuis_insert_mad": "How much fragment length varies in the sample.",
             "nuis_insert_p10": "Fragment length below which 10% of the sample's fragments fall.",
             "nuis_insert_p90": "Fragment length below which 90% of the sample's fragments fall.",
             "nuis_read_length_mode": "The sample's most common read length.",
             "nuis_mapq0_frac_global": "Share of the sample's reads with mapping quality 0 (placed ambiguously).",
             "nuis_n_windows_used": "Number of random genome windows used to measure the values above.",
             "nuis_n_reads_sampled": "Number of reads sampled to measure the values above."}[v]
        return ("Sample sequencing profile", SR, SR_FILE, NUIS_CODE,
                d + " Measured once per sample from 3,000 random 2 kb windows on the autosomes; the same for every repeat.")
    if v.startswith("cov_mr_"):
        d = {"cov_mr_segdup_identity": "How similar the repeat's surroundings are to their closest copy elsewhere in the genome (segmental duplication identity); high means reads can be misplaced.",
             "cov_mr_segdup_cnv": "Whether the repeat lies in a segmental duplication that varies in copy number.",
             "cov_mr_cons_gc": "GC content of the repeat's consensus motif (TRCompDB).",
             "cov_mr_te_frac_locus": "Share of the repeat that overlaps transposable elements.",
             "cov_mr_te_frac_element": "Share of the overlapping transposable element covered by the repeat.",
             "cov_mr_dist_to_recomb": "Distance from the repeat to the nearest recombination hotspot.",
             "cov_mr_size_bp": "Size of the repeat in the TRCompDB catalogue (bp).",
             "cov_mr_period": "Motif length in the TRCompDB catalogue."}.get(v, v)
        return ("Repeat annotation (genome context)", MR, MR_FILE, COV_CODE, d)
    tsv = {"cov_n_motifs": "Number of different motifs the repeat is made of.",
           "cov_motif_len_mean": "Average length of the repeat's motifs.",
           "cov_motif_len_min": "Shortest motif length.", "cov_motif_len_max": "Longest motif length.",
           "cov_motif_len_cv": "How much motif lengths differ: (longest - shortest) / average.",
           "cov_consensus_gc": "GC content of the repeat's consensus motif.",
           "cov_consensus_base_entropy": "How evenly the four bases are used in the consensus motif (low: simple motif like AAAAT).",
           "cov_consensus_len": "Length of the consensus motif.",
           "cov_is_segdup": "1 if the repeat lies in a segmental duplication (a region copied elsewhere in the genome)."}
    if v in tsv:
        return ("Repeat annotation (motifs)", TSV, TSV_FILE, COV_CODE, tsv[v])
    bed = {"period": "Motif length (bp) of the repeat unit, as given in the repeat catalogue.",
           "cov_period": "Motif length (bp) of the repeat unit, as given in the repeat catalogue.",
           "cov_array_span_bp": "Length of the repeat in the reference genome (bp).",
           "cov_log_array_span_bp": "Log of the repeat's length in the reference genome.",
           "cov_ref_units_est": "Number of motif copies in the reference genome: reference length / motif length.",
           "cov_reciprocal_overlap": "How well the long-read genotype record lines up with the repeat's coordinates (1 = exactly; always 1 for user BED repeats)."}
    if v in bed:
        return ("Repeat definition", BED, BED_FILE, COV_CODE, bed[v])
    panel = {"cov_n_called": "Number of panel people with both haplotypes genotyped at this repeat.",
             "cov_n_alleles": "Number of different allele lengths seen in the panel.",
             "cov_h_exp": "Expected heterozygosity: how likely two random copies differ in length.",
             "cov_h_obs": "Observed heterozygosity: share of panel people whose two copies differ.",
             "cov_mean_combined_units": "Average combined length (both copies, motif units) in the panel.",
             "cov_var_combined_units": "Variance of combined length in the panel (units).",
             "cov_min_combined_units": "Shortest combined length in the panel (units).",
             "cov_max_combined_units": "Longest combined length in the panel (units). Also used to cap estimates at 3x.",
             "cov_mean_combined_bp": "Average combined length in the panel (bp).",
             "cov_var_combined_bp": "Variance of combined length in the panel (bp).",
             "cov_n_distinct_hap_units": "Number of different single-copy lengths in the panel.",
             "cov_panel_cn_range_units": "Range of combined length in the panel: longest - shortest (units).",
             "cov_panel_median_units": "Median combined length in the panel (units).",
             "cov_panel_p5_units": "Combined length below which 5% of panel people fall.",
             "cov_panel_p95_units": "Combined length below which 95% of panel people fall.",
             "cov_panel_core90_units": "Spread of the middle 90% of panel people (95th - 5th percentile): how variable the repeat is. Also used to group repeats for interval calibration and reporting.",
             "cov_panel_n_outliers": "Number of panel people far outside the usual range (beyond 2x the core spread).",
             "cov_panel_outlier_frac": "Share of panel people far outside the usual range."}
    if v in panel:
        return ("Long-read panel statistics", LR, LR_FILE, PANEL_CODE,
                panel[v] + " Panel = long-read genotypes of the training people (and other TRCompDB assemblies), never the person being genotyped.")
    sr = {
        "mapq0_frac": "Share of reads in the repeat with mapping quality 0 (could belong elsewhere in the genome).",
        "array_depth_cv": "How uneven the depth is along the repeat (standard deviation / mean, mapping quality 20+).",
        "array_depth_end_mid_ratio": "Depth at the repeat's two ends compared with its middle; a dip in the middle suggests reads cannot reach into a long repeat.",
        "array_depth_d20_norm": "Depth inside the repeat (mapping quality 20+)." + NORM,
        "irr_count": "Number of reads that lie entirely inside the repeat (at least 80% of their 5-letter words match the repeat's motifs). Long repeats produce many such reads.",
        "irr_frac": "Share of the reads overlapping the repeat that lie entirely inside it.",
        "irr_count_norm": "Number of reads entirely inside the repeat." + NORM,
        "partial_repeat_count": "Number of reads that are partly repeat (30-80% motif words): reads crossing the repeat's edge.",
        "partial_repeat_frac": "Share of overlapping reads that are partly repeat.",
        "anchored_irr_count": "Reads entirely inside the repeat whose mate is unmapped or on another chromosome.",
        "anchored_irr_count_norm": "Reads entirely inside the repeat whose mate is unmapped or on another chromosome." + NORM,
        "mate_unmapped_count": "Reads overlapping the repeat whose mate did not align.",
        "mate_unmapped_count_norm": "Reads overlapping the repeat whose mate did not align." + NORM,
        "n_spanning": "Number of read pairs with one read on each side of the repeat (the pair spans it).",
        "n_spanning_norm": "Number of read pairs spanning the repeat." + NORM + " Fewer spanning pairs suggests a repeat too long to span.",
        "spanning_tlen_median": "Median fragment length of the pairs that span the repeat.",
        "spanning_tlen_mad": "How much the fragment lengths of spanning pairs vary.",
        "spanning_tlen_shift": "Median fragment length of spanning pairs minus the sample's typical fragment length: how much the repeat changes the distance between the two reads, i.e. how much longer or shorter it is than in the reference.",
        "spanning_tlen_p10": "10th percentile of the spanning pairs' fragment lengths.",
        "spanning_tlen_p90": "90th percentile of the spanning pairs' fragment lengths.",
        "spanning_tlen_bimodality": "Whether spanning-pair fragment lengths fall into two groups (two copies of different length).",
        "spanning_len_gap": "Largest gap between sorted spanning-pair fragment lengths (middle 80%): another sign of two different copies.",
        "n_anchored_pairs": "Read pairs with one read inside the repeat and its mate outside it.",
        "n_anchored_pairs_norm": "Read pairs with one read inside the repeat and its mate outside." + NORM,
        "clip_left_count": "Reads cut off (soft-clipped by 10+ bp) at the repeat's left edge: sequence that did not match the reference there.",
        "clip_right_count": "Reads cut off (soft-clipped by 10+ bp) at the repeat's right edge.",
        "clip_count_norm": "Reads cut off at either edge of the repeat." + NORM,
        "clip_left_bp_mean": "Average length of the cut-off part at the left edge.",
        "clip_right_bp_mean": "Average length of the cut-off part at the right edge.",
        "discordant_count": "Reads in the repeat whose mate maps to another chromosome or unusually far away.",
        "discordant_count_norm": "Reads in the repeat with an unusually placed mate." + NORM,
        "mc_n_reads_used": "Number of repeat-rich reads used to look at the motif make-up.",
        "mc_n_motifs_observed": "Number of the repeat's known motifs seen in the reads.",
        "mc_entropy": "How evenly the reads' repeat units are spread over the known motifs.",
        "mc_frac_top_motif": "Share of the reads' repeat units that are the most common motif.",
        "mc_frac_ref_consensus": "Share of the reads' repeat units that are the consensus (first) motif.",
        "mc_divergence_from_ref": "How far the motif mix in the reads is from an even mix (total variation distance).",
        "mc_mean_unit_mismatch": "Average share of bases in a repeat unit that differ from the nearest known motif.",
        "pa_spanning_n": "Number of spanning pairs used for the per-copy estimate.",
        "pa_bp_shift_a1": "Spanning pairs split into two groups by fragment length: length change (bp) of the shorter copy vs the reference.",
        "pa_bp_shift_a2": "The same for the longer copy.",
        "pa_units_a1": "Estimated length of the shorter copy (motif units), from spanning pairs.",
        "pa_units_a2": "Estimated length of the longer copy (motif units), from spanning pairs.",
        "pa_mix_separation": "How clearly the spanning pairs split into two length groups.",
        "pa_confidence": "Confidence in the per-copy split (enough pairs, clear split, both groups populated).",
    }
    if v in sr:
        return ("Short-read signal", SR, SR_FILE, SIG_CODE, sr[v])
    if v in ("array_gc", "flank_gc_w2000"):
        return ("Reference sequence", REF, REF_FILE, SIG_CODE,
                {"array_gc": "GC content of the repeat's reference sequence (affects how well it is sequenced).",
                 "flank_gc_w2000": "GC content of the 2 kb of reference sequence just before the repeat."}[v])
    model = {
        "plc_pred": "Stage-1 estimate: the repeat's own curve (ridge regression of the 11 curve signals, then isotonic regression) applied to this person. In training, computed out-of-fold (5 folds of people).",
        "plc_resid_sd": "How far training people fall from this repeat's curve: how reliable the curve is here.",
        "plc_available": "1 if this repeat has a curve (fitted on at least 8 training people with long-read truth), else 0.",
        "transfer_pred": "Estimate from the transfer model: one model across all repeats that uses read signals and repeat annotation but not the repeat's identity or panel statistics.",
        "transfer_ood": "How unusual the repeat's annotation is compared with the training repeats (distance to the nearest training repeats on the 16 annotation variables).",
    }
    if v in model:
        return ("Model-internal estimate", MODEL, "computed at run time from the shipped models (stack/transfer.json, loci.parquet curves)",
                "vntrlen/curves.py, vntrlen/stack.py", model[v])
    return ("?", "?", "?", "?", "?")


# ---- how each variable is computed: the command that produced it and the calculation -------
# Commands are run from src/VNTR_AbsoluteGenotyping in the vntr_analysis conda environment
# (Python 3.12.15, pysam 0.24.1 / HTSlib 1.24, NumPy 2.5.3, polars 2.0.0, scikit-learn 1.9.1,
# SciPy 1.18.1, XGBoost 3.0.5).  The calculations restate the code in the functions named.
CMD_EXTRACT = ("python -m pipeline.cli extract  (per sample: python -m pipeline.cli extract-one --sample <ID>; "
               "pipeline/run/process_sample.py opens the CRAM with pysam.AlignmentFile and the reference with "
               "pysam.FastaFile) -> work/features/<ID>.parquet; joined by python -m pipeline.cli assemble. "
               "At use: vntrlen genotype --reads <file> (vntrlen/extract.py)")
CMD_NUIS = ("python -m pipeline.cli extract (pipeline/features/nuisance.py::estimate_sample_nuisance) -> "
            "work/features/<ID>.nuisance.json; columns prefixed nuis_ by python -m pipeline.cli assemble. "
            "At use: vntrlen genotype (vntrlen/extract.py)")
CMD_COV = ("python -m pipeline.cli ground-truth && python -m pipeline.cli covariates "
           "(pipeline/covariates/build_locus_covariates.py) -> work/covariates/locus_covariates.parquet; prefixed "
           "cov_ by python -m pipeline.cli assemble. At use: shipped loci.parquet / vntrlen/annotate.py")
CMD_PANEL = ("python -m pipeline.cli ground-truth (gt_long.parquet) && python -m pipeline.cli assemble "
             "(pipeline/model/panel_stats.py::panel_stats, excluding the 26 interval-calibration and 52 test people)")
CMD_CAL = "python -m pipeline.cli calibrate (pipeline/model/per_locus_calibration.py; curve code vntrlen/curves.py::fit_ridge)"
CMD_TRANSFER = "python -m pipeline.cli transfer (pipeline/model/calibration_transfer.py)"

READS = ("Reads kept: mapped, primary (not secondary/supplementary), not duplicate-flagged; fetched from the "
         "repeat +/- 11,000 bp. ")
COVTXT = ("cov_T = per-base coverage built from each kept read's aligned blocks (pysam get_blocks; "
          "deletions/soft-clips not counted) for reads with MAPQ >= T. ")
NORMTXT = " norm = flank_depth_d20_w2000 (mean MAPQ>=20 coverage over 2,000 bp each side)."
KMER = ("Motif 5-mers = every 5-mer of (motif+motif) and its reverse complement, over all the repeat's motifs; "
        "frac = share of a read's 5-mer positions (whole read sequence) found in that set. ")
SPAN = ("Pairs counted once, on read 1, mate on the same chromosome and mapped: tlen = |TLEN|; pair interval = "
        "[min(read start, mate start), max(read end, mate start + read length)); it spans the repeat if that "
        "interval starts >= 30 bp before and ends >= 30 bp after it; spanning tlens kept if 0 < tlen < 10 x "
        "the sample's insert median (nuis_insert_median). ")
NUIS = ("3,000 windows of 2,000 bp at random autosomal positions (Python random.Random(20260831); contig chosen "
        "with probability proportional to length, contigs > 10 kb); kept reads as for the repeat signals. ")


def how(v: str) -> tuple[str, str]:
    """(command, calculation) for one variable."""
    m = re.fullmatch(r"array_depth_d(\d+)", v)
    if m:
        return CMD_EXTRACT, READS + COVTXT + f"array_depth_d{m[1]} = mean(cov_{m[1]} over the repeat [start, end))."
    m = re.fullmatch(r"array_reads_d(\d+)", v)
    if m:
        return CMD_EXTRACT, READS + f"Count of kept reads overlapping [start, end) with MAPQ >= {m[1]}."
    m = re.fullmatch(r"flank_depth_d(\d+)_w(\d+)", v)
    if m:
        return CMD_EXTRACT, READS + COVTXT + (f"mean(cov_{m[1]} over [start-{m[2]}, start) joined with "
                                              f"[end, end+{m[2]})).")
    m = re.fullmatch(r"depth_ratio_d(\d+)_w(\d+)", v)
    if m:
        return CMD_EXTRACT, READS + COVTXT + (f"array_depth_d{m[1]} / flank_depth_d{m[1]}_w{m[2]} "
                                              "(missing if the flank depth is ~0).")
    sr = {
        "array_depth_d20_norm": COVTXT + "mean(cov_20 over the repeat) / norm." + NORMTXT,
        "mapq0_frac": "Share of kept reads overlapping the repeat with MAPQ == 0.",
        "array_depth_cv": COVTXT + "sd(cov_20 over the repeat) / mean(cov_20 over the repeat) (numpy std, population).",
        "array_depth_end_mid_ratio": COVTXT + ("mean(cov_20 over the first and last 20% of the repeat) / mean(cov_20 "
                                               "over the middle 60%); repeats >= 6 bp (under 10 bp the middle is the whole repeat)."),
        "irr_count": KMER + "Number of kept reads overlapping the repeat with frac >= 0.80.",
        "irr_frac": KMER + "irr_count / number of kept reads overlapping the repeat.",
        "irr_count_norm": KMER + "irr_count / norm." + NORMTXT,
        "partial_repeat_count": KMER + "Number of kept reads overlapping the repeat with 0.30 <= frac < 0.80.",
        "partial_repeat_frac": KMER + "partial_repeat_count / number of kept reads overlapping the repeat.",
        "anchored_irr_count": KMER + "Reads with frac >= 0.80 that are paired and whose mate is unmapped or on another chromosome.",
        "anchored_irr_count_norm": KMER + "anchored_irr_count / norm." + NORMTXT,
        "mate_unmapped_count": "Paired kept reads overlapping the repeat whose mate is unmapped (both reads of a pair can count).",
        "mate_unmapped_count_norm": "mate_unmapped_count / norm." + NORMTXT,
        "n_spanning": SPAN + "Number of spanning pairs kept.",
        "n_spanning_norm": SPAN + "n_spanning / norm." + NORMTXT,
        "spanning_tlen_median": SPAN + "median(spanning tlen).",
        "spanning_tlen_mad": SPAN + "median(|tlen - median(tlen)|) (unscaled).",
        "spanning_tlen_shift": SPAN + "median(spanning tlen) - nuis_insert_median.",
        "spanning_tlen_p10": SPAN + "numpy.percentile(spanning tlen, 10) (linear interpolation).",
        "spanning_tlen_p90": SPAN + "numpy.percentile(spanning tlen, 90).",
        "spanning_tlen_bimodality": SPAN + ("Sarle's bimodality coefficient (g1^2 + 1) / (g2 + 3(n-1)^2/((n-2)(n-3))), "
                                            "g1, g2 = sample skewness and excess kurtosis of z-scored tlen; needs n >= 8."),
        "spanning_len_gap": SPAN + "Largest difference between neighbouring sorted tlens within the 10th-90th percentile ranks; needs n >= 6.",
        "n_anchored_pairs": ("Read-1 pairs fetched around the repeat (mate mapped, same chromosome) where exactly one of "
                             "[read start, read end) and [mate start, mate start + read length) overlaps the repeat."),
        "n_anchored_pairs_norm": "n_anchored_pairs / norm." + NORMTXT,
        "clip_left_count": ("Soft clips >= 10 bp (first/last CIGAR op = S): a leading clip on a read starting within period+20 "
                            "bp of the repeat start (and >= start-5), or a trailing clip on a read ending within 20 bp of the "
                            "repeat start. Count of such clips."),
        "clip_right_count": ("Soft clips >= 10 bp: a leading clip on a read starting within 20 bp of the repeat end, or a "
                             "trailing clip on a read ending within period+20 bp of the repeat end (and <= end+5). Count."),
        "clip_count_norm": "(clip_left_count + clip_right_count) / norm." + NORMTXT,
        "clip_left_bp_mean": "Mean length (bp) of the clips counted in clip_left_count.",
        "clip_right_bp_mean": "Mean length (bp) of the clips counted in clip_right_count.",
        "discordant_count": ("Read-1 reads overlapping the repeat whose mate maps to another chromosome, plus spanning pairs "
                             "overlapping the repeat with tlen >= 10 x nuis_insert_median."),
        "discordant_count_norm": "discordant_count / norm." + NORMTXT,
    }
    mc = ("Reads overlapping the repeat with frac >= 0.30 (" + KMER.strip() + ") are cut into consecutive non-overlapping "
          "windows of length period; each window is assigned the nearest known motif of the same length by Hamming "
          "distance; p = share of windows per motif (K known motifs). ")
    mcd = {"mc_n_reads_used": "Number of reads used.", "mc_n_motifs_observed": "Number of motifs with >= 1 window.",
           "mc_entropy": "-sum(p log2 p) over motifs with p > 0.", "mc_frac_top_motif": "max(p).",
           "mc_frac_ref_consensus": "p of the consensus motif (the first motif if the consensus is not in the list).",
           "mc_divergence_from_ref": "0.5 * sum(|p - 1/K|): total variation distance from an even mix.",
           "mc_mean_unit_mismatch": "mean(Hamming distance / period) over windows."}
    pa = (SPAN + "Needs >= 10 spanning pairs. s = sorted(tlen - nuis_insert_median); exact 1-D two-means split (split "
          "point minimising the within-group sum of squares SS, each group >= 2); m1, m2 = group means; "
          "pooled_sd = sqrt(SS/n); ref_span = end - start. ")
    pad = {"pa_spanning_n": SPAN + "Number of spanning pairs (= n_spanning).",
           "pa_bp_shift_a1": pa + "m1 (shorter group).", "pa_bp_shift_a2": pa + "m2 (longer group).",
           "pa_units_a1": pa + "max(0, ref_span + m1) / period.", "pa_units_a2": pa + "max(0, ref_span + m2) / period.",
           "pa_mix_separation": pa + "|m2 - m1| / pooled_sd.",
           "pa_confidence": pa + "min(1, n/40) * min(1, separation/2) * (smaller group size / larger group size)."}
    if v in sr:
        return CMD_EXTRACT, READS + sr[v]
    if v in mcd:
        return CMD_EXTRACT, READS + mc + mcd[v]
    if v in pad:
        return CMD_EXTRACT, READS + pad[v]
    if v in ("array_gc", "flank_gc_w2000"):
        rng = "[start, end)" if v == "array_gc" else "[start-2000, start)"
        return CMD_EXTRACT, (f"pysam.FastaFile.fetch(chrom, {rng}) of GRCh38_full_analysis_set_plus_decoy_hla.fa, "
                             "upper-cased: (count G + count C) / count of A,C,G,T.")
    if v.startswith("nuis_"):
        d = {"nuis_depth_mean": "mean over windows of each window's mean MAPQ>=20 coverage (aligned blocks).",
             "nuis_depth_median": "median over windows of the window mean MAPQ>=20 coverage.",
             "nuis_depth_sd": "numpy.std (population) over windows of the window mean MAPQ>=20 coverage.",
             "nuis_insert_median": "median |TLEN| of read-1 proper pairs with 0 < |TLEN| < 2,000.",
             "nuis_insert_mad": "median(|TLEN - median|) of the same pairs (unscaled).",
             "nuis_insert_p10": "numpy.percentile(|TLEN|, 10) of the same pairs.",
             "nuis_insert_p90": "numpy.percentile(|TLEN|, 90) of the same pairs.",
             "nuis_read_length_mode": "most frequent read length (query_length, else inferred) over kept reads.",
             "nuis_mapq0_frac_global": "kept reads with MAPQ 0 / all kept reads in the windows.",
             "nuis_n_windows_used": "number of windows fetched successfully.",
             "nuis_n_reads_sampled": "number of kept reads in the windows."}[v]
        return CMD_NUIS, NUIS + d
    mr_src = {"cov_mr_segdup_identity": "segDupIdentity", "cov_mr_segdup_cnv": "segDupCNV", "cov_mr_cons_gc": "consGC",
              "cov_mr_te_frac_locus": "op1", "cov_mr_te_frac_element": "op2", "cov_mr_dist_to_recomb": "dist2Recom",
              "cov_mr_size_bp": "size", "cov_mr_period": "period"}
    if v in mr_src:
        return CMD_COV, (f"Column '{mr_src[v]}' of mutRate_GRCh38_masterFile.tsv, copied as a number from the table row "
                         "assigned to the repeat: each table row goes to the catalogue repeat with the highest reciprocal "
                         "overlap (min(overlap/len_row, overlap/len_repeat)) >= 0.5; the first row assigned to a repeat is "
                         "kept (join_streamed_tsv).")
    tsvd = {"cov_n_motifs": "number of comma-separated motifs in column 4 (motifs)",
            "cov_motif_len_mean": "mean motif length (bp)", "cov_motif_len_min": "shortest motif length (bp)",
            "cov_motif_len_max": "longest motif length (bp)",
            "cov_motif_len_cv": "(cov_motif_len_max - cov_motif_len_min) / cov_motif_len_mean",
            "cov_consensus_gc": "(G + C) / (A+C+G+T count) of the consensus motif (column 8)",
            "cov_consensus_base_entropy": "-sum(p_b log2 p_b) over the base frequencies of A, C, G, T in the consensus motif (0-2 bits)",
            "cov_consensus_len": "length (bp) of the consensus motif",
            "cov_is_segdup": "1 if column 13 (genomic_context) contains 'segDup', 0 if it does not, missing if the repeat has no row"}
    if v in tsvd:
        return CMD_COV, ("vamosExpanded_v3.0_GRCh38_oriMotifs.tsv (no header; columns chrom, start, end, motifs, ..., "
                         "consensus, ..., genomic_context), joined to the repeat on exact chrom:start-end "
                         f"(load_vamos_tsv): {tsvd[v]}.")
    bedd = {"period": "column 6 (period) of the catalogue BED, as an integer; carried with each repeat into feature extraction",
            "cov_period": "column 6 (period) of the catalogue BED (pipeline/ground_truth/parse_vamos.py::load_bed)",
            "cov_array_span_bp": "end - start of the catalogue BED",
            "cov_log_array_span_bp": "ln(max(1, end - start))",
            "cov_ref_units_est": "(end - start) / period (parse_vamos.py)",
            "cov_reciprocal_overlap": ("1.0 if a vamos VCF record matches the repeat exactly (POS == start, INFO END == end); "
                                       "else the reciprocal overlap min(overlap/len_record, overlap/len_repeat) of the best "
                                       "overlapping record, required >= 0.90 (parse_vamos.py)")}
    if v in bedd:
        return (CMD_COV if v != "period" else CMD_EXTRACT), f"Catalogue BED v1_VNTR_Annotations_03_07_2026.bed: {bedd[v]}."
    panel = ("From work/ground_truth/gt_long.parquet (parse_vamos.py: per person and repeat, haplotype length in units = "
             "number of '-'-separated motif tokens in ALTANNO[GT-1] of the vamos VCF), people in the 26 interval-calibration "
             "and 52 test sets removed. 'combined' = a1_units + a2_units, only where both haplotypes are called. ")
    pd_ = {"cov_n_called": "count of people with combined length",
           "cov_n_alleles": "number of distinct vamos allele indices (GT values) carried by the remaining people's haplotypes",
           "cov_h_exp": "1 - sum(p_u^2), p_u = share of called haplotypes with length u units",
           "cov_h_obs": "share of people with combined length whose a1_units != a2_units",
           "cov_mean_combined_units": "mean(combined units)", "cov_var_combined_units": "var(combined units) (sample, ddof=1)",
           "cov_min_combined_units": "min(combined units)", "cov_max_combined_units": "max(combined units)",
           "cov_mean_combined_bp": "mean(combined bp), bp = summed motif lengths of the tokens",
           "cov_var_combined_bp": "var(combined bp) (ddof=1)",
           "cov_n_distinct_hap_units": "number of distinct values of the longer haplotype's length (hap_hi_units) over all remaining panel people (polars n_unique, which also counts 'missing' as one value where any person has no haplotype called)",
           "cov_panel_cn_range_units": "max - min of combined units",
           "cov_panel_median_units": "median(combined units)",
           "cov_panel_p5_units": "5th percentile of combined units (polars quantile, 'nearest')",
           "cov_panel_p95_units": "95th percentile of combined units ('nearest')",
           "cov_panel_core90_units": "p95 - p5 of combined units",
           "cov_panel_n_outliers": "count of people with combined > p95 + w or < p5 - w, w = 2 * max(core90, 1)",
           "cov_panel_outlier_frac": "cov_panel_n_outliers / cov_n_called"}
    if v in pd_:
        return CMD_PANEL, panel + pd_[v] + "."
    sig11 = ", ".join(curves.SIGNAL_SHORTLIST)
    model = {
        "plc_pred": (CMD_CAL, (f"Per repeat, on training people with truth (>= 8): the 11 signals ({sig11}) are median-"
                               "imputed and z-scored per repeat, combined by sklearn RidgeCV(alphas=numpy.logspace(-2, 3, 12)) "
                               "into one score; sklearn IsotonicRegression(increasing='auto', out_of_bounds='clip') maps score -> "
                               "combined units; outside the training score range a Theil-Sen line (scipy.stats.theilslopes) is "
                               "used; clipped at 0. Repeats where every training person has the same length return that "
                               "length. Training rows get out-of-fold values (5 folds of people); shipped curves are refitted "
                               "on all 212 training people (vntrlen/curves.py; 8 single-end signals for single-end data).")),
        "plc_resid_sd": (CMD_CAL, "numpy.std(truth - isotonic fit) over the training people used to fit the repeat's curve."),
        "plc_available": ("python -m pipeline.cli global (pipeline/model/global_residual.py)",
                          "1 if plc_pred is present for the person and repeat, else 0."),
        "transfer_pred": (CMD_TRANSFER, ("expm1(XGBoost regressor prediction) from the 115 transfer inputs (short-read, "
                                         "reference-anchored and the 3 cov_consensus_* motif inputs), trained on log1p(combined "
                                         "units) of training people x training repeats; training rows get 5-fold cross-fit "
                                         "(out-of-fold) values; clipped at 0.")),
        "transfer_ood": (CMD_TRANSFER, ("Per repeat: its 16 cov_ transfer inputs z-scored with the training repeats' mean "
                                        "and sd (missing -> 0); mean Euclidean distance to the 5 nearest training repeats "
                                        "(sklearn NearestNeighbors(n_neighbors=5)). calibration_transfer.py::_ood_scores; "
                                        "at use vntrlen/stack.py::ood_scores with the stored ood.npz.")),
    }
    if v in model:
        return model[v]
    return "?", "?"


SUPER = {"Read depth": "Short-read derived", "Short-read signal": "Short-read derived",
         "Sample sequencing profile": "Short-read derived",
         "Long-read panel statistics": "Long-read assembly derived",
         "Repeat annotation (motifs)": "Long-read assembly derived",
         "Truth": "Long-read assembly derived",
         "Repeat definition": "Reference-anchored annotation", "Reference sequence": "Reference-anchored annotation",
         "Repeat annotation (genome context)": "Reference-anchored annotation",
         "Model-internal estimate": "Model-derived (combines short-read signals with curves learned from long-read truth)"}
SUPER_BY_VAR = {"cov_is_segdup": "Reference-anchored annotation",                  # segmental-duplication annotation
                "cov_reciprocal_overlap": "Long-read assembly derived"}   # fit of the long-read record to the repeat


def main() -> None:
    st = json.loads((SET / "stack" / "stack.json").read_text())
    nr = json.loads((SET / "stack" / "new_repeat" / "new_repeat.json").read_text())
    stage2, transfer, ood = st["features"], set(st["transfer_features"]), set(st["ood_columns"])
    newr = set(nr["features"])
    pe, se = set(curves.SIGNAL_SHORTLIST), set(curves.SE_SHORTLIST)
    order = list(dict.fromkeys(list(curves.SIGNAL_SHORTLIST) + stage2 + nr["features"]))
    rows = []
    for v in order:
        fam, src, f, code, desc = describe(v)
        cmd, calc = how(v)
        roles = []
        if v in pe:
            roles.append("Stage 1 curve (paired-end)" + ("" if v in se else "; not in the single-end curve"))
        if v in transfer:
            roles.append("Transfer model")
        if v in ood:
            roles.append("Out-of-range score")
        if v in stage2:
            roles.append("Stage 2 (XGBoost estimate + 90% interval)")
        if v in newr:
            roles.append("New-repeat model")
        rows.append(dict(variable=v, superfamily=SUPER_BY_VAR.get(v, SUPER.get(fam, "?")), family=fam, data_source=src, source_file=f, computed_by=code,
                         command=cmd, computation=calc, what_it_measures=desc, used_in="; ".join(roles),
                         per="sample" if v.startswith("nuis_") else
                         "repeat" if v.startswith("cov_") or v in ("period", "array_gc", "flank_gc_w2000") else
                         "person x repeat"))
    rows.append(dict(variable="combined_units (training target)", superfamily=SUPER["Truth"], family="Truth", data_source=LR,
                     source_file="data/1000Genomes/vamosExpanded_v3.0_GRCh38_oriMotifs.vcf",
                     computed_by="pipeline/ground_truth/parse_vamos.py",
                     command="python -m pipeline.cli ground-truth (pipeline/ground_truth/parse_vamos.py)",
                     computation=("vamos VCF record matched to the repeat (exact POS/END, else best reciprocal overlap >= 0.90); "
                                  "for each person, GT a/b (1-based) -> haplotype units = number of '-'-separated motif tokens "
                                  "in ALTANNO[a-1] and ALTANNO[b-1]; combined_units = sum of the two, only when both are called."),
                     what_it_measures="What the model learns to predict: the length of both copies of the repeat added together, in motif units, from the person's long-read assembly. Only people with both haplotypes genotyped.",
                     used_in="Training target (all models); scoring", per="person x repeat"))
    df = pl.DataFrame(rows)
    df.write_csv(OUT)
    print(f"wrote {OUT} ({df.height} rows)")
    print(df.group_by("superfamily", "family").len().sort("superfamily", "len", descending=[False, True]))
    bad = df.filter((pl.col("family") == "?") | (pl.col("command") == "?"))
    if bad.height:
        print("UNDESCRIBED:", bad["variable"].to_list())


if __name__ == "__main__":
    main()

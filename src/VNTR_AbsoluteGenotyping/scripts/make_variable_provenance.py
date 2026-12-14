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
        "plc_available": "1 if this repeat has a curve (fitted on at least 20 training people), else 0.",
        "transfer_pred": "Estimate from the transfer model: one model across all repeats that uses read signals and repeat annotation but not the repeat's identity or panel statistics.",
        "transfer_ood": "How unusual the repeat's annotation is compared with the training repeats (distance to the nearest training repeats on the 16 annotation variables).",
    }
    if v in model:
        return ("Model-internal estimate", MODEL, "computed at run time from the shipped models (stack/transfer.json, loci.parquet curves)",
                "vntrlen/curves.py, vntrlen/stack.py", model[v])
    return ("?", "?", "?", "?", "?")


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
                         what_it_measures=desc, used_in="; ".join(roles),
                         per="sample" if v.startswith("nuis_") else
                         "repeat" if v.startswith("cov_") or v in ("period", "array_gc", "flank_gc_w2000") else
                         "person x repeat"))
    rows.append(dict(variable="combined_units (training target)", superfamily=SUPER["Truth"], family="Truth", data_source=LR,
                     source_file="data/1000Genomes/vamosExpanded_v3.0_GRCh38_oriMotifs.vcf",
                     computed_by="pipeline/ground_truth/parse_vamos.py",
                     what_it_measures="What the model learns to predict: the length of both copies of the repeat added together, in motif units, from the person's long-read assembly. Only people with both haplotypes genotyped.",
                     used_in="Training target (all models); scoring", per="person x repeat"))
    df = pl.DataFrame(rows)
    df.write_csv(OUT)
    print(f"wrote {OUT} ({df.height} rows)")
    print(df.group_by("superfamily", "family").len().sort("superfamily", "len", descending=[False, True]))
    bad = df.filter(pl.col("family") == "?")
    if bad.height:
        print("UNDESCRIBED:", bad["variable"].to_list())


if __name__ == "__main__":
    main()

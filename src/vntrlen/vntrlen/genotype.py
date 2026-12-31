"""vntrlen genotype — combined repeat length (both alleles) per sample and repeat.

Each BED repeat is genotyped with the model of the catalogue repeat it matches (exactly or
by overlap, store.match), or else with the new-repeat model (newrepeat.py; never PASS).

Outputs in --out:
  genotypes.tsv            one row per sample x repeat (separate sample_id and locus_id columns;
                           model_locus_id and match say which model was used)
  genotypes_matrix.tsv     repeats x samples, point estimates in repeat units
  skipped_repeats.tsv      BED repeats that could not be genotyped, with the reason
  run_info.json            inputs, reference fingerprint, model sets, sample conditions, versions

--coords hg19|CHM13: the BED is read in that build and converted to GRCh38 (the models' build) for
matching; results are reported back in that build (liftover.py).  Without a BED, the catalogue is
converted to that build for output.  Repeats that cannot be converted are skipped, with the reason.
"""
from __future__ import annotations

import os
import json
from pathlib import Path

import numpy as np
import polars as pl

from . import (__version__, align, annotate, bed as bedmod, checks, conditions, curves, depthcheck, download,
               extract, gccorrect, selfcal,
               liftover, newrepeat, paths, stack, store)

MAX_REF_N_FRAC = 0.5   # new repeats over reference gaps are skipped
# estimates are capped at this multiple of the longest length the long-read panel has at the repeat:
# a near-zero denominator in a depth ratio (e.g. flanks the aligner left at mapping quality 0) can
# otherwise extrapolate to absurd lengths.  At 3x no call of the 52 test people changes (VALIDATION.md, Test 3).
CAP_FACTOR = 3.0
CAP_FLAG = "estimate_capped"
OUT_COLUMNS = ["sample_id", "locus_id", "chrom", "start", "end", "period", "est_units", "est_bp",
               "ci90_lo_units", "ci90_hi_units", "ci90_lo_bp", "ci90_hi_bp", "tier", "flags",
               "model_set", "model_version", "est_units_unadjusted", "held_at_usual"]
# validation only: also write each call's log1p point / 5% / 95% before the conformal interval shift,
# and its interval group (used to calibrate the depth-aware check)
KEEP_RAW_ENV = "VNTRLEN_KEEP_RAW"
RAW_COLUMNS = ["raw_lp", "raw_lo", "raw_hi", "interval_group"]
# validation only: a directory to which each sample's extracted read signals (before any correction)
# and sequencing profile are copied, for studying platform effects (robustness_plan.md, idea 2)
DUMP_FEATURES_ENV = "VNTRLEN_DUMP_FEATURES"


def _out_columns() -> list[str]:
    return OUT_COLUMNS + (RAW_COLUMNS if os.environ.get(KEEP_RAW_ENV) else [])


def tiers(df: pl.DataFrame) -> pl.DataFrame:
    width_rel = (pl.col("ci90_hi_units") - pl.col("ci90_lo_units")) / pl.max_horizontal(pl.col("est_units"), pl.lit(1.0))
    return df.with_columns(tier=pl.when(~pl.col("est_units").is_finite() | (pl.col("extraction_ok") != 1.0))
                           .then(pl.lit("NA"))
                           .when((width_rel <= 1.0) & ~pl.col("curve_outside_range")).then(pl.lit("PASS"))
                           .otherwise(pl.lit("LOW_CONF")))


_PARSED: dict[int, dict] = {}


def parsed_curves(loci: pl.DataFrame) -> dict:
    """locus_id -> parsed curves, cached per loci table."""
    key = id(loci)
    if key not in _PARSED:
        _PARSED[key] = {l: curves.loads(c) for l, c in zip(loci["locus_id"].to_list(), loci["curves"].to_list())}
    return _PARSED[key]


def add_curve_estimates(feat: pl.DataFrame, loci: pl.DataFrame, single_end: bool) -> pl.DataFrame:
    """plc_pred / plc_resid_sd / plc_available / curve_outside_range from each repeat's stored curves."""
    pc = parsed_curves(loci)
    n = feat.height
    pred, rsd, out = np.full(n, np.nan), np.full(n, np.nan), np.zeros(n, dtype=bool)
    cols = {c: feat[c].cast(pl.Float64).to_numpy() for c in curves.SIGNAL_SHORTLIST if c in feat.columns}
    for i, lid in enumerate(feat["locus_id"].to_list()):
        c = pc.get(lid)
        if not c:
            continue
        entry = c.get("se" if single_end else "pe") or c.get("pe") or c.get("se")
        if not entry:
            continue
        rsd[i] = entry[1]["resid_sd"]     # the repeat's curve reliability, even if this person's signal is missing
        pv, ov = curves.predict_entry(entry, {k: v[i:i + 1] for k, v in cols.items()})
        if np.isfinite(pv[0]):
            pred[i], out[i] = pv[0], bool(ov[0])
    return feat.with_columns(plc_pred=pl.Series(pred), plc_resid_sd=pl.Series(rsd),
                             plc_available=pl.Series(np.isfinite(pred).astype(float)),
                             curve_outside_range=pl.Series(out))


def cap_estimates(df: pl.DataFrame) -> pl.DataFrame:
    """Cap est_units (and the interval) at CAP_FACTOR x the panel's longest length; adds `capped`."""
    if "cov_max_combined_units" not in df.columns:
        return df.with_columns(capped=pl.lit(False))
    cap = pl.col("cov_max_combined_units").cast(pl.Float64) * CAP_FACTOR
    hit = (cap.is_finite() & (cap > 0) & (pl.col("est_units") > cap)).fill_null(False)
    if "est_units_unadjusted" in df.columns:
        over = (cap.is_finite() & (cap > 0) & (pl.col("est_units_unadjusted") > cap)).fill_null(False)
        df = df.with_columns(est_units_unadjusted=pl.when(over).then(cap).otherwise(pl.col("est_units_unadjusted")))
    return df.with_columns(
        est_units=pl.when(hit).then(cap).otherwise(pl.col("est_units")),
        ci90_lo_units=pl.when(hit).then(pl.min_horizontal("ci90_lo_units", cap)).otherwise(pl.col("ci90_lo_units")),
        ci90_hi_units=pl.when(hit).then(cap).otherwise(pl.col("ci90_hi_units")),
        capped=hit)


NUM_COLS = ("est_units", "est_bp", "ci90_lo_units", "ci90_hi_units", "ci90_lo_bp", "ci90_hi_bp", "est_units_unadjusted")
SEX_FLAGS = dict(one_x="one_copy_chrX", y="chrY_untrained", no_y="no_chrY_in_sample",
                 unclear="sex_chromosome_copies_unclear")


def sex_adjust(df: pl.DataFrame, sc: dict | None) -> pl.DataFrame:
    """Sex chromosomes (conditions.sex_chromosomes): one-copy chrX/chrY calls are halved to the length
    of that one copy; chrY in a sample without Y gets no call; chrY calls (no training data) and
    calls where the copy number is unclear are never PASS.  The few chrY repeats that women also
    carry (chry_shared) are left at their two-copy value in everyone (but still never PASS)."""
    if not sc or df.height == 0:
        return df
    chrom = pl.col("chrom").cast(pl.Utf8)
    if "locus_id" in df.columns:           # chrom can be empty where extraction found no reads
        chrom = pl.coalesce(chrom, pl.col("locus_id").str.split(":").list.get(0))
    df = df.with_columns(_chrom=chrom)
    num = [k for k in NUM_COLS if k in df.columns]
    c = pl.col("_chrom").str.strip_prefix("chr")
    x = (c == "X") & ~conditions.in_par(df.with_columns(chrom=pl.col("_chrom")))
    y_any = c == "Y"
    shared = pl.lit(False)                 # chrY repeats women also carry: never halved or removed
    for s, e in chry_shared():
        shared = shared | ((pl.col("end") > s) & (pl.col("start") < e))
    y = y_any & ~shared

    def flag(cond, name):
        return pl.when(cond).then(pl.when(pl.col("flags") == ".").then(pl.lit(name))
                                  .otherwise(pl.col("flags") + "," + name)).otherwise(pl.col("flags"))

    def demote(cond):
        return pl.when(cond & (pl.col("tier") == "PASS")).then(pl.lit("LOW_CONF")).otherwise(pl.col("tier"))

    called = pl.col("tier") != "NA"
    if sc.get("x_copies") == 1:
        df = df.with_columns([pl.when(x).then(pl.col(k) / 2).otherwise(pl.col(k)).alias(k) for k in num])
        df = df.with_columns(flags=flag(x & called, SEX_FLAGS["one_x"]))
    elif sc.get("x_copies") is None:
        df = df.with_columns(tier=demote(x), flags=flag(x & called, SEX_FLAGS["unclear"]))
    if sc.get("y_present") is False:
        df = df.with_columns([pl.when(y).then(None).otherwise(pl.col(k)).alias(k) for k in num])
        df = df.with_columns(tier=pl.when(y).then(pl.lit("NA")).otherwise(pl.col("tier")),
                             flags=pl.when(y).then(pl.lit(SEX_FLAGS["no_y"])).otherwise(pl.col("flags")))
    elif sc.get("y_present") is True:
        df = df.with_columns([pl.when(y).then(pl.col(k) / 2).otherwise(pl.col(k)).alias(k) for k in num])
        df = df.with_columns(tier=demote(y), flags=flag(y & called, SEX_FLAGS["y"]))
    else:
        df = df.with_columns(tier=demote(y), flags=flag(y & called, SEX_FLAGS["unclear"]))
    y_sh = y_any & shared                  # like autosomes, but untrained: never PASS
    df = df.with_columns(tier=demote(y_sh), flags=flag(y_sh & called, SEX_FLAGS["y"]))
    return df.drop("_chrom")


_CHRY_SHARED: list | None = None


def chry_shared() -> list[tuple[int, int]]:
    """chrY repeats that women also carry (vntrlen/data/chrY_shared_GRCh38.json, made by
    scripts/make_chry_shared.py): (start, end) of each."""
    global _CHRY_SHARED
    if _CHRY_SHARED is None:
        from importlib import resources
        d = json.loads(resources.files("vntrlen").joinpath("data/chrY_shared_GRCh38.json").read_text())
        _CHRY_SHARED = [(int(s), int(e)) for _, s, e in d["loci"]]
    return _CHRY_SHARED


def predict_rows(feat: pl.DataFrame, ms: store.ModelSet, single_end: bool,
                 sample_flags: list[str] | None = None, not_alt_aware: bool = False,
                 depth_setting: dict | None = None) -> pl.DataFrame:
    """Calls for catalogue repeats.  depth_setting: the depth-aware check's setting for this
    sample (depthcheck.choose; None leaves the shipped intervals and estimates unchanged)."""
    loci = ms.loci
    cov_cols = [c for c in loci.columns if c.startswith("cov_") or c in ("transfer_ood", "bp_per_unit")]
    df = add_curve_estimates(feat, loci, single_end).join(
        loci.select(["locus_id", "chrom", "start", "end", "period"] + cov_cols), on="locus_id", how="left",
        suffix="_bed")
    st = ms.stack
    df = stack.add_transfer(df, st)
    t_all, shifts = ms.conformal()
    df = stack.predict(df, st, t_all, shifts)
    df = depthcheck.apply(df, depth_setting)
    df = cap_estimates(df)
    bpu = pl.col("bp_per_unit")
    df = df.with_columns(est_bp=pl.col("est_units") * bpu, ci90_lo_bp=pl.col("ci90_lo_units") * bpu,
                         ci90_hi_bp=pl.col("ci90_hi_units") * bpu)
    df = tiers(df)
    df = df.with_columns(tier=pl.when(pl.col("capped") & (pl.col("tier") == "PASS")).then(pl.lit("LOW_CONF"))
                         .otherwise(pl.col("tier")))
    # no estimate: blank the numbers so a model guess from zero signal is never read as a call
    na = pl.col("tier") == "NA"
    df = df.with_columns([pl.when(na).then(None).otherwise(pl.col(c)).alias(c) for c in
                          ("est_units", "est_bp", "ci90_lo_units", "ci90_hi_units", "ci90_lo_bp", "ci90_hi_bp",
                           "est_units_unadjusted")])
    df = df.with_columns(held_at_usual=pl.col("held_at_usual") & ~na)
    if sample_flags or single_end:   # outside the training conditions: accuracy not shown to hold
        df = df.with_columns(tier=pl.when(pl.col("tier") == "PASS").then(pl.lit("LOW_CONF")).otherwise(pl.col("tier")))
    # reads aligned without ALT-awareness are misplaced near ALT regions: those calls only
    alt = conditions.near_alt(df) if not_alt_aware else pl.Series([False] * df.height)
    if not_alt_aware:
        df = df.with_columns(tier=pl.when(alt & (pl.col("tier") == "PASS")).then(pl.lit("LOW_CONF"))
                             .otherwise(pl.col("tier")))
    flags = []
    for oob, t, near, cap, held in zip(df["curve_outside_range"].to_list(), df["tier"].to_list(), alt.to_list(),
                                       df["capped"].to_list(), df["held_at_usual"].to_list()):
        if t == "NA":
            flags.append("no_reads")
            continue
        f = list(sample_flags or [])
        if single_end:
            f.append("single_end_unvalidated")
        if near:
            f.append(conditions.ALT_FLAG)
        if oob:
            f.append("signal_outside_training_range")
        if cap:
            f.append(CAP_FLAG)
        if held:
            f.append(depthcheck.FLAG)
        flags.append(",".join(f) or ".")
    return df.with_columns(flags=pl.Series(flags), model_set=pl.lit(ms.name),
                           model_version=pl.lit(ms.manifest.get("version", "?")))


def predict_new_rows(feat: pl.DataFrame, new_bed: pl.DataFrame, new_cov: pl.DataFrame,
                     model: newrepeat.NewRepeatModel, ms: store.ModelSet, single_end: bool,
                     sample_flags: list[str]) -> pl.DataFrame:
    """Calls for repeats outside the catalogue (match = 'new').  Never PASS."""
    df = (feat.drop([c for c in ("chrom", "start", "end", "period") if c in feat.columns])
          .join(new_bed.select("locus_id", "chrom", "start", "end", "period", "motif_source"), on="locus_id")
          .join(new_cov, on="locus_id", how="left"))
    df = model.predict(df)
    bpu = pl.col("period").cast(pl.Float64)
    ok = pl.col("est_units").is_finite() & (pl.col("extraction_ok") == 1.0)
    base_flags = list(sample_flags) + ["new_repeat_model"] + (["single_end_unvalidated"] if single_end else [])
    flags = [",".join(base_flags + (["motif_inferred"] if src == "inferred" else []))
             for src in df["motif_source"].to_list()]
    return df.with_columns(
        est_units=pl.when(ok).then(pl.col("est_units")), ci90_lo_units=pl.when(ok).then(pl.col("ci90_lo_units")),
        ci90_hi_units=pl.when(ok).then(pl.col("ci90_hi_units"))).with_columns(
        est_bp=pl.col("est_units") * bpu, ci90_lo_bp=pl.col("ci90_lo_units") * bpu,
        ci90_hi_bp=pl.col("ci90_hi_units") * bpu,
        tier=pl.when(ok).then(pl.lit("LOW_CONF")).otherwise(pl.lit("NA")),
        est_units_unadjusted=pl.col("est_units"), held_at_usual=pl.lit(False),
        flags=pl.Series(flags), model_set=pl.lit(ms.name), model_version=pl.lit(ms.manifest.get("version", "?")),
        model_locus_id=pl.lit(None, dtype=pl.Utf8), match=pl.lit("new")).select(OUT_COLUMNS + ["model_locus_id", "match"])


def _to_output_coords(bed: pl.DataFrame, bed_given: bool, coords: str
                      ) -> tuple[pl.DataFrame, pl.DataFrame | None, pl.DataFrame]:
    """(bed in GRCh38, report table, repeats that could not be converted).

    report maps each internal locus_id to its output id and coordinates (None: GRCh38 output).
    With a BED in another build, the BED's own coordinates are kept for output; without a BED,
    the GRCh38 catalogue is converted to that build."""
    if coords == "GRCh38":
        return bed, None, bed.clear()
    lifted = liftover.lift_table(bed, coords, "GRCh38") if bed_given else liftover.lift_table(bed, "GRCh38", coords)
    failed = lifted.filter(pl.col("lift_chrom").is_null())
    ok = lifted.filter(pl.col("lift_chrom").is_not_null())
    if bed_given:   # internal ids stay the user's; coordinates become GRCh38
        report = ok.select("locus_id", out_locus_id=pl.col("locus_id"), out_chrom=pl.col("chrom"),
                           out_start=pl.col("start"), out_end=pl.col("end"), lift_status=pl.col("lift_status"))
        bed38 = ok.drop("chrom", "start", "end").rename(
            {"lift_chrom": "chrom", "lift_start": "start", "lift_end": "end"})
    else:
        report = ok.select("locus_id", out_chrom=pl.col("lift_chrom"), out_start=pl.col("lift_start"),
                           out_end=pl.col("lift_end"), lift_status=pl.col("lift_status")).with_columns(
            out_locus_id=pl.col("out_chrom") + ":" + (pl.col("out_start") + 1).cast(pl.Utf8) + "-"
            + pl.col("out_end").cast(pl.Utf8))
        bed38 = ok
    bed38 = bed38.select([c for c in bed.columns])
    return bed38, report, failed.select(bed.columns)


def run(reference: str | None, bed_path: str | None, samples: list, out: Path, model_set: str | None = None,
        workers: int = 8, threads: int = 8, new_repeats: bool = True, coords: str = "GRCh38",
        cram_reference: str | None = None, realign: bool = False, gc_correct: bool = False,
        depth_check: bool = True, mismatch_check: bool = True,
        self_calibrate: bool = False) -> pl.DataFrame:
    """self_calibrate: validation only (selfcal.correct); not a command-line option."""
    out.mkdir(parents=True, exist_ok=True)
    coords = liftover.canonical_build(coords)
    installed = store.all_sets()
    if not installed:
        raise SystemExit("no models installed. For the shipped GRCh38 models run: vntrlen models install")
    supported = {s.genome_build for s in installed}
    src_build = {s.sample_id: checks.alignment_build(s.alignment) for s in samples if s.alignment}
    if not realign:
        checks.require_build(samples, supported)   # before any download
    fasta = download.resolve_reference(reference)
    fp = checks.reference_fingerprint(fasta)
    sets = store.all_sets(fp)
    if not sets:
        raise SystemExit(f"no models installed for this reference (fingerprint {fp}). For the shipped GRCh38 "
                         "models run: vntrlen models install")
    if bed_path:
        bed = bedmod.read_bed(bed_path)
    else:
        shipped = [s for s in sets if s.source == "shipped"]
        if not shipped:
            raise SystemExit("no BED given and no shipped model set for this reference")
        bed = shipped[0].loci.select(list(bedmod.SCHEMA) + ["locus_id"])
    n_input = bed.height
    bed, report, not_lifted = _to_output_coords(bed, bool(bed_path), coords)
    if not_lifted.height:
        print(f"{not_lifted.height:,} repeats could not be converted between {coords} and GRCh38 "
              "(see skipped_repeats.tsv)")
    m = store.match(fp, bed, model_set, contained_ok=report is not None)
    matched = m.filter(pl.col("match") != "none")
    unmatched = bed.join(m.filter(pl.col("match") == "none").select("locus_id"), on="locus_id")
    n_overlap = m.filter(pl.col("match") == "overlap").height
    if n_overlap:
        print(f"{n_overlap:,} repeats matched a catalogue repeat by overlap (coordinates differ); "
              "see the model_locus_id column")
    # repeats outside the catalogue: the shipped set's new-repeat model, unless turned off
    base = next((s for s in sets if s.source == "shipped"), None)
    new_model = newrepeat.NewRepeatModel.from_model_set(base) if (base and new_repeats) else None
    gaps = unmatched.clear()
    if unmatched.height and new_model:
        new_bed = bedmod.fill_motifs(unmatched, fasta)
        gaps = new_bed.filter(pl.col("ref_n_frac") > MAX_REF_N_FRAC)
        new_bed = new_bed.filter(pl.col("ref_n_frac") <= MAX_REF_N_FRAC)
        new_cov = annotate.annotate(new_bed, base.dir / "trcompdb_annotation.parquet")
        n_inf = new_bed.filter(pl.col("motif_source") == "inferred").height
        perf = new_model.performance
        print(f"{new_bed.height:,} repeats match no catalogue repeat; genotyping them with the new-repeat model "
              f"(held-out mean error {perf.get('mean_abs_err_units', float('nan')):.1f} units; calls are LOW_CONF)"
              + (f"; motifs inferred from the reference for {n_inf:,} (give motif length and motifs in the BED "
                 "for better results)" if n_inf else ""))
        skipped = unmatched.clear()
        if new_bed.height == 0:
            new_bed = None
    else:
        new_bed = None
        skipped = unmatched
    reason = ("no model overlaps this repeat with a compatible motif length"
              + ("" if new_repeats else "; new-repeat model turned off (--no-new-repeats)"))
    skipped = pl.concat([
        skipped.select("locus_id", "chrom", "start", "end").with_columns(reason=pl.lit(reason)),
        gaps.select("locus_id", "chrom", "start", "end").with_columns(
            reason=pl.lit("reference is mostly N here (assembly gap)"))])
    if report is not None:   # report skipped repeats in the output build too
        skipped = (skipped.join(report, on="locus_id", how="left")
                   .select(locus_id=pl.col("out_locus_id"), chrom=pl.col("out_chrom"), start=pl.col("out_start"),
                           end=pl.col("out_end"), reason=pl.col("reason")))
        skipped = pl.concat([skipped, not_lifted.select("locus_id", "chrom", "start", "end").with_columns(
            reason=pl.lit(f"could not be converted between {coords} and GRCh38 "
                          "(no aligned sequence anchors both sides)"))], how="vertical_relaxed")
    skipped.write_csv(out / "skipped_repeats.tsv", separator="\t")
    if skipped.height:
        print(f"{skipped.height:,} of {n_input:,} repeats are skipped (see {out / 'skipped_repeats.tsv'})")

    by_set = {name: g["model_locus_id"].unique().to_list()
              for (name,), g in matched.group_by("model_set")}
    set_obj = {s.name: s for s in sets}
    work = paths.cache_dir() / "features"
    results, new_results, sample_info = [], [], {}
    for i, smp in enumerate(samples, 1):
        print(f"[{smp.sample_id}] sample {i} of {len(samples)}: reading reads at {bed.height - skipped.height:,} "
              f"repeats (a 30x genome takes about 5-10 minutes with 30 workers) ...", flush=True)
        other_build = src_build.get(smp.sample_id) not in (None, "unknown", *supported)
        if smp.alignment and not other_build:   # before reading: a CRAM may need its own reference
            checks.check_alignment_reference(smp.alignment, fasta, cram_reference)
        paired = checks.check_short_reads(smp, fasta, cram_reference)
        aln, decode_ref = smp.alignment, cram_reference
        if smp.needs_alignment:
            aln, decode_ref = align.align_sample(smp, fasta, paths.cache_dir() / "alignments", threads), None
        elif other_build:      # only reached with --realign
            aln = align.realign_sample(smp, fasta, paths.cache_dir() / "alignments", threads, paired,
                                       cram_reference)
            decode_ref = None
        ref_info = checks.check_alignment_reference(aln, fasta, decode_ref)
        ref_ok = ref_info["same_as_models"] or ref_info["subset_of_models"]
        ref_flags = [] if ref_ok else ["reference_version_untested"]
        if ref_info["subset_of_models"]:
            print(f"[{smp.sample_id}] reads aligned to {ref_info['summary']}. Validated (VALIDATION.md, "
                  "Test 3): calls are not flagged for this")
        if other_build:   # validated (VALIDATION.md, realignment): recorded, not flagged
            ref_info["realigned_from"] = src_build[smp.sample_id]
        if ref_flags:
            print(f"[{smp.sample_id}] reads aligned to {ref_info['summary']}. The models were trained on the "
                  "1000 Genomes GRCh38 analysis set; calls are LOW_CONF at best (see VALIDATION.md)")
        alt_check = conditions.alt_awareness(aln, decode_ref or str(fasta))
        ref_info["alt_awareness"] = alt_check
        not_alt_aware = alt_check.get("alt_aware") is False
        if not_alt_aware:
            print(f"[{smp.sample_id}] the reads were aligned without ALT-awareness (the reference has ALT "
                  f"contigs but the aligner did not use its .alt file, e.g. BWA without it, or minimap2: {alt_check['mapq0_share']:.0%} of reads at "
                  "the check sites have mapping quality 0). Calls near ALT regions (about 5% of repeats) are "
                  f"flagged {conditions.ALT_FLAG} and are LOW_CONF at best; realign ALT-aware, or give the "
                  "FASTQ files, to fix this (see VALIDATION.md)")
        aligner = conditions.aligner(aln, str(fasta))
        seq_model = conditions.instrument(aln, decode_ref or str(fasta))
        jobs = [(set_obj[name], bedmod.to_targets(set_obj[name].loci.filter(pl.col("locus_id").is_in(lids))), False)
                for name, lids in by_set.items()]
        if new_bed is not None:
            jobs.append((base, bedmod.to_targets(new_bed), True))
        sexchr, sc_info = None, None
        for ms, tg, is_new in jobs:
            # catalogue repeats are extracted at the catalogue coordinates with the model set's own
            # motifs, so features match how the model was built
            feat = extract.extract_sample(smp.sample_id, aln, str(fasta), tg, paired, work, workers,
                                          decode_ref=decode_ref)
            nuis = extract.sample_nuisance(smp.sample_id, aln, tg, work)
            if os.environ.get(DUMP_FEATURES_ENV) and not is_new:
                dd = Path(os.environ[DUMP_FEATURES_ENV])
                dd.mkdir(parents=True, exist_ok=True)
                feat.write_parquet(dd / f"{smp.sample_id}.{ms.name}.features.parquet")
                (dd / f"{smp.sample_id}.{ms.name}.nuisance.json").write_text(json.dumps(nuis, default=str))
            prof = conditions.profile(nuis, aligner, seq_model)
            if gc_correct:
                train_curve = gccorrect.load(ms.dir)
                if train_curve is None:
                    raise SystemExit(f"--gc-correct: model set '{ms.name}' has no {gccorrect.FILE}")
                feat = gccorrect.correct(feat, nuis.get("gc_depth_curve"), train_curve)
            if not is_new or sexchr is None:     # copies of X / Y: from the catalogue repeats when present
                sexchr = conditions.sex_chromosomes(feat)
            cflags = conditions.check(prof, smp.sample_id, conditions.load(ms.dir))
            if not is_new and (mismatch_check or self_calibrate):   # rulers are catalogue repeats
                scs = selfcal.load(ms.dir, ms.name)
                if scs:
                    sc_score = selfcal.score(feat, scs)
                    if mismatch_check and sc_score > scs["warn_score"]:
                        cflags = cflags + [selfcal.FLAG]
                        print(f"[{smp.sample_id}] the read signals at repeats where everyone has the same length "
                              f"differ from the training data (mismatch score {sc_score:.1f}, normal up to "
                              f"{scs['warn_score']:.1f}); calls are flagged {selfcal.FLAG} and are LOW_CONF at best")
                    sc_info = dict(score=round(sc_score, 3), warn_score=scs["warn_score"], applied=False)
                    if self_calibrate:
                        feat, sc_info = selfcal.correct(feat, scs)
                        sc_info["warn_score"] = scs["warn_score"]
                else:
                    sc_info = "no self-calibration data for this model set"
            sflags = ref_flags + cflags
            dset = depthcheck.choose(depthcheck.load(ms.dir, ms.name), prof.get("depth")) if depth_check else None
            sample_info[smp.sample_id] = dict(profile=prof, flags=sflags, paired=paired, reference=ref_info,
                                              gc_corrected=gc_correct, sex_chromosomes=sexchr,
                                              self_calibration=sc_info,
                                              depth_check=(dict(tuned_depth=dset["depth"], dial=dset.get("dial"),
                                                                dial_stable=dset.get("dial_stable"))
                                                           if dset else ("off" if not depth_check else "not applied")))
            if cflags and not is_new:
                print(f"[{smp.sample_id}] outside the conditions model set '{ms.name}' was trained on: "
                      f"{', '.join(cflags)}; its calls are LOW_CONF at best (see VALIDATION.md)")
            if is_new:
                new_results.append(sex_adjust(predict_new_rows(feat, new_bed, new_cov, new_model, ms, not paired,
                                                               sflags), sexchr))
            else:
                results.append(sex_adjust(predict_rows(feat, ms, not paired, sflags, not_alt_aware, dset), sexchr)
                               .select(_out_columns()))
    parts = []
    if results:
        calls = pl.concat(results).rename({"locus_id": "model_locus_id"}).drop("chrom", "start", "end")
        # report under the user's coordinates; the catalogue repeat that was genotyped is model_locus_id
        parts.append(matched.select("locus_id", "model_set", "model_locus_id", "match")
                     .join(bed.select("locus_id", "chrom", "start", "end"), on="locus_id")
                     .join(calls, on=["model_set", "model_locus_id"])
                     .select(_out_columns() + ["model_locus_id", "match"]))
    parts += new_results
    if not parts:
        raise SystemExit("no repeat could be genotyped (see skipped_repeats.tsv)")
    res = pl.concat(parts, how="diagonal_relaxed")
    if report is not None:   # GRCh38 coordinates -> the requested build
        res = (res.with_columns(grch38_locus_id=pl.col("chrom") + ":" + (pl.col("start") + 1).cast(pl.Utf8) + "-"
                                + pl.col("end").cast(pl.Utf8))
               .join(report, on="locus_id", how="left")
               .with_columns(locus_id=pl.col("out_locus_id"), chrom=pl.col("out_chrom"), start=pl.col("out_start"),
                             end=pl.col("out_end"))
               .select(OUT_COLUMNS + ["model_locus_id", "match", "grch38_locus_id", "lift_status"]))
    res = (res.sort("sample_id", "chrom", "start")
           .with_columns(pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64), pl.col("period").cast(pl.Int64)))
    res.write_csv(out / "genotypes.tsv", separator="\t", float_precision=3)
    res.pivot(on="sample_id", index="locus_id", values="est_units").write_csv(
        out / "genotypes_matrix.tsv", separator="\t", float_precision=3)
    (out / "run_info.json").write_text(json.dumps(dict(
        vntrlen_version=__version__, reference=str(fasta), reference_fingerprint=fp,
        bed=bed_path or "shipped default", coords=coords, n_repeats_in_bed=n_input,
        n_repeats_not_converted=not_lifted.height,
        n_repeats_catalogue=matched.height, n_repeats_matched_by_overlap=n_overlap,
        n_repeats_new=0 if new_bed is None else new_bed.height, n_repeats_skipped=skipped.height,
        samples=[s.sample_id for s in samples], model_sets=sorted(by_set),
        sample_conditions=sample_info), indent=2, default=str))
    print(f"wrote {out / 'genotypes.tsv'} ({res.height:,} rows)")
    return res

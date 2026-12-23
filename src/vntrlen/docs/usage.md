# vntrlen reference

Details behind the [README](../README.md): commands, file formats, output columns and flags.

## Commands

```bash
vntrlen genotype --reads a.cram b.bam --out results/
vntrlen genotype --samples sheet.tsv --bed my_repeats.bed --reference ref.fa --out results/
vntrlen build    --samples sheet.tsv --bed my_repeats.bed --truth truth.tsv --name my_set --out build_report/
vntrlen models   list [--reference ref.fa] [--region chr1:1-2000000] [--tsv models.tsv]
vntrlen models   install [--bundle vntrlen-shipped-GRCh38-v1.tar.gz]
```

Common options: `--workers` (processes for read extraction, default 8), `--threads` (alignment of
FASTQ input, default 8). `genotype` also takes `--model-set NAME` (use only this model set) and
`--no-new-repeats` (skip repeats outside the catalogue instead of using the general model) and
`--coords GRCh38|hg19|CHM13` (build of the BED and of the output coordinates, below) and
`--cram-reference FASTA` (the FASTA your CRAMs were made with; needed only when it is a GRCh38
version whose sequence differs from the models' reference, and vntrlen tells you so, or with
`--realign`) and `--realign` (realign BAM/CRAM files from another build, below).

**Other builds (`--realign`).** BAM/CRAM files aligned to hg19, CHM13 or another build are refused
unless you add `--realign`. vntrlen then takes the reads out of the file (primary records only,
paired by read name, no FASTQ written) and aligns them to GRCh38 with BWA-MEM the same way as
FASTQ input. That takes about 4 hours for a 38x genome with 30 threads (`--threads`). The first time,
it also builds the BWA index of GRCh38 (about an hour, 5 GB). The realigned CRAM is kept in
`$VNTRLEN_HOME/cache/alignments` (about 15 GB per 30x genome; delete it when done) so a rerun
skips the step. Realignment was checked on one test person: the calls matched those from the original
alignment (VALIDATION.md), so realigned calls are not flagged; the source build is recorded in
`run_info.json`.

**GRCh38 versions.** Reads may be aligned to any version of GRCh38, with chromosomes named `chr1`
or `1` (BED files may use either too; IDs keep your spelling). vntrlen compares the file header with
the models' reference by contig name, length and, where the header has them, sequence checksums
(M5). The result is in `run_info.json` (`sample_conditions` > sample > `reference`). A version other
than the 1000 Genomes analysis set gets the `reference_version_untested` flag on every call,
except the analysis set with contigs removed (primary chromosomes only, or no ALT/decoy/HLA
contigs; `subset_of_models` in `run_info.json`), which was tested and is not flagged.

Models, downloaded references and a feature cache live in `$VNTRLEN_HOME` (default `~/.vntrlen`).

**Model bundle releases.** The shipped models are one file attached to a GitHub release of this
repository, tagged `models-GRCh38-v<N>` (now `models-GRCh38-v1`). vntrlen's registry
(`vntrlen/data/registry.json`, `model_bundle`) holds the file's URL and SHA-256 checksum, so
`vntrlen models install` downloads and checks it. A new bundle never replaces the old file: it goes
in a new release (`models-GRCh38-v2`, ...), and the registry of a new vntrlen version points to it,
so each vntrlen version installs the models it was tested with. To publish one:
`python scripts/make_shipped_bundle.py --out DIR [--patch]`, then create the release on GitHub with the
`.tar.gz` attached, then update `url`, `sha256` and `release` in the registry.

## Input files

**Sample sheet** (tab-separated, with header):

| Column | |
|---|---|
| `sample_id` | required |
| `alignment` | BAM/CRAM path; or instead |
| `fastq1`, `fastq2` | FASTQ (read 1, read 2 for paired-end); aligned with BWA-MEM to the reference, ALT-aware like the training data (the reference's `.alt` file is fetched, or must sit next to your own FASTA if it has ALT contigs); about 4 hours per 30-40x genome with 30 threads |
| `family_id` | optional; used by `build` to keep relatives in the same cross-validation fold |

Relative paths are resolved from the sheet's folder. With `--reads`, sample IDs come from the
`@RG SM` tag, else the file name.

**Repeat BED** (tab-separated, no header; `#` lines ignored):

| Column | |
|---|---|
| 1-3 `chrom`, `start`, `end` | required; 0-based start, end exclusive (standard BED) |
| 4 motif length (bp) | optional (`.` or absent) |
| 5 motifs | optional; comma-separated sequences, the first treated as the consensus |
| 6 name | optional |

Each BED repeat is matched to a catalogued repeat (shipped, or a model set you built) when they
overlap by at least half the length of the longer one and, if column 4 is given, the motif
lengths agree within 10% (or 1 bp). The best overlap wins; model sets you built take priority over
the shipped one. Repeats that match nothing are genotyped with the general new-repeat model; if
their motif is not given it is inferred from the reference, which agrees with long-read catalogue
motifs only about half the time, so give columns 4 and 5 for new repeats where you can. Repeats
lying over reference gaps (mostly `N`) are skipped.

**Other coordinate builds (`--coords hg19` or `--coords CHM13`).** The models are GRCh38 models,
so each BED repeat is converted to GRCh38 (UCSC chain for hg19, T2T consortium chain for CHM13 v2.0;
downloaded once into `$VNTRLEN_HOME/liftover`), matched and genotyped there, and reported under
your original coordinates. Without a BED, the catalogue is converted to the requested build for
output. VNTRs often have a different number of copies in two builds, so each end of a repeat is
anchored on aligned flanking sequence (at least 200 aligned bp within 1 kb on each side) rather
than requiring the repeat itself to align; a converted repeat that lies wholly inside a catalogued
repeat with a compatible motif length also counts as a match. About 1% of repeats cannot be
converted (centromeres, segmental duplications) and are listed in `skipped_repeats.tsv`. Names
with or without `chr` are accepted. This converts coordinates only: reads must be aligned to GRCh38.

**Truth file** (for `build`; tab-separated, with header):

| Column | |
|---|---|
| `sample_id` | matches the sample sheet |
| `locus_id`, or `chrom`/`start`/`end` | the repeat (start 0-based, as in the BED) |
| `length` | combined length of both alleles |
| `unit` | `units` (repeat units) or `bp` |
| `allele1`, `allele2` | optional per-allele lengths in the same unit |

Give `allele1` and `allele2` whenever you can. The shipped correction models use allele-level
statistics of your panel (heterozygosity, number of alleles), which need per-allele lengths.
Without them `build` retrains the correction models on your data instead of reusing the shipped
ones (`--retrain never` is refused): reusing them without allele lengths gave mean error 2.9
instead of 0.8 units in VALIDATION.md Test 5. With allele lengths, 20 people already give error
close to the shipped models; with only total lengths, retraining works from 20 people but is a
little less accurate at small panels.

## Output: `genotypes.tsv`

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `locus_id`, `chrom`, `start`, `end` | the repeat as given in your BED (`locus_id` is 1-based `chrom:start-end`) |
| `period` | motif length (bp) the length in units refers to |
| `est_units`, `est_bp` | estimated combined length of both alleles |
| `ci90_lo_units`, `ci90_hi_units`, `ci90_lo_bp`, `ci90_hi_bp` | 90% interval (whole repeat units) |
| `tier` | `PASS`, `LOW_CONF`, `NA` |
| `flags` | comma-separated reasons for lower confidence (`.` if none) |
| `model_set`, `model_version` | model set used |
| `est_units_unadjusted` | the estimate before the depth-aware check (equal to `est_units` unless the call was held) |
| `held_at_usual` | `true` when the depth-aware check moved the estimate to the repeat's usual range |
| `model_locus_id` | catalogued repeat whose model was used (empty for new repeats) |
| `match` | `exact`, `overlap` or `new` |
| `grch38_locus_id` | with `--coords hg19/CHM13`: the repeat's GRCh38 coordinates (where it was genotyped) |
| `lift_status` | with `--coords hg19/CHM13`: `ok`, or `resized` when the two builds' reference copies of the repeat differ in length by more than 10% (normal for VNTRs; the call is unaffected) |

### Depth-aware check

Below the depth the models were trained at (about 30x), estimates scatter more. vntrlen then
(1) sets each call's 90% interval for the sample's measured depth, and (2) where that interval,
widened a little, still overlaps the repeat's usual range (the training people's 5th-95th
percentile), moves the estimate to the nearest end of that range (flag `held_at_usual_range`).
Calls with clear evidence of an unusual length are left alone. The settings were tuned per depth
(5x, 10x, 15x, 20x, full) on 26 people not used for training or testing; vntrlen uses the tuned
depth nearest the sample's (on a log scale). Stable repeats (training spread under 25 bp) have
their own, stronger setting, because their intervals are already as narrow as possible (5x-20x).
Nothing is held at full depth, so full-depth output is unchanged; other repeats are not held at 20x either. On the 52 test people it raised accuracy at 5x-15x and brought the 90% intervals
back to ~94% coverage, at the cost of catching fewer people with truly unusual lengths at low
depth (VALIDATION.md, depth-aware check). `--no-depth-check` turns it off.

**Mismatch check.** About 18,000 repeats have the same length in every long-read panel person, so
a sample's true length there is known. vntrlen compares the sample's read signals at these repeats
with the training people's: the length of read pairs that span the repeat (by repeat length) and the
depth inside the repeat relative to its flanks (by GC content and by repeat length). If any gap is
larger than seen in 26 people sequenced like the training data (score above 1.38 in
`run_info.json`, `self_calibration.score`), every call gets the flag `sample_unlike_training` and is
LOW_CONF at best. In validation it flagged all 12 datasets from other labs, libraries and
instruments (scores 3.1-23.5), 10 of which no other check had flagged, and none of the 52 test
people (largest score 0.98). Accuracy on such data is lower (VALIDATION.md, Test 2). `--no-mismatch-check`
turns it off. vntrlen does not correct the signals: a correction from the same repeats was tested
and did not help (VALIDATION.md, self-calibration).

Other files: `genotypes_matrix.tsv` (repeats x samples, `est_units`), `skipped_repeats.tsv`
(repeats not genotyped, with the reason), `run_info.json` (inputs, versions, repeat counts, and for
each sample its measured depth, read length, fragment size, MAPQ-0 share, GC coverage ratio,
aligner, sequencer model and flags).

## Tiers and flags

`PASS` requires: a catalogued repeat, a 90% interval no wider than the estimate, the sample's
signal within the range the repeat's model was fitted on, and the sample within the tested
sequencing conditions. Otherwise the call is `LOW_CONF`; `NA` means no estimate.

| Flag | Meaning |
|---|---|
| `signal_outside_training_range` | this sample's read signal is outside what the repeat's model has seen |
| `one_copy_chrX` | the sample has one X (a man): this chrX call, outside the pseudoautosomal regions, is the length of that one copy |
| `chrY_untrained` | the sample has a Y: this chrY call is the length of the one copy; no training data on chrY, so never PASS |
| `no_chrY_in_sample` | the sample has no Y: no call at this chrY repeat |
| `sex_chromosome_copies_unclear` | the copies of X or Y could not be read clearly from the data (or too few repeats to measure): this chrX/chrY call is not adjusted and never PASS |
| `held_at_usual_range` | the read evidence (below ~30x, or at a stable repeat) could not tell this person from the repeat's usual range (the training people's 5th-95th percentile), so the estimate was moved to the nearest end of that range; the unmoved estimate is in `est_units_unadjusted`. Turn off with `--no-depth-check` |
| `estimate_capped` | the estimate was more than 3 times the longest length seen at this repeat in the long-read panel and was capped there (with its interval); never PASS. Usually a sign of misplaced reads in the flanks |
| `new_repeat_model` | repeat outside the catalogue; general model (mean error ~2.5 units on held-out repeats) |
| `motif_inferred` | motif inferred from the reference (new repeats without BED columns 4-5) |
| `single_end_unvalidated` | single-end data; the models were trained on paired-end data (Ultima single-end data tested poorly; calls are never PASS) |
| `near_alt_not_alt_aware` | the reads were aligned without ALT-awareness (the reference has `_alt` contigs but the aligner did not use its `.alt` file: BWA without it, or minimap2), and this repeat lies in a region with an ALT copy, where reads are misplaced; never PASS. Realign ALT-aware or give the FASTQ files |
| `sample_unlike_training` | the sample's read signals at repeats where everyone has the same length differ from the training data's more than in data like the training data (another lab, library or instrument); every call, never PASS. Turn off with `--no-mismatch-check` |
| `depth_below_validated:NNx` | sample depth below the lowest tested depth |
| `read_length_untested:NNbp` | read length more than 2 bp from the training data's (150 bp) |
| `fragment_size_untested:NNbp` | fragment-size median outside the training range |
| `mapping_quality_profile_untested:F` | share of MAPQ-0 reads outside the training range (often a different aligner) |
| `gc_coverage_untested:R` | GC coverage bias outside the training range (e.g. PCR-amplified library) |
| `aligner_untested:NAME` | aligner named in the header differs from the training data's (BWA-MEM) |
| `instrument_untested:MODEL` | sequencer model, read from the read names (flowcell type), differs from the training data's (NovaSeq 6000); e.g. `hiseq_x`. Reads without Illumina-style names are not flagged |
| `no_reads` | no usable reads at the repeat (tier `NA`; estimate and interval left empty) |
| `reference_version_untested` | reads aligned to a GRCh38 version other than the 1000 Genomes analysis set (contigs of its own, different sequence such as masking, or no MD5s to check); described in `run_info.json`. Not raised for the analysis set with contigs removed (e.g. primary chromosomes only) |

The sample-level flags come from each model set's `conditions.json`, the range of these values
over the people the models were trained on. As validation tests pass, the ranges are widened
([VALIDATION.md](../VALIDATION.md)).

## Building models

`vntrlen build` fits a calibration curve for every repeat with long-read truth in at least 20 people
(50+ recommended) and reuses the shipped cross-repeat correction models, recalibrating the 90%
intervals on your data. With at least 50 people and 1,000 repeats the correction models are
retrained (`--retrain auto|never|always`). `--annotation` takes optional per-repeat values
(`segdup_identity`, `te_frac_locus`, ...) that override the bundled TRCompDB lookup.

Performance is 5-fold cross-validated over people (relatives kept together via `family_id`):
`build_report/performance_per_repeat.tsv` and `performance_summary.html`. The new model set is
saved in the store and used automatically by `vntrlen genotype`.

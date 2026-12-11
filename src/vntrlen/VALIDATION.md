# vntrlen validation record

A running record of how we test vntrlen: what each test asks, why, how it was run, what it
found, and what that lets us claim. Newest results update the summary below.

Accuracy is measured against long-read genotypes (vamos, TRCompDB v3.0) of people the
models never saw. "Units" are repeat units; "combined length" is both alleles added together.

## What we can claim today

| Condition | Status | Claim |
|---|---|---|
| 1000 Genomes-style data: Illumina NovaSeq, PCR-free, 2x150 bp, BWA-MEM to GRCh38, 29-62x | **Tested** (Test 0) | Mean error 0.83 units over 60,504 repeats; 90% intervals contain the truth 91% of the time; about half the error of danbing-tk |
| Lower read depth (5-20x) | In progress (Test 1) | None yet |
| Other platforms / library preps (PCR-plus, MGI, Element, Ultima, 2x250) | Planned (Test 2) | None yet |
| Other aligners (DRAGEN, minimap2, ...) and FASTQ input | Planned (Test 3) | None yet |
| PCR-amplified libraries, GC correction | Planned (Test 4) | None yet |
| Repeats outside the catalogue (new-repeat model) | Tested on held-out repeats (research) + package parity | Mean error 2.5 units; never PASS; intervals too narrow at highly variable repeats |
| Single-end reads | Not tested | Calls are flagged `single_end_unvalidated` |
| Reads aligned to other GRCh38 versions (no-alt, GIAB v3, with patches/alts) | Accepted and flagged, not yet tested (Test 2 E, F) | None yet; calls flagged `reference_version_untested` |
| Chromosomes named `1` instead of `chr1` (same GRCh38 sequence) | Checked (feature check) | Calls identical to the `chr1` file |
| Reads aligned to other builds (CHM13, hg19) | Refused, or realigned with `--realign` (not yet validated) | Realigned calls flagged `realigned_from:<build>` |
| BED and output in hg19 or CHM13 coordinates (`--coords`) | Checked (feature check) | 99% of catalogue repeats convert; calls identical to GRCh38 runs |
| Exome / targeted panels | Not supported | Out of scope |

Until a condition is tested, results outside the first row should be treated as unvalidated.

### How vntrlen enforces this (added 2026-12-10)

Each model set stores the sequencing conditions of the people it learned from
(`conditions.json`; for the shipped models, 238 people: depth 29.6-56x, 150 bp reads,
fragment-size median 395-463 bp, 2.6-3.7% of reads with mapping quality 0, GC-rich/GC-average
coverage ratio 1.05-1.34, all aligned with BWA-MEM). Before genotyping, vntrlen measures the same
values for each sample and reads the aligner from the BAM/CRAM header. A sample outside the range
gets a flag on every call (`depth_below_validated`, `read_length_untested`,
`fragment_size_untested`, `mapping_quality_profile_untested`, `gc_coverage_untested`,
`aligner_untested`), and its PASS calls become LOW_CONF. The flags and measured values are also
written to `run_info.json`. Samples with median depth below 1x over random genome windows
(exomes, targeted panels) are refused.

The minimum validated depth is provisionally 26.6x (10% below the lowest training depth); Test 1
will replace it. When a later test shows a condition is safe, its range in `conditions.json` is
widened and this table is updated.

---

## Test 0 — accuracy on held-out people, and comparison with other tools

**Question.** How accurate is vntrlen on people it was not trained on, and how does it
compare with existing short-read tools?

**Why.** This is the baseline every later test is compared with.

**Setup.** 290 people from the 1000 Genomes high-coverage set, all with long-read truth:
212 train the models, 26 calibrate the 90% intervals, 52 are held out for testing.
All 290 share one sequencing setup (first row of the table above), so this test says
nothing about other setups. Comparison tools were run on the same 52 test CRAMs
(`src/VNTR_Benchmark/`):
- **danbing-tk**: repeat-pangenome graph built from 209 training people's assemblies (test
  people excluded); k-mer counts turned into lengths with a per-repeat regression fitted on
  training people, following the published design.
- **GangSTR 2.5**: all repeats, sex inferred per person.

**Results (date 2026-10-23, current shipped models).**

vntrlen alone, 52 test people x 60,504 repeats: mean error 0.83 units; 88% of calls within 1
unit; 90% intervals contain the truth 91% of the time. Error grows with how much a repeat
varies between people (near 0 for stable repeats, ~1.5 units when the middle 90% of people
span 5-19 units, ~24 units for the most variable repeats).

Head-to-head, on the 44,402 repeats all three tools called:

| | vntrlen | danbing-tk | GangSTR |
|---|---|---|---|
| Median error, % of true length | **0.6%** | 1.5% | 13.8% |
| Calls within 5% of true length | **86%** | 71% | 39% |
| Tracks person-to-person differences (correlation within a repeat) | **0.79** | 0.60 | 0.03 |
| Rare long/short alleles called in the right direction | **83%** | 76% | 45% |

vntrlen vs danbing-tk on the 51,695 repeats both called: mean error 19.8 vs 38.9 bp, lower for
all 52 test people individually; significant after correction for multiple tests
(`src/VNTR_Benchmark/work/compare/stats_ours_vs_danbing.csv`).

**Claim.** On 30x+ PCR-free NovaSeq data aligned with BWA-MEM to GRCh38, vntrlen estimates
combined VNTR length with about half the error of danbing-tk and gives 90% intervals that hold.

**Caveats.** danbing-tk's length step was fitted by us (its raw output is k-mer counts);
~8,500 repeats were not compared because danbing-tk merges or widens some repeats; the truth
set comes from the same lab as danbing-tk.

---

## Test 1 — read depth (in progress)

**Question.** How low can read depth go before accuracy or the 90% intervals break down?

**Why.** All training data is 29-62x. Many cohorts are sequenced at 10-20x. The models scale
their read signals by depth, so estimates should stay roughly centered, but they get noisier,
and the 90% intervals were tuned at ~30x, so they may be too narrow at low depth.

**Setup.** The 52 test people, each genotyped by the package (`vntrlen genotype`, shipped
models) at full depth and thinned to 20x, 15x, 10x and 5x. Thinning keeps a fixed share of read
pairs chosen by a hash of the read name (mates stay together; reproducible; no new files),
set per person so everyone reaches the same target depth. Scored on: mean error, calls within
1 unit, 90% interval coverage, person-to-person tracking, share of PASS calls, by how variable
the repeat is.

Code: `validation/run_depth.py` (genotyping), `validation/score.py` (scoring).

**Results (partial, 2026-12-11: full depth, 10x, 5x; 20x and 15x running).** All 52 people,
60,504 repeats, 3.04 million calls per depth. "Full" is the shipped scoring, which the package
reproduces exactly (see Test 0).

| Depth | Mean error (units) | Within 1 unit | 90% interval contains truth | Tracks person-to-person differences (r) |
|---|---|---|---|---|
| full (29-62x) | 0.83 | 88% | 94.8% | 0.80 |
| 10x | 1.23 | 84% | 91.8% | 0.73 |
| 5x | 1.60 | 81% | 88.7% | 0.67 |

By how variable the repeat is (spread of lengths among people, units):

| Spread | Error full / 10x / 5x | Interval coverage full / 10x / 5x |
|---|---|---|
| 0 | 0.06 / 0.10 / 0.15 | 98% / 97% / 95% |
| 1 | 0.21 / 0.30 / 0.38 | 91% / 86% / 82% |
| 2-4 | 0.47 / 0.67 / 0.82 | 92% / 89% / 85% |
| 5-19 | 1.47 / 2.18 / 2.82 | 92% / 87% / 79% |
| 20-99 | 5.4 / 7.9 / 10.3 | 91% / 87% / 79% |
| >=100 | 24 / 36 / 47 | 92% / 88% / 82% |

Reading: error grows by about half at 10x and roughly doubles at 5x; estimates stay usable but
the 90% intervals become too narrow at variable repeats (86-89% at 10x, 79-85% at 5x), as
expected since they were tuned at ~30x.

Note on the coverage figure: the package's intervals contain the truth 94.8% of the time at full
depth on these people, more than the 91% reported for the research model, because the package
rounds interval ends outward to whole units and always includes its own estimate. The README
should quote the package figure.

**Claim.** Pending the 20x and 15x results.

---

## Feature checks (input handling)

Checks that a feature does what it says. These are not accuracy tests.

**Repeat matching by overlap (2026-12-10).** A BED repeat is genotyped with a catalogue repeat's
model when they overlap by at least half the longer repeat and their motif lengths agree within
10% (or 1 bp). Check: one test person (HG00513), 200 random catalogue repeats given as 50 exact,
100 shifted by 5-20% of their length without motif information, 50 shifted with motif length,
plus 5 regions with no repeat. All 200 matched the repeat they came from, and their calls were
identical to the catalogue calls (estimate, interval, tier); the 5 empty regions were skipped.
Code: unit tests `tests/test_bed_match.py`; real-data run in `validation/work/match_check/`.

**Inferring motifs from the reference (2026-12-10).** For new repeats given without a motif,
vntrlen infers the motif length as the shift at which the reference sequence best matches itself.
Check on 3,000 random catalogue repeats: the inferred length is within 10% of the catalogue's in
only 56% of cases (no simple selection rule did better than 56%). Reasons: 8% of repeats have
fewer than 2 copies in the reference, and for low-complexity repeats (e.g. `TTTTTTTTT`,
`ATATAT...`) many lengths fit the reference equally well, while the catalogue's motifs come from
long reads of many people. **Consequence:** new repeats should be given with a motif length
(column 4) and ideally motifs (column 5); calls on inferred motifs are flagged `motif_inferred`.
Whether an inferred motif hurts accuracy is untested.

**New-repeat model in the package (2026-12-10).** Repeats that match no catalogue repeat are
genotyped with the research pipeline's novel-repeat model (inputs available for any repeat;
held-out-repeat performance: mean error 2.5 units, 69% within 1 unit, 90% intervals contain the
truth 91% of the time, but only 70-80% at the most variable repeats). Its calls are never PASS
and are flagged `new_repeat_model`. Parity check: 200 repeats held out of the research model's
training, one test person (HG00513), run through the package path: 199/200 point estimates
identical, the last within 0.3 units; intervals identical except where the package's rule that an
interval always contains the rounded estimate widens them. Two input definitions in
`annotate.py` were corrected to match training during this check (array span = BED length - 1,
as in the vamos-based training covariates; `cov_is_segdup` = 0 when no TRCompDB record).
Known difference: the research "consensus motif" came from a separate vamos field; the package
uses the first motif in the BED. New repeats lying over reference gaps (> 50% N) are skipped.

**Fresh install, as a collaborator would do it (2026-12-10).** Cloned the repository from
GitHub, created a new conda environment from `environment.yml` (1.5 minutes), installed the
model bundle into an empty home folder, ran the unit tests (33 passed), and genotyped 300 random
catalogue repeats in one test person (HG00513) with no `--reference`, so the GRCh38 reference was
downloaded automatically (14 minutes; byte-identical to our copy, MD5 now checked on download).
The fresh environment resolved newer libraries than the one the models were built in (numpy
2.5.5, polars 2.2.0, scikit-learn 1.10.0, xgboost 3.4.2 vs 2.5.3, 2.0.0, 1.9.1, 3.0.5). All 300
calls were identical to the shipped test results (largest estimate difference 0.0005 units;
intervals and tiers 100% identical). Fixed from this check: README install steps now say to
clone and work in `src/vntrlen` (the top-level `environment.yml` belongs to the research
pipeline); `--bed` help text no longer says motif columns are required; a progress line is
printed per sample.

**BED and output in other builds' coordinates, `--coords hg19|CHM13` (2026-12-11).** Repeats are
converted with chain files (UCSC hg38<->hg19; T2T consortium GRCh38<->CHM13 v2.0). Ordinary liftOver
requires most of an interval to align, which fails for VNTRs whose copy number differs between
builds; vntrlen instead anchors each end of a repeat on aligned flanking sequence. Checks on all
60,504 catalogue repeats:

| | converted | same length (within 10%) | length differs | not converted | there-and-back overlaps the original by half |
|---|---|---|---|---|---|
| GRCh38 -> hg19 | 99.0% | 98.6% | 0.4% | 1.0% | 99.6% |
| GRCh38 -> CHM13 | 99.1% | 84.4% | 14.7% | 0.9% | 99.8% |

- Sequence check (UCSC sequence service): for 160 random converted repeats (40 per build and
  status), the 50 bp flanking each side of the converted repeat were compared with the GRCh38
  flanks. Of 160, 152 matched >=90% on first pass. The 8 failures: 5 anchored on scraps of
  alignment near centromeres or in segmental duplications, removed by requiring >=200 aligned bp
  within 1 kb on each side (no good conversion in the sample had less); 3 were correct on
  inspection (repetitive flanks arranged differently; a 40 bp offset in a segmental duplication;
  a chrY region that is N-masked in our reference).
- End to end: 300 random repeats in one test person (HG00513), BED converted to hg19 or CHM13 and
  run with `--coords`: every repeat that matched a catalogue repeat got the same call as in the
  GRCh38 run (estimate, interval, tier). hg19: 296/298 matched; the 2 misses are in the falsely
  duplicated start of GRCh38 chr21, where the round trip lands on the other copy, so they went to
  the new-repeat model. CHM13: 299/299 after adding the rule that a converted repeat lying
  wholly inside a catalogued repeat (with compatible motif length) matches it; without it, a
  repeat with fewer copies in CHM13 covered too little of the GRCh38 repeat to match.
- Code: `vntrlen/liftover.py`, unit tests `tests/test_liftover.py`.

**Other GRCh38 versions and chromosome names (2026-12-11).** vntrlen now accepts any GRCh38
version. It compares the BAM/CRAM header with the models' reference by contig name (`chr1` or
`1`), length and, where the header has them, sequence checksums (M5), and records which version
the reads were aligned to in `run_info.json`. Anything other than the 1000 Genomes analysis set
is flagged `reference_version_untested`. Before this, files with `1`-style names were refused;
had they been let through, a bug would have silently replaced the reference GC content of each
repeat with the motif's. Check: one HG002 file (Test 2 A0; chr21 plus the 3,000 depth windows)
as `chr1`-named BAM, `1`-named BAM (with a `21`-style BED) and `1`-named CRAM (encoded against
a `1`-named copy of the reference, decoded with ours), 300 chr21 repeats:

| File | Calls identical to the `chr1` BAM | Reference reported |
|---|---|---|
| `1`-named BAM | 300 of 300 (estimate, interval, tier, flags) | same as the models |
| `1`-named CRAM | 300 of 300 | same as the models |

All 3.2 million reads in the `1`-named CRAM decoded identically with our `chr1`-named
reference (htslib matches the names itself). Unit tests (`tests/test_reference_version.py`):
contigs renamed Ensembl-style (`KI270706.1`) match by checksum; a version missing contigs
or with a masked chromosome is described and flagged, not refused; a CRAM whose reference
sequence differs asks for `--cram-reference`; other builds are still refused.

Side finding: 61 catalogue repeats lie in sequence that is N-masked in the 1000 Genomes GRCh38
reference (53 in the chrY region identical to chrX, whose reads map to chrX). They can never
have reads; their calls should come out NA. **Checked 2026-12-11** on HG002 (Test 2 A0): 52 of
the 61 had no reads and were tier NA, but the file still carried a number in `est_units` (the
model's value for zero signal) with flags `.`. Fixed: NA calls now have empty estimate and
interval columns and the flag `no_reads` (the new-repeat model already did this). The other 9 are
only partly masked, have reads and get ordinary calls. In the Test 1 runs, scored with the old
code, about 0.1% of calls were NA at every depth (66 of 60,504 at full depth, 3,436 of 3.1 million
at 10x), so the scores above change by a negligible amount; later scoring uses the fixed code.

---

## Planned tests

- **Test 2 — same person, different sequencing.** HG002 and HG005 (long-read truth, never
  used in training) and test person HG00514, with public data from other platforms and library
  preps. Data located 2026-12-10; most are indexed BAM/CRAM on public servers, so only the reads
  near the catalogue repeats (about 5% of each file) need downloading. Shortlist, chosen so that
  most datasets change one thing at a time:

  | | Data | Changes |
  |---|---|---|
  | A | HG002 NovaSeq 6000, PCR-plus, 30x (Google, GRCh38 same as training) | PCR only |
  | B | HG002 HiSeq X, PCR-free, 30x (Google, same reference) | instrument only |
  | C | HG005 HiSeq X, PCR-plus, 30x (Google, same reference) | instrument + PCR |
  | D | HG002 Ultima UG100, ~40x (Ultima, same contig set) | chemistry, single-end |
  | E | HG005 Element AVITI, 78x (GIAB, GRCh38 no-alt) | chemistry; reference variant |
  | F | HG002 MGI/BGI DNBSEQ, PCR, 100x (GIAB; GRCh38 with alts) | platform + PCR; thin to 30x |
  | G | HG00514 HiSeq 2500, PCR-free, 2x250, ~75x (HGSVC, same reference) | read length |
  | H | HG002 NovaSeq X, 30x (FASTQ only, needs alignment) | newest Illumina |

  vntrlen reads each repeat +/- 11 kb, so a streamed file is about 25-30% of the whole file
  (not 5% as first estimated); datasets are therefore processed one at a time and the reads
  deleted after genotyping. Script: `validation/run_platform.py`. It also downloads the 3,000
  random depth windows vntrlen samples (fixed seed, computed in advance from the file header).
  **Check (2026-12-10):** our local HG00513 CRAM streamed this way (7.6 of 30.3 GB) gave
  calls identical to the whole file on 300 random repeats (estimate, interval, tier), and an
  identical measured depth, fragment size and GC profile. E and F use other GRCh38 versions;
  vntrlen accepts them and flags the calls `reference_version_untested`, and these two datasets
  test whether that flag can be lifted.

  Added baselines: the same Google collection has HG002 and HG005 NovaSeq 6000 **PCR-free**
  sets from the same lab, so each person has a 2x2 design (NovaSeq/HiSeq X x PCR-free/PCR-plus)
  in which every comparison changes one thing (script ids A0-A3, C0-C3). Check accuracy where truth exists, and whether calls change when only the sequencing
  changes.
- **Test 3 — aligner.** Realign test people's reads with other aligners (e.g. DRAGEN,
  minimap2) and from FASTQ with vntrlen's own BWA-MEM step; compare with the original calls.
  Decides how FASTQ input is supported. The same run checks `--realign`: one test person's
  CRAM realigned by vntrlen (the reads go through exactly the steps they would from an hg19 or
  CHM13 file) should give calls close to the original alignment's. If they do, the
  `realigned_from` flag can be lifted.
- **Test 4 — PCR and GC.** PCR-free vs PCR-plus libraries of the same person (Test 2 data A, C, F); check whether
  applying the per-sample GC-coverage correction removes any difference.

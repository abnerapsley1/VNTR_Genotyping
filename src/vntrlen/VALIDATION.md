# vntrlen validation record

A running record of how we test vntrlen: what each test asks, why, how it was run, what it
found, and what that lets us claim. Newest results update the summary below.

Accuracy is measured against long-read genotypes (vamos, TRCompDB v3.0) of people the
models never saw. "Units" are repeat units; "combined length" is both alleles added together.

**What the truth is.** TRCompDB ran vamos on haplotype-resolved *assemblies* built from long
reads (HPRC hifiasm, HGSVC Verkko and others; 416 people), not on the raw reads: each VCF column
is one person's pair of assembled haplotypes (e.g. `HPRC-phase2__HG002_pat/..._mat`). Each
haplotype's repeat is read directly off its assembly, so the truth is exact where the assembly
is right. Two consequences. (1) Assembly errors become truth errors, and they are most likely in
the longest, most complex repeats. (2) A call is scored only where both of the person's
haplotypes were called, so repeats that did not assemble in that person drop out: on average
58,526 of 60,504 repeats per test person (95-99%) are scored, and the most variable repeats
drop out more often (93% scored, vs 97% for stable ones). Accuracy figures therefore describe
repeats that assemble well, and may flatter performance at the hardest ones.

## What we can claim today

| Condition | Status | Claim |
|---|---|---|
| 1000 Genomes-style data: Illumina NovaSeq, PCR-free, 2x150 bp, BWA-MEM to GRCh38, 29-62x | **Tested** (Test 0) | Mean error 0.83 units over 60,504 repeats; 90% intervals contain the truth 95% of the time (91% for the research model); less error than danbing-tk in every repeat-variability group, with or without its bias correction |
| Lower read depth (5-20x) | **Tested** (Test 1) | Usable down to 15x: mean error 0.99 units at 20x, 1.08 at 15x; 90% intervals contain the truth 93-94% overall, 88-91% at variable repeats. Below 15x calls are flagged `depth_below_validated` and lose PASS |
| NovaSeq 6000 PCR-free from another lab | **Tested** (Test 2) | Mean error 1.0-1.1 units; 90% intervals contain the truth 92-93% |
| PCR-plus libraries; HiSeq X | Tested (Test 2), flagged | PCR-plus: error +20%, intervals 91%. HiSeq X: error +30-58%, estimates run long at variable repeats, intervals 88-93% overall but 69-80% at variable repeats |
| Element AVITI | Tested (Test 2 E), flagged | Error doubles (2.2 units); estimates run short at variable repeats; intervals 90% overall, 51-64% at the most variable repeats |
| Ultima UG100 | Tested (Test 2 D), flagged | Not usable: error 4.1 units, intervals 67% |
| MGI/BGI DNBSEQ | Tested (Test 2 F), flagged | Error 3.3 units overall, 2.5 away from ALT regions (baseline 0.9); estimates run short at variable repeats; intervals 87% |
| HiSeq 2500, 2x126 reads | Tested (Test 2 G), flagged | Error 2.9 units vs 0.8 for the same person's NovaSeq data; intervals 83% |
| NovaSeq X; reads longer than 151 bp | Not tested (no public data with long-read truth found) | Flagged by instrument or read length |
| Other aligners: bwa-mem2 | **Tested** (Test 3) | Same as BWA-MEM: error 0.79 vs 0.78 and 0.93 vs 0.91, 97-98% of calls within 0.5 unit of the original (two people) |
| Other aligners: minimap2 | Tested (Test 3), flagged | Away from ALT regions error 1.00 vs 0.73 and 1.15 vs 0.86 with BWA-MEM (two people); near ALT regions badly wrong, flagged and LOW_CONF. DRAGEN: not available to test |
| PCR-amplified libraries, GC correction | Tested (Test 4) | PCR-plus effect covered by Test 2. A per-sample GC correction did not help: error rose for 10 of 12 datasets; not used by default |
| Repeats outside the catalogue (new-repeat model) | Tested on held-out repeats (research) + package parity | Mean error 2.5 units; never PASS; intervals too narrow at highly variable repeats |
| User-built models (`vntrlen build`, the user's own repeats and long-read truth) | **Tested** (Test 5), fixed | With per-allele truth: 20 people give error 0.82-0.91 units (shipped models 0.67-0.73 on the same repeats; new-repeat model 2.2-2.5), 50 people 0.83-0.86, 212 people 0.75-0.78; intervals 94-95%. Without per-allele truth, reusing the shipped correction models was badly wrong (error 2.8-3.0, still mostly PASS); `build` now retrains instead (error 0.75-1.0). Built from 1000 Genomes people and tested on 1000 Genomes people |
| Single-end reads | Tested (pairing removed from one test person; Ultima, Test 2 D) | Same reads unpaired: error 2.1 vs 0.78 paired, intervals 78% vs 96%, worse even at repeats that never vary. Flagged `single_end_unvalidated`; calls are never PASS |
| Reads aligned to other GRCh38 versions (no-alt, GIAB v3, with patches/alts) | **Tested** for a primary-chromosomes-only GRCh38 (two people, Test 3), not flagged; other versions only together with a platform change (Test 2 E, F), flagged | Primary-only reference: error +5-6% vs the full reference (0.83 vs 0.79; 0.99 vs 0.93), intervals unchanged (96%, 93%), 97-98% of calls within 0.5 unit. The models' reference with contigs removed (primary-only, or no ALT/decoy) is accepted without a flag; any other version is flagged `reference_version_untested` (never PASS). A reference with ALT contigs used without ALT-aware alignment misplaces reads near ALT regions (Test 2 F, realignment check); detected, and those calls flagged `near_alt_not_alt_aware` |
| Chromosomes named `1` instead of `chr1` (same GRCh38 sequence) | Checked (feature check) | Calls identical to the `chr1` file |
| Reads aligned to other builds (CHM13, hg19) | Refused, or realigned with `--realign` (checked on one test person: same accuracy as the original alignment) | Not flagged; source build recorded in run_info.json |
| BED and output in hg19 or CHM13 coordinates (`--coords`) | Checked (feature check) | 99% of catalogue repeats convert; calls identical to GRCh38 runs |
| Sex chromosomes (chrX, chrY) | **Tested** (52 test people), fixed | Women's chrX: error 1.03, intervals 94%. Men's chrX: now the length of the one copy, error 0.78, intervals 92% (before the fix: reported double, error 15). chrY: no calls for women; men's calls are LOW_CONF (no training data; error 1.9, intervals 67%) |
| Exome / targeted panels | Not supported | Out of scope |

Until a condition is tested, results outside the first row should be treated as unvalidated.

### How vntrlen enforces this (added 2026-12-10)

Each model set stores the sequencing conditions of the people it learned from
(`conditions.json`; for the shipped models, 238 people: depth 29.6-56x, 150 bp reads,
fragment-size median 395-463 bp, 2.6-3.7% of reads with mapping quality 0, GC-rich/GC-average
coverage ratio 1.05-1.34, all NovaSeq 6000 aligned with BWA-MEM). Before genotyping, vntrlen
measures the same values for each sample, reads the aligner from the BAM/CRAM header and the
sequencer model from the read names. A sample outside the range
gets a flag on every call (`depth_below_validated`, `read_length_untested`,
`fragment_size_untested`, `mapping_quality_profile_untested`, `gc_coverage_untested`,
`aligner_untested`, `instrument_untested`), and its PASS calls become LOW_CONF. The flags and measured values are also
written to `run_info.json`. Samples with median depth below 1x over random genome windows
(exomes, targeted panels) are refused.

The minimum validated depth is 15x, set from Test 1 (it was 26.6x, 10% below the lowest
training depth, until Test 1 finished). When a later test shows a condition is safe, its range in `conditions.json` is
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
  people excluded). Its output is k-mer counts. Since 2026-12-21 they are first corrected with
  danbing-tk's own invariant-k-mer bias correction (Lu et al. 2023, Genome Research;
  `danbing-tk-pred`), then turned into lengths with a per-repeat line fitted on training people.
  Two other versions are scored too: no bias correction (our earlier setup) and bias
  correction with danbing-tk's own ratio formula (dosage ÷ a per-repeat scale).
- **GangSTR 2.5**: all repeats, sex inferred per person.

**Results (date 2026-10-23, current shipped models).**

vntrlen alone, 52 test people x 60,504 repeats (60,239 with long-read truth in at least one
test person; 3.04 million calls scored): mean error 0.83 units; 88% of calls within 1 unit; 90%
intervals contain the truth 95% of the time (94.8%); 98.6% of calls are PASS, with mean error
0.77. (The research model's own intervals contained the truth 91% of the time; the package's
are a little wider because it rounds interval ends outward to whole units and always includes
its own estimate. Re-scored 2026-12-18 from the shipped bundle's test predictions,
`data/vntrlen_bundle/test_predictions_package.parquet`.) These pooled figures use unrounded
estimates and are kept for continuity with Tests 1-5; the paper's figures are the per-group
tables below (rounded estimates: pooled mean error 0.80 units, 92% within 1 unit).

**Metrics used in the paper (decided 2026-12-21).** Pooled numbers mislead: about a third of
calls are at repeats where the training people's lengths agree to the base pair (easy; guessing
the population average does almost as well), while the 3% of calls at the most variable repeats
carry 45% of all error. So every metric is reported per repeat-variability group: the spread of
combined lengths among the training people (central 90%, P95 - P5) **in bp**: 0, 1-24, 25-99,
100-299, 300-999, >=1000 bp. Groups are in bp, not repeat units, because a unit is 2 bp at some
repeats and over 100 bp at others. Every estimate is rounded to whole units, as vntrlen reports
it. One definition, used for every comparison: `src/VNTR_Benchmark/group_metrics.py` (bp spread:
`src/VNTR_Benchmark/make_panel_core_bp.py`).
- **Improvement over guessing the average**: 1 - error / error of guessing the training
  people's average length at the repeat. 0 = no better than the guess; negative = worse.
- **Ranking of people within a repeat**: Pearson r between estimate and truth across people at
  one repeat, averaged over repeats (>= 20 people, truth varies; constant estimate = 0).
- **Relative error**: mean |error| / true length.
- Also: mean error in units and in bp, share within 1 unit, 90% interval coverage and width.

vntrlen, all 52 test people and all 60,239 repeats with truth (3.04 million calls):

| Spread (bp) | Calls | Repeats | Mean error (units) | Mean error (bp) | Improvement over average | Ranking r | Relative error | Within 1 unit | 90% coverage | Interval width (units) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 956,647 | 18,874 | 0.03 | 0.8 | 0.25 | 0.22 | 0.2% | 100% | 98.5% | 0.0 |
| 1–24 | 967,272 | 19,137 | 0.16 | 2.2 | 0.28 | 0.33 | 1.4% | 99% | 94.7% | 0.4 |
| 25–99 | 511,627 | 10,132 | 0.45 | 8.6 | 0.36 | 0.57 | 2.7% | 93% | 90.4% | 1.6 |
| 100–299 | 296,503 | 5,868 | 1.02 | 24.6 | 0.40 | 0.68 | 3.6% | 81% | 92.7% | 4.4 |
| 300–999 | 210,656 | 4,199 | 2.87 | 68.9 | 0.44 | 0.74 | 5.6% | 62% | 93.2% | 12.7 |
| ≥1,000 | 100,665 | 2,025 | 10.91 | 274.1 | 0.63 | 0.84 | 11.2% | 35% | 92.1% | 49.2 |

Head-to-head with the same metrics, on the 2,071,792 calls (44,402 repeats) that vntrlen,
GangSTR and every danbing-tk version made (`src/VNTR_Benchmark/compare_by_group.py` ->
`src/VNTR_Benchmark/figures/compare_by_group.{png,tsv}`; re-scored 2026-12-21 with danbing-tk's
bias correction). danbing-tk and GangSTR lengths (bp) are converted to units with the repeat's
bp-per-unit and rounded, like vntrlen's. Columns in each cell: **vntrlen** / **danbing-tk
bias-corrected, per-repeat line** (the version in the figure) / danbing-tk without bias
correction / danbing-tk bias-corrected, its own ratio formula / **GangSTR**.

| Spread (bp) | Common calls | Improvement over average | Ranking r | Mean error (bp) |
|---|---|---|---|---|
| 0 | 758,048 | **0.26** / −2.33 / −12 / −18 / −119 | 0.24 / 0.10 / 0.05 / **0.28** / 0.26 | **0.5** / 1.8 / 6.4 / 12.1 / 89 |
| 1–24 | 772,450 | **0.29** / −0.11 / −1.36 / −3.47 / −19 | 0.35 / 0.28 / 0.16 / **0.37** / 0.17 | **1.7** / 2.7 / 6.0 / 10.9 / 56 |
| 25–99 | 339,534 | **0.47** / 0.27 / −0.04 / −0.88 / −10 | **0.66** / 0.52 / 0.37 / 0.56 / 0.17 | **6.4** / 9.4 / 13.4 / 25.1 / 147 |
| 100–299 | 141,023 | **0.58** / 0.26 / 0.17 / −0.20 / −5.4 | **0.81** / 0.58 / 0.50 / 0.59 / 0.10 | **15.3** / 29.5 / 33.5 / 49.5 / 259 |
| 300–999 | 53,039 | **0.69** / 0.34 / 0.30 / 0.21 / −2.4 | **0.89** / 0.65 / 0.59 / 0.63 / 0.09 | **31.4** / 73.5 / 80.1 / 89.4 / 378 |
| ≥1,000 | 7,698 | **0.71** / 0.40 / 0.40 / 0.29 / −1.1 | **0.87** / 0.69 / 0.69 / 0.68 / 0.06 | **196** / 425 / 423 / 494 / 1,585 |

Relative error (same order of tools), by group: vntrlen 0.2 / 1.5 / 2.9 / 3.8 / 5.2 / 15.4%;
danbing-tk corrected + line 1.0 / 2.5 / 4.6 / 7.7 / 14.8 / 85.0%; uncorrected 3.2 / 4.3 / 6.2 /
8.7 / 15.9 / 88.2%; corrected + ratio 7.2 / 11.1 / 13.0 / 12.1 / 17.0 / 113%; GangSTR 24.6 /
25.1 / 43.2 / 55.4 / 56.5 / 70.8%.

danbing-tk's bias correction helps it, as its authors report: with the per-repeat line it now
beats guessing the average from 25 bp spread up (it did not below 100 bp before), and its
error below 25 bp spread falls by 55–72% (6.4 -> 1.8 bp at 0 bp spread). It does not change danbing-tk at the
most variable repeats (≥1,000 bp). vntrlen still has the lowest error and the largest
improvement over guessing in every group, and the best ranking from 25 bp spread up. Two
exceptions in ranking, both at the most stable repeats, where most people share one length
and the ranking rests on a few rare carriers: danbing-tk with bias correction and its own
ratio formula ranks people slightly better than vntrlen at 0 bp (0.28 vs 0.24) and 1–24 bp
(0.37 vs 0.35), and GangSTR does at 0 bp (0.26). Both do so at many times vntrlen's error
(12 and 89 bp vs 0.5 bp at 0 bp spread); the ratio formula has no intercept, so its estimates
are scaled versions of the noisy dosage. GangSTR is worse than guessing in every group.

Call rates (share of the test calls with truth that each tool called), by spread group 0 /
1-24 / 25-99 / 100-299 / 300-999 / >=1000 bp: vntrlen 100% throughout; danbing-tk 88 / 89 / 85
/ 83 / 82 / 76% (86.5% overall; the same for all three versions to within 0.03%); GangSTR 90 / 89 / 77 / 57 / 31 / 13% (78% overall). The common
calls are therefore easier than vntrlen's full set (mean error 0.21 vs 0.80 units): only 348 of
the 2,025 repeats with spread >= 1000 bp are common.

Earlier pooled summary (2026-10-23, bp scale, unrounded; superseded by the tables above but kept
for the record): on the common repeats, median error 0.6% / 1.5% / 13.8% of true length and
within-repeat correlation 0.79 / 0.60 / 0.03 (vntrlen / danbing-tk / GangSTR); vntrlen vs
danbing-tk mean error 19.8 vs 38.9 bp, lower for all 52 test people individually
(`src/VNTR_Benchmark/work/compare/stats_ours_vs_danbing.csv`).

**Claim.** On 30x+ PCR-free NovaSeq data aligned with BWA-MEM to GRCh38, vntrlen estimates
combined VNTR length with less error than danbing-tk in every repeat-variability group (about
half from 100 bp spread up, even with danbing-tk's bias correction) and gives 90% intervals
that hold.

**Caveats.** danbing-tk's length step was fitted by us: its raw output is k-mer counts, and
its authors publish no length model for a new graph.

The bias correction follows the authors' procedure (Lu et al. 2023, Methods; code
`tools/danbing-tk/src/pred.h`):
- Each person's k-mer counts are divided by their genome-wide depth.
- At each repeat they are then divided by the mean of (observed ÷ expected) over the repeat's
  invariant k-mers.
- Invariant k-mers are repeat k-mers that occur the same number of times in every training
  haplotype. The authors ship this list only for their own graph, so we rebuilt it for ours
  (`src/VNTR_Benchmark/danbing_invariant_kmers.py`: 418 haplotypes; 8.2 million of 40.4
  million graph k-mers; at least one at 67% of the compared repeats, median 32). Haplotypes
  with no copy of a repeat are skipped for that repeat.
- Repeats with no invariant k-mers are left uncorrected, as `danbing-tk-pred` does.
- Our implementation matches `danbing-tk-pred` run on the same files (10 people; largest
  difference 4 in a million).

Where we differ from the authors:
- The invariant k-mers come from our 209 training people, not their 35 HGSVC genomes.
- Lengths come from a per-repeat fit to training people: a line, or danbing-tk's
  scale-only ratio. The 2021 paper's scale came from control regions.

~8,500 repeats were not compared because danbing-tk merges or widens some repeats. The truth
set comes from the same lab as danbing-tk.

---

## Test 1 — read depth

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

**Results (2026-12-11).** All 52 people, 60,504 repeats, 3.04 million calls per depth. "Full" is
the shipped scoring. The package reproduces it: two people (HG00621, HG00733) rerun at full depth
with the current code gave identical intervals and tiers on all 117,046 calls, and estimates
within 0.0005 units (rounding). Scores in `validation/work/depth/scores.tsv`.

| Depth | Mean error (units) | Within 1 unit | 90% interval contains truth | Tracks person-to-person differences (r) | Interval width (units) |
|---|---|---|---|---|---|
| full (29-62x) | 0.83 | 88% | 94.8% | 0.80 | 3.3 |
| 20x | 0.99 | 86% | 93.9% | 0.78 | 3.8 |
| 15x | 1.08 | 85% | 93.2% | 0.77 | 4.0 |
| 10x | 1.23 | 84% | 91.8% | 0.73 | 4.2 |
| 5x | 1.60 | 81% | 88.7% | 0.67 | 4.5 |

By how variable the repeat is (spread of lengths among people, units):

| Spread | Error full / 20x / 15x / 10x / 5x | Interval coverage full / 20x / 15x / 10x / 5x |
|---|---|---|
| 0 | 0.06 / 0.08 / 0.09 / 0.10 / 0.15 | 98% / 98% / 97% / 97% / 95% |
| 1 | 0.21 / 0.25 / 0.27 / 0.30 / 0.38 | 91% / 89% / 88% / 86% / 82% |
| 2-4 | 0.47 / 0.55 / 0.59 / 0.67 / 0.82 | 92% / 91% / 90% / 89% / 85% |
| 5-19 | 1.47 / 1.74 / 1.90 / 2.18 / 2.82 | 92% / 91% / 90% / 87% / 79% |
| 20-99 | 5.4 / 6.4 / 6.9 / 7.9 / 10.3 | 91% / 91% / 90% / 87% / 79% |
| >=100 | 24 / 29 / 31 / 36 / 47 | 92% / 91% / 91% / 88% / 82% |

Reading: error rises steadily as depth falls (+19% at 20x, +29% at 15x, +47% at 10x, about
double at 5x). The models widen their intervals at lower depth, but not quite enough: down to 15x
every group stays at 88-91%, close to the promised 90%; at 10x the variable repeats drop to
86-89%, and at 5x to 79-85%. Person-to-person tracking holds well to 15x (r 0.77 vs 0.80).

These runs used model files installed before `conditions.json` existed, so no depth flag was
applied and the tiers above are the models' own (share PASS: 99% full, 97% at 20x, 95% at 15x,
91% at 10x, 81% at 5x). With the shipped bundle, samples below the validated depth lose PASS.

Note on the coverage figure: the package's intervals contain the truth 94.8% of the time at full
depth on these people, more than the 91% reported for the research model, because the package
rounds interval ends outward to whole units and always includes its own estimate. The README
and Test 0 quote the package figure.

The tables above are the original scoring (groups by spread in repeat units, unrounded estimates). The paper uses the metrics below; where they differ, the text above refers to the original scoring.

**Paper metrics (2026-12-21).** Groups: spread of lengths among training people, bp; estimates rounded to whole units; `group_metrics.py`. Scores: `validation/work/depth/scores.tsv`.

| | Error (units) | Error (bp) | Improvement over average | Ranking r | Relative error | Within 1 unit | 90% coverage | Interval width | PASS |
|---|---|---|---|---|---|---|---|---|---|
| full (29-62x) | 0.80 | 18.6 | 0.53 | 0.48 | 2.1% | 92% | 94.8% | 3.3 | 99% |
| 20x | 0.95 | 22.8 | 0.44 | 0.42 | 2.6% | 90% | 93.9% | 3.8 | 97% |
| 15x | 1.04 | 25.3 | 0.39 | 0.38 | 2.9% | 90% | 93.2% | 4.0 | 95% |
| 10x | 1.19 | 29.5 | 0.30 | 0.32 | 3.5% | 88% | 91.8% | 4.2 | 91% |
| 5x | 1.55 | 39.4 | 0.09 | 0.24 | 4.8% | 86% | 88.7% | 4.5 | 81% |

Improvement over guessing the average, by spread (bp):

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| full (29-62x) | 0.25 | 0.28 | 0.36 | 0.40 | 0.44 | 0.63 |
| 20x | 0.03 | 0.13 | 0.24 | 0.28 | 0.35 | 0.56 |
| 15x | -0.10 | 0.07 | 0.15 | 0.21 | 0.29 | 0.52 |
| 10x | -0.36 | -0.07 | 0.03 | 0.08 | 0.20 | 0.44 |
| 5x | -0.99 | -0.37 | -0.23 | -0.17 | -0.05 | 0.26 |

Ranking of people within a repeat (r), by spread:

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| full (29-62x) | 0.22 | 0.33 | 0.57 | 0.68 | 0.74 | 0.84 |
| 20x | 0.16 | 0.27 | 0.49 | 0.61 | 0.69 | 0.80 |
| 15x | 0.13 | 0.24 | 0.44 | 0.56 | 0.65 | 0.78 |
| 10x | 0.10 | 0.19 | 0.37 | 0.50 | 0.60 | 0.74 |
| 5x | 0.06 | 0.12 | 0.26 | 0.38 | 0.49 | 0.66 |

90% interval coverage, by spread:

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| full (29-62x) | 99% | 95% | 90% | 93% | 93% | 92% |
| 20x | 98% | 94% | 89% | 91% | 92% | 91% |
| 15x | 98% | 93% | 88% | 90% | 91% | 91% |
| 10x | 97% | 92% | 87% | 88% | 88% | 88% |
| 5x | 95% | 90% | 83% | 82% | 81% | 80% |

Reading (paper metrics): at full depth and at 20x vntrlen beats guessing the average in every
spread group. At 15x it is slightly *worse* than guessing at repeats with 0 bp spread
(improvement −0.10; a third of calls), at 10x also at 1-24 bp spread (−0.07), and at 5x at every
spread below 1,000 bp. At these stable repeats a guess is almost always right, so the extra noise
of low-depth estimates costs more than the read signals add. Ranking of people stays useful at
variable repeats down to 10x (r 0.60-0.74 at >= 300 bp). The pooled metrics hid this.

**Claim.** vntrlen is validated down to 15x (median depth over random genome windows): mean
error 1.08 units, 90% intervals containing the truth 93% of the time overall and at least 88% in every
repeat-variability group. `validated_min_depth` in the shipped `conditions.json` is set to 15
(`scripts/make_shipped_bundle.py`, `VALIDATED_MIN_DEPTH`); samples below it are flagged
`depth_below_validated:NNx` and their PASS calls become LOW_CONF. Calls at 10x remain useful
(error +47%, overall coverage 92%), but their intervals are too narrow at variable repeats.
The thinning test cannot show effects of low depth that thinning does not reproduce (e.g.
libraries made from less DNA, which have more PCR duplicates); Test 4 covers PCR libraries.

## Test 2 — same person, different sequencing (first part: NovaSeq/HiSeq X x PCR-free/PCR-plus)

**Question.** Does accuracy hold for data from other instruments and library preps, and does
vntrlen flag the data where it does not?

**Why.** All training data is NovaSeq 6000, PCR-free, from one lab (NYGC). Many cohorts used
HiSeq X and/or PCR-amplified libraries.

**Setup (2026-12-11).** Two people never used in training, HG002 and HG005, each with four 30x
datasets from one lab (Google, GRCh38 analysis set, BWA-MEM) in a 2x2 design: NovaSeq 6000 or
HiSeq X, PCR-free or PCR-plus. NovaSeq PCR-free (A0, C0) is the baseline; each other dataset
changes the PCR step, the instrument, or both. Truth: long-read genotypes (HPRC assemblies).
Scored as in Test 1, plus how far each person's calls move from their baseline calls.
Code: `validation/run_platform.py`, `validation/score_platform.py`; scores in
`validation/work/platform/scores.tsv`.

**Results.** About 57,700 repeats with truth per person.

| | Data | Mean error (units) | Within 1 unit | 90% interval contains truth | Shift from baseline (units) | Flags (shipped models) |
|---|---|---|---|---|---|---|
| A0 | HG002 NovaSeq, PCR-free (baseline) | 1.00 | 85% | 92% | | none |
| A1 | HG002 NovaSeq, PCR-plus | 1.23 | 83% | 91% | -0.06 | fragment size |
| A2 | HG002 HiSeq X, PCR-free | 1.58 | 80% | 88% | +0.94 | fragment size, instrument |
| A3 | HG002 HiSeq X, PCR-plus | 1.43 | 86% | 93% | +0.33 | instrument |
| C0 | HG005 NovaSeq, PCR-free (baseline) | 1.08 | 86% | 93% | | none |
| C1 | HG005 NovaSeq, PCR-plus | 1.26 | 84% | 91% | -0.26 | fragment size |
| C2 | HG005 HiSeq X, PCR-free | 1.40 | 81% | 89% | +0.64 | fragment size, instrument |
| C3 | HG005 HiSeq X, PCR-plus | 1.52 | 84% | 92% | +0.30 | instrument |

At the most variable repeats (spread of 20 or more units among people), 90% intervals contain
the truth 88-90% of the time at baseline, 83-84% with PCR-plus, and 69-80% on HiSeq X.

Reading:
- **Baseline.** On data like the training data but from another lab, the error is 1.00 and
  1.08 units. That is at the top of the range seen for the 52 test people (0.71-1.01, mean
  0.83). Intervals still hold (92-93%).
- **PCR-plus** (NovaSeq) adds about 20% error. Calls are not shifted on average, and intervals
  hold overall (91%) but are too narrow at variable repeats.
- **HiSeq X** adds 30-58% error, almost all of it at variable repeats, where estimates come out
  longer than the truth (shift +0.3 to +0.9 units on average). Intervals there drop to 69-80%.
  Stable repeats are as accurate as at baseline.
- Compared with the baseline, each other dataset moves a person's calls by more than 0.5 units
  at 25-32% of repeats. Most of this is at variable repeats; we have no same-library replicate to
  show how much is ordinary run-to-run noise.

**Flags.** Before this test, vntrlen read the training conditions as 2x150 reads exactly and
had no instrument check, so it flagged the baselines (2x151 reads) and left HiSeq X PCR-plus
unflagged (its fragment size and GC profile fall inside the training range). Changed
2026-12-11: read length may differ by 2 bp, and the sequencer model is now read from the read
names (Illumina flowcell type, e.g. `...DSXX` NovaSeq 6000, `...CCXX` HiSeq X; all 87 local
training CRAMs are NovaSeq 6000). Samples from another sequencer get
`instrument_untested:MODEL`; reads renamed on archiving (e.g. `SRR...`) give no flag. The table
shows the flags of the shipped models with these changes: every dataset less accurate than its
baseline is flagged, and the baselines are not. (These runs used model files without
`conditions.json`, so their own output carries no condition flags; the scorer recomputes them
from each run's measured profile.)

**Other chemistries (2026-12-11).**

| | Data | Mean error (units) | Within 1 unit | 90% interval contains truth | Shift from baseline (units) | Flags (shipped models) |
|---|---|---|---|---|---|---|
| D | HG002 Ultima UG100, single-end, 39x | 4.09 | 67% | 67% | -1.18 | single-end, read length (323 bp), GC coverage (0.90) |
| E | HG005 Element AVITI, PCR-free, 78x thinned to 33x (GIAB GRCh38 no-alt) | 2.15 | 84% | 90% | -1.17 | reference version, GC coverage (0.79) |
| F | HG002 MGI/BGI DNBSEQ, PCR, 100x thinned to 30x (GIAB GRCh38 with alts, not ALT-aware) | 3.26 | 81% | 87% | -1.01 | reference version, fragment size (331 bp), GC coverage (0.85) |
| G | HG00514 HiSeq 2500, PCR-free, 2x126, 73x (HGSVC, same reference, ALT-aware) | 2.87 | 79% | 83% | +0.52 | read length (126 bp), fragment size (570 bp), GC coverage (0.51) |

- **Ultima (D)** is not usable with these models. It is worse at every kind of repeat, including
  stable ones (0.89 units vs 0.09 at baseline), and its intervals contain the truth only 67% of
  the time. It was first refused outright: vntrlen took reads with a median length over 300 bp
  for long reads, and Ultima's single-end reads have a median of about 310 bp. The limit is now
  1,000 bp. Single-end calls were flagged but could still be PASS; they now never are.
- **Element (E)** matches baseline at stable repeats but runs short at variable ones (error
  14 units at repeats spreading 20-99 units vs 6 at baseline; intervals 51-64% there). Two
  things change at once (chemistry and reference version), so this data cannot say which
  matters. Its GC coverage pattern is flatter than any training sample's (ratio 0.79 vs
  1.05-1.34), which Test 4's GC correction may address. Element read names are not
  Illumina-style, so no instrument flag; the GC and reference flags catch it.
- **MGI/BGI (F)** was aligned by its producers without ALT-awareness: at the chr11 site used
  for the realignment check, all 13 reads have mapping quality 0, against 79 well-mapped reads
  in the NovaSeq baseline. This is the same problem found in our own realignment (below). To separate the
  two causes, repeats were split by whether they lie within 1 kb of a region with an alternative
  copy in the reference (`vntrlen/data/alt_regions.json`, made from the `.alt` file: 182 regions,
61 Mb; 3,060 of 57,704 scored repeats):

  | | Outside ALT regions: error (bias) | Inside ALT regions: error (bias) |
  |---|---|---|
  | A0 NovaSeq PCR-free (baseline) | 0.94 (-0.28) | 2.04 (-0.58) |
  | A1 NovaSeq PCR-plus | 1.16 (-0.34) | 2.39 (-1.07) |
  | E Element (no-alt reference) | 2.00 (-1.27) | 4.90 (-3.38) |
  | F MGI/BGI | 2.51 (-1.62) | 16.66 (+3.76) |

  Inside ALT regions F is far off (16.7 units), as expected from misplaced reads. Outside them
  it is still 2.7 times the baseline's error and runs short by 1.6 units, like Element. So MGI's
  chemistry (and PCR) matters on its own, separately from the alignment problem. Like Element, F
  matches baseline closely at stable repeats (0.18 units) but not at variable ones (25 units at
  spread 20-99 vs 5-6 at baseline; intervals 56% there).
- **HiSeq 2500, 2x126 (G)** is test person HG00514, so its baseline is the same person's 1000
  Genomes NovaSeq 6000 data (shipped test scoring): mean error 0.76, intervals 95%. The HGSVC
  file was listed as 2x250 but its reads are all 126 bp. G is almost 4 times worse (2.87 units)
  and its intervals hold only 83% (50% at repeats spreading 20-99 units); estimates differ from
  the baseline's by 2.8 units on average and run 0.5 units long. Shorter reads, longer fragments
  (570 bp vs about 400-450) and a very different GC coverage pattern (0.51 vs 1.05-1.34) change
  at once, so the data cannot say which matters; the signals count reads in and around each
  repeat, and all three change those counts. The alignment is ALT-aware (14% of reads at the
  check sites with mapping quality 0) and the reference is the training one, so neither explains
  it. All three sample flags fire, so with the shipped models none of its calls are PASS. (The
  file was downloaded whole: the server dropped the connection during region-by-region reads.)

  **Now detected (2026-12-12).** When the alignment's reference has ALT contigs, vntrlen reads
  200 bp windows at 60 fixed sites inside ALT regions and measures the share of reads with
  mapping quality 0: 5% in 1000 Genomes training CRAMs (HG00731, HG02492), 10-11% in the Google
  NovaSeq/HiSeq X data (A0, C2; bwakit ALT-aware) and 100% in F. Above 50%, calls at repeats in ALT
  regions are flagged `near_alt_not_alt_aware` and are LOW_CONF at best; other calls are
  unaffected (`conditions.alt_awareness`; the result is in `run_info.json`). Rerun on F: 3,235 of
  60,504 calls flagged, estimates unchanged.

The tables above are the original scoring (groups by spread in repeat units, unrounded estimates). The paper uses the metrics below; where they differ, the text above refers to the original scoring.

**Paper metrics (2026-12-21).** One person per dataset, so no ranking r. Scores: `validation/work/platform/scores.tsv`.

| | Error (units) | Error (bp) | Improvement over average | Relative error | Within 1 unit | 90% coverage | Interval width | PASS | Shift from baseline |
|---|---|---|---|---|---|---|---|---|---|
| A0 | 0.96 | 23.4 | 0.40 | 2.8% | 89% | 92.2% | 3.7 | 91% | – |
| A1 | 1.18 | 28.3 | 0.26 | 4.0% | 88% | 90.5% | 3.7 | 93% | -0.06 |
| A2 | 1.52 | 35.9 | 0.05 | 5.5% | 85% | 87.9% | 3.9 | 93% | 0.94 |
| A3 | 1.39 | 33.4 | 0.13 | 3.1% | 89% | 92.6% | 3.8 | 95% | 0.33 |
| C0 | 1.04 | 23.8 | 0.33 | 2.8% | 90% | 93.1% | 3.8 | 93% | – |
| C1 | 1.21 | 28.8 | 0.22 | 3.6% | 88% | 90.9% | 3.7 | 93% | -0.26 |
| C2 | 1.35 | 31.8 | 0.14 | 4.7% | 86% | 89.0% | 3.8 | 94% | 0.64 |
| C3 | 1.47 | 35.0 | 0.05 | 3.6% | 88% | 91.6% | 3.9 | 94% | 0.30 |
| D | 4.05 | 101.5 | -1.53 | 19.4% | 75% | 67.5% | 4.6 | 67% | -1.18 |
| E | 2.11 | 52.8 | -0.36 | 3.9% | 87% | 89.8% | 3.6 | 0% | -1.17 |
| F | 3.21 | 83.6 | -1.01 | 6.2% | 86% | 87.1% | 6.6 | 0% | -1.01 |
| G | 2.83 | 73.2 | -0.79 | 5.6% | 84% | 83.2% | 3.7 | 75% | 0.52 |
| G baseline (HG00514, 1000 Genomes) | 0.72 | 17.2 | 0.54 | 1.9% | 92% | 95.4% | 3.3 | 99% | – |

Improvement over guessing the average, by spread (bp):

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| A0 | -0.43 | 0.11 | 0.05 | 0.06 | 0.31 | 0.57 |
| A1 | -1.82 | -0.32 | 0.04 | 0.05 | 0.17 | 0.43 |
| A2 | -3.27 | -0.69 | -0.19 | -0.20 | 0.01 | 0.23 |
| A3 | 0.04 | 0.17 | 0.15 | 0.01 | -0.07 | 0.22 |
| C0 | -0.67 | 0.07 | 0.06 | 0.10 | 0.27 | 0.45 |
| C1 | -2.98 | -0.31 | 0.00 | 0.05 | 0.14 | 0.36 |
| C2 | -5.30 | -0.68 | -0.13 | -0.15 | 0.07 | 0.33 |
| C3 | -1.21 | -0.08 | 0.01 | -0.16 | -0.21 | 0.21 |
| D | -18.81 | -4.53 | -2.19 | -1.34 | -1.24 | -1.15 |
| E | -1.19 | -0.19 | -0.15 | -0.20 | -0.38 | -0.41 |
| F | -1.84 | -0.43 | -0.40 | -0.63 | -0.93 | -1.19 |
| G | -2.85 | -0.73 | -0.50 | -0.93 | -0.90 | -0.74 |
| G baseline (HG00514, 1000 Genomes) | 0.30 | 0.27 | 0.33 | 0.37 | 0.44 | 0.66 |

90% interval coverage, by spread:

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| A0 | 97% | 93% | 86% | 86% | 90% | 90% |
| A1 | 94% | 91% | 87% | 88% | 88% | 83% |
| A2 | 91% | 90% | 87% | 84% | 82% | 74% |
| A3 | 98% | 94% | 89% | 89% | 83% | 74% |
| C0 | 98% | 94% | 87% | 88% | 91% | 90% |
| C1 | 94% | 92% | 88% | 88% | 88% | 84% |
| C2 | 92% | 90% | 87% | 85% | 83% | 80% |
| C3 | 97% | 94% | 88% | 86% | 81% | 74% |
| D | 57% | 72% | 82% | 77% | 63% | 39% |
| E | 97% | 93% | 87% | 85% | 74% | 55% |
| F | 94% | 91% | 86% | 81% | 68% | 45% |
| G | 95% | 89% | 78% | 65% | 59% | 45% |
| G baseline (HG00514, 1000 Genomes) | 99% | 95% | 91% | 93% | 94% | 93% |

Reading (paper metrics): even the baselines (A0, C0; NovaSeq PCR-free from another lab) do worse
than guessing the average at repeats with 0 bp spread (−0.43, −0.67), while the 1000 Genomes
test person HG00514 does better (0.30). With one person per dataset these numbers rest on few
errors at stable repeats, but they agree with the other signs that data from another lab is a
little less accurate. HiSeq X and the other chemistries fall below the guess at most spreads;
Ultima, Element, MGI and HiSeq 2500 at every spread.

**Claim.** NovaSeq 6000 PCR-free data from another lab: accuracy close to Test 0 (error
1.0-1.1 units, intervals 92-93%). NovaSeq PCR-plus: usable (error +20%), flagged. HiSeq X: usable
for stable repeats, but at variable repeats estimates run long and intervals are too narrow;
flagged. Element and MGI/BGI: usable at stable repeats, unreliable at variable ones (estimates
run short); flagged. Older Illumina data with short reads (HiSeq 2500, 2x126): error almost 4
times the same person's NovaSeq data; flagged. Ultima: not usable; flagged. A BAM aligned without ALT-awareness is badly
wrong at the 5% of repeats near ALT regions (MGI data F); vntrlen now detects this and flags
those calls.
NovaSeq X (H) was skipped: no public dataset with long-read truth was found (2026-12-12).

## Test 3 — other aligners (2026-12-14)

**Why.** All training data was aligned with BWA-MEM (ALT-aware). Users may have minimap2,
bwa-mem2 or DRAGEN alignments.

**How.** Test person HG00099's 1000 Genomes CRAM was turned back into paired FASTQ (all primary
reads) and aligned again to the same GRCh38 reference with each aligner's default short-read
settings (`validation/run_aligners.sh`): minimap2 2.31 `-ax sr`; bwa-mem2 2.2.1 with the `.alt`
file. Then duplicate marking, CRAM, and vntrlen on the result; scored against long-read truth and
against the original alignment's calls. DRAGEN is commercial and was not available.

| | Original (BWA-MEM, ALT-aware) | bwa-mem2 (ALT-aware) | minimap2 |
|---|---|---|---|
| Mean error, all repeats | 0.78 | 0.79 | 2.24 |
| Away from ALT regions (56,468 repeats) | 0.73 | 0.74 | 1.00 |
| Near ALT regions (3,049) | 1.65 | 1.66 | 25.2 |
| Within 1 unit | 89% | 89% | 87% |
| 90% intervals contain the truth | 96% | 96% | 93% |
| PASS calls (error among them) | 99% (0.70) | 99% (0.70) | 92% (0.84) |
| Repeats varying by 20-99 units / 100+ units | 4.9 / 23.9 | 4.9 / 24.6 | 15.3 / 90.3 |
| Same estimate as original (within 0.5 unit) | | 98% | 89% |

- **bwa-mem2** gives the same calls as BWA-MEM (mean difference 0.06 unit, the same as
  realigning with BWA-MEM itself, see the realignment check). Its header reads as BWA-MEM, it is
  detected as ALT-aware (5% of reads at the check sites at mapping quality 0), and no flag is raised.
- minimap2 is not ALT-aware: reads in regions that have ALT contigs get mapping quality 0. vntrlen
  detects this (98% of reads at the check sites at mapping quality 0), and every call near an
  ALT region is flagged `near_alt_not_alt_aware` and LOW_CONF. The shipped conditions also flag
  `aligner_untested:minimap2`, so no call is PASS on the strict reading.
- Away from ALT regions, minimap2 calls are usable but about 37% less accurate, mostly at the
  most variable repeats. Typical calls do not move (median difference 0.00).
- **Bug found and fixed: unbounded estimates.** In the first run about 100 calls near ALT regions
  had absurd estimates (up to 305,000 units; mean error 13.3). minimap2 left the flanks of these
  repeats at mapping quality 0, so the flank depth used as a denominator was near zero (0.002 vs
  36 in the original), and the depth ratios exploded (up to 3,367 vs 0.57). The curve's straight-line
  extrapolation turned that into lengths thousands of times too long. Estimates are now capped
  at 3x the longest length the long-read panel has at that repeat, flagged `estimate_capped`
  and LOW_CONF at best (`genotype.cap_estimates`). At 3x, none of the 3.04 million calls of the
  52 test people changes (Test 0 numbers unchanged); a 2x cap would change 4. The table above is
  with the cap (109 calls capped); without it the mean error was 13.3.

**Second person (2026-12-15).** The same steps for test person HG02011 (African Caribbean, male,
1000 Genomes) give the same picture:

| HG02011 | Original (BWA-MEM, ALT-aware) | bwa-mem2 (ALT-aware) | minimap2 |
|---|---|---|---|
| Mean error, all repeats (57,482) | 0.91 | 0.93 | 2.23 |
| Away from ALT regions (54,523) | 0.86 | 0.88 | 1.15 |
| Near ALT regions (2,959) | 1.94 | 1.89 | 22.1 |
| Within 1 unit | 87% | 87% | 85% |
| 90% intervals contain the truth | 93% | 93% | 90% |
| PASS calls | 98% | 98% | 92% |
| Same estimate as original (within 0.5 unit) | | 97% | 88% |

bwa-mem2 is again detected as ALT-aware and raises no flag; minimap2 is again detected as not
ALT-aware (97% of reads at the check sites at mapping quality 0). Away from ALT regions minimap2
is 34% less accurate (37% for HG00099). The sex-chromosome check reads one X and a Y for both
alignments (X 0.47, Y 0.46 of autosomal depth), as expected for this man.

### Other GRCh38 version: primary chromosomes only (2026-12-15; second person 2026-12-18)

**Why.** Many labs align to a GRCh38 without ALT, decoy and HLA contigs. Test 2 E and F used
other GRCh38 versions but also changed the sequencing platform, so the reference effect could not
be separated.

**How.** HG00099's and HG02011's reads were aligned with bwa-mem2 to the 24 primary chromosomes of the models'
reference (chr1-22, X, Y; same sequence, 3,342 other contigs removed) and compared with bwa-mem2
on the full reference, so only the reference changes. vntrlen was given the models' reference
with `--cram-reference` pointing to the primary-only file; it recognised the reference as
another GRCh38 version (24 of the models' 3,366 contigs, sequences identical). HG00099 was run
before the change below, so its calls were all flagged `reference_version_untested`; HG02011
was run after it.

| bwa-mem2 | HG00099 full reference (as training) | HG00099 primary only | HG02011 full reference | HG02011 primary only |
|---|---|---|---|---|
| Mean error, all repeats | 0.79 | 0.83 | 0.93 | 0.99 |
| Away from ALT regions | 0.74 | 0.78 | 0.88 | 0.93 |
| Near ALT regions (about 3,000) | 1.66 | 1.68 | 1.89 | 2.08 |
| Within 1 unit | 89% | 89% | 87% | 87% |
| 90% intervals contain the truth | 96% | 96% | 93% | 93% |
| Intervals, most variable repeats (spread >=100) | 92% | 90% | 90% | 88% |
| Same estimate as original alignment (within 0.5 unit) | 98% | 98% | 97% | 97% |
| PASS calls (error) | 99% (0.70) | 0% (flag demoted all) | 98% (0.84) | 98% (0.85) |

- Removing the ALT and decoy contigs costs 5-6% accuracy (0.04-0.06 unit) in both people,
  slightly more than changing aligner and less than going from full depth to 20x (+19%, which
  keeps PASS). Without ALT contigs, reads from ALT regions stay on the primary chromosomes
  with normal mapping quality, so unlike minimap2 the calls near ALT regions are not badly
  harmed. The cost is largest at the most variable repeats (error +4% and +12%), where interval
  coverage drops 2 points, to 88-90%.
- **Changed (2026-12-18): the flag is lifted for this case.** A reference is no longer flagged
  when it is the models' reference with contigs removed: every contig in the alignment's header
  is one of the models' (by name and length, or by MD5), and the primary chromosomes' sequences
  are confirmed identical by the header's MD5s. This covers primary-only GRCh38 and the
  analysis set without ALT/decoy/HLA contigs (`GRCh38_no_alt_analysis_set`; between the two
  tested references, untested itself). A version with any contig of its own (e.g. chrEBV, or
  GIAB's), different (masked) sequence, or no MD5s in the header stays flagged; Test 2 E and F
  still are. `run_info.json` records `subset_of_models`. HG02011 above was genotyped with this
  rule: no flag, 98% PASS.

The tables above are the original scoring (groups by spread in repeat units, unrounded estimates). The paper uses the metrics below; where they differ, the text above refers to the original scoring.

**Paper metrics (2026-12-21).** Scores: `validation/work/aligners/scores.tsv`.

| | Error (units) | Error (bp) | Improvement over average | Relative error | Within 1 unit | 90% coverage | Interval width | PASS | Shift from baseline |
|---|---|---|---|---|---|---|---|---|---|
| HG00099 original (BWA-MEM, ALT-aware) | 0.74 | 17.7 | 0.56 | 1.9% | 92% | 95.8% | 3.3 | 99% | – |
| HG00099 bwa-mem2 | 0.75 | 18.0 | 0.55 | 2.0% | 92% | 95.8% | 3.3 | 99% | -0.01 |
| HG00099 bwa-mem2, primary-only reference | 0.79 | 18.9 | 0.53 | 2.0% | 92% | 95.6% | 3.3 | 0% | 0.01 |
| HG00099 minimap2 | 2.20 | 62.6 | -0.31 | 3.7% | 90% | 93.3% | 3.8 | 92% | 0.73 |
| HG02011 original (BWA-MEM, ALT-aware) | 0.88 | 20.9 | 0.54 | 2.4% | 91% | 93.2% | 3.3 | 98% | – |
| HG02011 bwa-mem2 | 0.90 | 21.2 | 0.53 | 2.4% | 91% | 93.1% | 3.3 | 98% | -0.01 |
| HG02011 bwa-mem2, primary-only reference | 0.96 | 22.7 | 0.50 | 2.5% | 91% | 93.0% | 3.3 | 98% | 0.01 |
| HG02011 minimap2 | 2.20 | 60.3 | -0.14 | 4.2% | 89% | 90.5% | 3.9 | 92% | 0.47 |

Improvement over guessing the average, by spread (bp):

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| HG00099 original (BWA-MEM, ALT-aware) | 0.41 | 0.31 | 0.35 | 0.42 | 0.46 | 0.65 |
| HG00099 bwa-mem2 | 0.40 | 0.31 | 0.35 | 0.41 | 0.45 | 0.64 |
| HG00099 bwa-mem2, primary-only reference | 0.37 | 0.30 | 0.34 | 0.38 | 0.40 | 0.63 |
| HG00099 minimap2 | 0.21 | 0.13 | 0.06 | -0.18 | -0.26 | -0.42 |
| HG02011 original (BWA-MEM, ALT-aware) | 0.31 | 0.27 | 0.38 | 0.39 | 0.45 | 0.66 |
| HG02011 bwa-mem2 | 0.29 | 0.25 | 0.36 | 0.38 | 0.44 | 0.65 |
| HG02011 bwa-mem2, primary-only reference | 0.29 | 0.26 | 0.35 | 0.36 | 0.41 | 0.61 |
| HG02011 minimap2 | 0.18 | 0.18 | 0.10 | 0.01 | -0.09 | -0.25 |

**Claim.** minimap2 alignments: usable away from ALT regions (error +34-37%, two people), flagged; calls near ALT
regions unreliable and flagged. bwa-mem2 (with the `.alt` file): equivalent to BWA-MEM. For best
results give vntrlen BWA-MEM or bwa-mem2 (ALT-aware) alignments, or FASTQ files. DRAGEN: untested.

## Sex chromosomes (2026-12-14)

**Why.** The models learned "combined length of both copies" from people with two copies. On
chrX outside the pseudoautosomal regions (PAR), men have one copy, so their long-read truth has one
haplotype; those calls were left out of training and of Test 0's scoring. chrY has no training data.

**How.** The shipped models were run on all 1,819 chrX and 226 chrY repeats for the 52 test
people (27 women, 25 men; `validation/score_sexchrom.py`) and scored against every long-read truth,
including one-haplotype truth.

| | Before the fix | After the fix |
|---|---|---|
| Women, chrX outside PAR (46,863 calls) | error 1.03, within 1 unit 87%, intervals 94% | unchanged |
| Women, chrX PAR (1,667) | error 1.25, intervals 89% | unchanged |
| Men, chrX outside PAR (43,561) | error 15.2: the estimate was twice the one copy; intervals 1%, yet 93% PASS | error 0.78, within 1 unit 90%, intervals 92% |
| Men, chrY (3,594) | error 31.2, intervals 5%, 99% PASS | error 1.90, within 1 unit 70%, intervals 67%; never PASS |
| Women, chrY | 4,287 calls on a chromosome they do not have, mostly PASS | no calls |

**What was wrong.** vntrlen estimated "both copies" everywhere, so for a man's chrX it reported
about twice the length of his one X (the estimate tracked 2x the truth: error 1.56, intervals 92%),
and it made confident calls on chrY for women from stray reads.

**Fix (`conditions.sex_chromosomes`, `genotype.sex_adjust`).** vntrlen now reads the copies of X and
Y from each sample's own reads: the median flank depth (mapping quality 20+) at chrX repeats outside
PAR, and at chrY repeats, relative to autosomal repeats. Across the 290 model people: one X
0.46-0.49, two X 0.76-0.96; Y present 0.36 or more, absent 0.004 or less, a clean gap. Then:
- one X: chrX calls outside PAR (estimate and interval) are halved to the length of the one copy,
  flagged `one_copy_chrX`;
- Y present: chrY calls are halved the same way, flagged `chrY_untrained`, and never PASS;
- no Y: chrY repeats get no call (`no_chrY_in_sample`);
- in between, or fewer than 20 repeats to measure: calls there are flagged
  `sex_chromosome_copies_unclear` and never PASS.
The copies found are written to `run_info.json` (`sex_chromosomes`). For all 52 test people the
data agreed with the recorded sex. One training person recorded as male (HG02300) has two X
copies and no Y in the data; vntrlen goes by the data.

(Scored by chromosome region and sex rather than by spread group: men's single-copy calls have no population-average baseline comparable to the two-copy panel, so the paper metrics are not applied here.)

**Claim.** chrX calls are as accurate for men (one copy) as for women (both copies). chrY calls
for men are rough and never PASS. No chrY calls for samples without a Y.

## Single-end reads (2026-12-14)

**Why.** Single-end data was only tested once, on Ultima (Test 2 D), which is poor for other
reasons too. This test isolates the effect of losing pair information.

**How.** HG00099's 1000 Genomes reads (NovaSeq, paired, 38x) around the catalogue repeats and the
depth windows were kept, but every read was made unpaired: pairing flags and mate fields removed,
the two reads of a pair renamed so they count as separate reads (`validation/run_singleend.py`).
Depth, read length and alignment are unchanged; only the pairing is lost.

| HG00099 | Paired (original) | Same reads, unpaired |
|---|---|---|
| Mean error | 0.78 | 2.11 |
| Within 1 unit | 89% | 72% |
| 90% intervals contain the truth | 96% | 78% |
| Repeats that never vary between people: error / intervals | 0.04 / 99% | 0.86 / 66% |
| Repeats varying by 20-99 units / 100+ units: error | 4.9 / 23.9 | 9.2 / 38.0 |
| Same estimate as paired (within 0.5 unit) | | 55% |
| PASS calls | 99% | 0% (flagged `single_end_unvalidated`) |

vntrlen recognised the file as single-end and used each repeat's single-end curve (8 of the 11
measurements; the three that need read pairs are dropped). Even so, error nearly triples, and
the point estimates wander at repeats whose length never changes (e.g. 7.5 for a repeat that is
always 8 units): the second-stage model was trained only on paired data, so its pair-based inputs
are missing here.

The tables above are the original scoring (groups by spread in repeat units, unrounded estimates). The paper uses the metrics below; where they differ, the text above refers to the original scoring.

**Paper metrics (2026-12-21).** Scores: `validation/work/singleend/scores.tsv`.

| | Error (units) | Error (bp) | Improvement over average | Relative error | Within 1 unit | 90% coverage | Interval width | PASS | Shift from baseline |
|---|---|---|---|---|---|---|---|---|---|
| HG00099 paired (original) | 0.74 | 17.7 | 0.56 | 1.9% | 92% | 95.8% | 3.3 | 99% | – |
| HG00099 single-end | 2.06 | 46.6 | -0.23 | 12.3% | 78% | 77.9% | 4.4 | 0% | 0.36 |

Improvement over guessing the average, by spread (bp):

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| HG00099 paired (original) | 0.41 | 0.31 | 0.35 | 0.42 | 0.46 | 0.65 |
| HG00099 single-end | -36.76 | -4.82 | -1.70 | -0.56 | -0.08 | 0.44 |

**Claim.** Single-end data: usable only as a rough guide (error about 2.7 times paired data,
intervals 78%); every call is LOW_CONF at best. Supporting it properly would need models trained
on single-end data.

## Test 5 — user-built models, `vntrlen build` (2026-12-17)

**Question.** When users build models for their own repeats from their own long-read truth,
how accurate are the calls, how many people are needed, and is the accuracy `build` reports for
itself honest?

**How.** The package's own build code (`vntrlen.build.run`) on the 3,009 held-out test repeats
(2,907 on autosomes; repeats with fewer than 20 build people with truth are dropped by `build`,
leaving 2,708-2,897). The shipped transfer and combining models never saw these repeats, so they
stand in for a user's own. Build panels: random subsets of the 212 training people with families
kept together, 20 people (3 draws), 50 (3 draws), 100 and 212. Each build was genotyped on the 52
test people, whom no build used, and scored against two-haplotype long-read truth. Each build
was run twice: reusing the shipped combining models (intervals recalibrated on the build people)
and retraining them. Feature extraction was replaced by the research feature tables (same values
as the package's extraction), and all model sets were kept in a separate store.
Script: `validation/run_build_test.py`; results `validation/work/build_test/summary.tsv`.

**Per-allele truth matters.** The first run gave each person's total length only (`allele1`,
`allele2` left out, as the truth format allows). Reusing the shipped combining models then gave
mean error 2.8-3.0 units at every panel size, worse than the new-repeat model, with 90-96% of
calls PASS (PASS error 2.4-2.8) and only 41% within 1 unit. Cause: `build` computes the
allele-level panel statistics (number of alleles, heterozygosity, distinct single-copy lengths)
only from per-allele truth; the shipped models lean on them, and with them missing they made
large, confident corrections (at repeats where all build people had the same length, 172 units,
estimates came out at 153). Putting back just those four statistics restored error 0.84.
Retraining the combining models on the build data instead worked (error 0.90-1.01 at 20 people,
0.75 at 212). **Fixed:** without per-allele truth `build` now retrains the combining models, and
`--retrain never` is refused (`build.has_allele_truth`; docs/usage.md).

**Results with per-allele truth** (52 test people; "Shipped" and "New-repeat" are those models on
exactly the same repeats and people):

| Build people | Combining models | Mean error | Shipped | New-repeat | 90% intervals | PASS (error) | Build's own estimate of its error |
|---|---|---|---|---|---|---|---|
| 20 (3 draws) | reused | 0.82-0.91 | 0.67-0.73 | 2.22-2.46 | 95% | 93% (0.57-0.59) | 1.53-1.78 |
| 20 (3 draws) | retrained | 0.91-1.20 | | | 94% | 93% (0.71-0.93) | 1.16-1.30 |
| 50 (3 draws) | reused | 0.83-0.86 | 0.76-0.77 | 2.51-2.54 | 95% | 97% (0.75-0.76) | 0.89-0.91 |
| 50 (3 draws) | retrained (default) | 0.84-0.86 | | | 95% | 97% (0.71-0.73) | 0.91-0.98 |
| 100 | reused / retrained | 0.81 / 0.79 | 0.78 | 2.55 | 95% | 98% (0.72 / 0.67) | 0.85 |
| 212 | reused / retrained | 0.78 / 0.75 | 0.78 | 2.55 | 94% | 99% (0.71 / 0.65) | 0.81 / 0.80 |

- **20 people are enough to be useful.** Error is about 20% above the shipped models (built from
  212 people and a 330-person panel) and a third of the new-repeat model's. From 100 people a
  build matches the shipped models; at 212 retraining is slightly better (0.75).
- **Intervals hold at every size:** 94-95% of truths inside the 90% intervals (as conservative
  as the shipped models), 90-93% at repeats varying by 5 units or more.
- **Retraining threshold.** Below 50 people reusing the shipped combining models is better
  (retraining on 20 people: 0.91-1.20); at 50 the two are equal; above, retraining is slightly
  better. The default (retrain from 50 people and 1,000 repeats) fits this.
- **Self-report is honest, and conservative for small panels.** At 50+ people the build's
  cross-validated error is within 10% of its error on new people. At 20 people it overstates
  error about twofold (1.5-1.8 vs 0.8-0.9) and understates interval coverage (88-89% vs 95%),
  because its cross-validation fits each curve on 16 of the 20 people.

**Caveats.** Build and test people come from the same 1000 Genomes data (same sequencing,
population mix and truth pipeline); a user's cohort will differ in some of these. The repeats
are held out from the combining models but come from the same catalogue. Features came from the
research tables, not from `build`'s own extraction (shown equal elsewhere).

The tables above are the original scoring (groups by spread in repeat units, unrounded estimates). The paper uses the metrics below; where they differ, the text above refers to the original scoring.

**Paper metrics (2026-12-21).** 52 test people on the 2,907 autosomal test repeats.

Truth with allele lengths (`validation/work/build_test/scores.tsv`; draws 2-3 in the file):

| | Error (units) | Error (bp) | Improvement over average | Ranking r | Relative error | Within 1 unit | 90% coverage | Interval width | PASS |
|---|---|---|---|---|---|---|---|---|---|
| shipped catalogue | 0.74 | 18.4 | 0.51 | 0.49 | 2.4% | 92% | 94.7% | 2.8 | 99% |
| new repeat model | 2.50 | 55.8 | -0.65 | 0.48 | 7.7% | 78% | 91.0% | 8.6 | 0% |
| n212 auto | 0.71 | 17.6 | 0.53 | 0.50 | 2.0% | 92% | 94.4% | 2.8 | 99% |
| n212 never | 0.74 | 18.5 | 0.51 | 0.48 | 2.3% | 92% | 94.4% | 3.0 | 99% |
| n100 d1 auto | 0.75 | 18.7 | 0.51 | 0.48 | 2.1% | 92% | 94.8% | 3.1 | 98% |
| n100 d1 never | 0.77 | 19.2 | 0.49 | 0.45 | 2.4% | 92% | 94.5% | 3.1 | 98% |
| n50 d1 auto | 0.81 | 19.8 | 0.46 | 0.46 | 2.4% | 91% | 94.7% | 3.5 | 96% |
| n50 d1 never | 0.82 | 20.2 | 0.46 | 0.42 | 2.7% | 91% | 94.9% | 3.4 | 96% |
| n20 d1 always | 1.15 | 27.8 | 0.21 | 0.38 | 3.1% | 90% | 94.3% | 5.5 | 93% |
| n20 d1 never | 0.88 | 22.4 | 0.40 | 0.35 | 2.8% | 90% | 94.8% | 7.2 | 93% |

Improvement over guessing the average, by spread (bp):

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| shipped catalogue | -0.00 | 0.31 | 0.36 | 0.39 | 0.43 | 0.61 |
| new repeat model | -24.23 | -3.96 | -1.41 | -0.71 | -0.60 | -0.00 |
| n212 auto | 0.37 | 0.36 | 0.38 | 0.39 | 0.44 | 0.62 |
| n212 never | 0.08 | 0.31 | 0.36 | 0.39 | 0.42 | 0.61 |
| n100 d1 auto | 0.35 | 0.36 | 0.35 | 0.37 | 0.41 | 0.61 |
| n100 d1 never | 0.03 | 0.31 | 0.33 | 0.36 | 0.39 | 0.60 |
| n50 d1 auto | 0.13 | 0.19 | 0.31 | 0.28 | 0.36 | 0.58 |
| n50 d1 never | -0.03 | 0.19 | 0.30 | 0.29 | 0.35 | 0.58 |
| n20 d1 always | -0.49 | 0.05 | 0.14 | 0.19 | 0.20 | 0.24 |
| n20 d1 never | -0.23 | 0.07 | 0.18 | 0.24 | 0.27 | 0.55 |

Truth total length only (`validation/work/build_test_noalleles/scores.tsv`; draws 2-3 in the file):

| | Error (units) | Error (bp) | Improvement over average | Ranking r | Relative error | Within 1 unit | 90% coverage | Interval width | PASS |
|---|---|---|---|---|---|---|---|---|---|
| shipped catalogue | 0.74 | 18.4 | 0.51 | 0.49 | 2.4% | 92% | 94.7% | 2.8 | 99% |
| new repeat model | 2.50 | 55.8 | -0.65 | 0.48 | 7.7% | 78% | 91.0% | 8.6 | 0% |
| n212 auto | 0.71 | 17.6 | 0.53 | 0.50 | 2.0% | 92% | 94.5% | 2.8 | 99% |
| n212 never | 2.94 | 72.6 | -0.94 | 0.38 | 15.9% | 56% | 90.6% | 4.6 | 96% |
| n100 d1 auto | 0.75 | 18.5 | 0.51 | 0.48 | 2.2% | 92% | 94.8% | 3.1 | 98% |
| n100 d1 never | 2.95 | 72.7 | -0.95 | 0.37 | 15.8% | 56% | 91.0% | 4.7 | 96% |
| n50 d1 auto | 0.82 | 19.8 | 0.46 | 0.46 | 2.4% | 91% | 94.9% | 3.5 | 96% |
| n50 d1 never | 2.96 | 72.7 | -0.96 | 0.36 | 16.0% | 56% | 90.9% | 5.0 | 94% |
| n20 d1 always | 0.96 | 25.1 | 0.34 | 0.39 | 3.0% | 90% | 94.6% | 5.3 | 93% |

Improvement over guessing the average, by spread (bp):

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| shipped catalogue | -0.00 | 0.31 | 0.36 | 0.39 | 0.43 | 0.61 |
| new repeat model | -24.23 | -3.96 | -1.41 | -0.71 | -0.60 | -0.00 |
| n212 auto | 0.36 | 0.36 | 0.38 | 0.39 | 0.44 | 0.63 |
| n212 never | -51.48 | -8.50 | -3.47 | -1.29 | -0.30 | 0.44 |
| n100 d1 auto | 0.34 | 0.36 | 0.35 | 0.36 | 0.41 | 0.61 |
| n100 d1 never | -51.40 | -8.48 | -3.47 | -1.30 | -0.32 | 0.44 |
| n50 d1 auto | 0.14 | 0.19 | 0.31 | 0.28 | 0.36 | 0.58 |
| n50 d1 never | -51.67 | -8.52 | -3.45 | -1.35 | -0.32 | 0.43 |
| n20 d1 always | -0.31 | 0.06 | 0.15 | 0.20 | 0.22 | 0.47 |

**Claim.** With per-allele long-read truth for 20 or more people, `vntrlen build` gives calls
about as accurate as the shipped models (within 20% at 20 people, equal from 100) with valid 90%
intervals, far better than the new-repeat model. Give per-allele lengths; with total lengths
only, `build` retrains its correction models (error within 25% of the per-allele case).

## Test 4 — GC-coverage correction (2026-12-13)

**Why.** Some Test 2 datasets (Element, MGI, HiSeq 2500, Ultima) have GC coverage patterns well
outside the training range. If that explains their errors, rescaling for it should help.

**How.** New experimental option `--gc-correct` (`vntrlen/gccorrect.py`). vntrlen already
measures each sample's relative depth in 8 GC bins (25-65% GC). The correction compares that curve
with the training people's average curve (stored as `gc_curve.json` next to the model) and
multiplies each depth-based signal by the ratio at the repeat's GC content (the repeat-to-flank
ratios by the ratio of the two). The model itself is unchanged. All 12 Test 2 datasets were
genotyped again with the option on and scored the same way.

| Dataset | Mean error, uncorrected | Mean error, corrected | 90% intervals, uncorrected -> corrected |
|---|---|---|---|
| A0 NovaSeq PCR-free (baseline) | 1.00 | 1.02 | 92% -> 92% |
| A1 NovaSeq PCR-plus | 1.23 | 1.21 | 91% -> 90% |
| A2 HiSeq X PCR-free | 1.58 | 1.71 | 88% -> 87% |
| A3 HiSeq X PCR-plus | 1.43 | 1.61 | 93% -> 92% |
| C0 NovaSeq PCR-free (baseline) | 1.08 | 1.10 | 93% -> 93% |
| C1 NovaSeq PCR-plus | 1.26 | 1.23 | 91% -> 91% |
| C2 HiSeq X PCR-free | 1.40 | 1.49 | 89% -> 89% |
| C3 HiSeq X PCR-plus | 1.52 | 1.64 | 92% -> 91% |
| D Ultima | 4.09 | 4.13 | 67% -> 67% |
| E Element | 2.15 | 2.31 | 90% -> 88% |
| F MGI/BGI | 3.26 | 3.41 | 87% -> 86% |
| G HiSeq 2500 2x126 | 2.87 | 3.96 | 83% -> 83% |

**Result.** The correction made things worse almost everywhere. Only NovaSeq PCR-plus improved,
by 2%. The datasets with the most unusual GC patterns, which it was meant to help, got 1-38%
worse, mostly at the most variable repeats (G at repeats varying by 100+ units: 111 -> 163). A
coverage curve from random 2 kb windows does not capture how coverage behaves inside repeat
arrays, so scaling by it adds noise rather than removing bias. The 8-person check on ordinary
test people was not run: the baselines (A0, C0) already got slightly worse.

The tables above are the original scoring (groups by spread in repeat units, unrounded estimates). The paper uses the metrics below; where they differ, the text above refers to the original scoring.

**Paper metrics (2026-12-21).** Without and with `--gc-correct`. Scores: `validation/work/platform/{,gc_corrected/}scores.tsv`.

| | Error (units) | Error (bp) | Improvement over average | Relative error | Within 1 unit | 90% coverage | Interval width | PASS |
|---|---|---|---|---|---|---|---|---|
| A0 | 0.96 | 23.4 | 0.40 | 2.8% | 89% | 92.2% | 3.7 | 91% |
| A0 with --gc-correct | 0.98 | 23.9 | 0.39 | 2.9% | 89% | 92.0% | 3.7 | 91% |
| A1 | 1.18 | 28.3 | 0.26 | 4.0% | 88% | 90.5% | 3.7 | 93% |
| A1 with --gc-correct | 1.16 | 27.3 | 0.27 | 4.1% | 88% | 90.5% | 3.7 | 91% |
| A2 | 1.52 | 35.9 | 0.05 | 5.5% | 85% | 87.9% | 3.9 | 93% |
| A2 with --gc-correct | 1.66 | 38.9 | -0.04 | 5.7% | 85% | 87.2% | 4.0 | 90% |
| A3 | 1.39 | 33.4 | 0.13 | 3.1% | 89% | 92.6% | 3.8 | 95% |
| A3 with --gc-correct | 1.58 | 38.0 | 0.02 | 3.4% | 88% | 91.5% | 3.9 | 91% |
| C0 | 1.04 | 23.8 | 0.33 | 2.8% | 90% | 93.1% | 3.8 | 93% |
| C0 with --gc-correct | 1.06 | 24.4 | 0.32 | 2.9% | 90% | 92.9% | 3.8 | 92% |
| C1 | 1.21 | 28.8 | 0.22 | 3.6% | 88% | 90.9% | 3.7 | 93% |
| C1 with --gc-correct | 1.18 | 27.6 | 0.24 | 3.6% | 88% | 91.0% | 3.7 | 91% |
| C2 | 1.35 | 31.8 | 0.14 | 4.7% | 86% | 89.0% | 3.8 | 94% |
| C2 with --gc-correct | 1.44 | 33.8 | 0.08 | 4.8% | 86% | 88.6% | 3.9 | 91% |
| C3 | 1.47 | 35.0 | 0.05 | 3.6% | 88% | 91.6% | 3.9 | 94% |
| C3 with --gc-correct | 1.60 | 38.0 | -0.03 | 3.8% | 88% | 91.0% | 4.0 | 91% |
| D | 4.05 | 101.5 | -1.53 | 19.4% | 75% | 67.5% | 4.6 | 67% |
| D with --gc-correct | 4.10 | 101.8 | -1.56 | 19.1% | 75% | 67.1% | 4.7 | 0% |
| E | 2.11 | 52.8 | -0.36 | 3.9% | 87% | 89.8% | 3.6 | 0% |
| E with --gc-correct | 2.27 | 56.6 | -0.46 | 4.5% | 86% | 88.4% | 3.7 | 0% |
| F | 3.21 | 83.6 | -1.01 | 6.2% | 86% | 87.1% | 6.6 | 0% |
| F with --gc-correct | 3.37 | 88.9 | -1.10 | 6.7% | 85% | 86.1% | 7.1 | 0% |
| G | 2.83 | 73.2 | -0.79 | 5.6% | 84% | 83.2% | 3.7 | 75% |
| G with --gc-correct | 3.93 | 106.4 | -1.48 | 6.9% | 83% | 82.5% | 4.4 | 63% |

**Claim.** No GC correction is applied. `--gc-correct` stays as an experimental option and is
not recommended; unusual GC patterns are flagged (`gc_coverage_untested`) instead. The model
bundle does not include `gc_curve.json`, so the option only works with a model set that has one.
PCR-plus libraries: see Test 2 (error +20%, flagged).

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

**Realignment (`--realign`), first run: BWA must be ALT-aware (2026-12-11).** Test person
HG00099's CRAM (38x) was realigned by vntrlen's own BWA-MEM step to the same GRCh38 and
genotyped. 96% of calls were within 0.5 units of the original alignment's calls and 71% were
identical, but mean error was 1.70 units against 0.78 for the original, almost all of it from about
600 repeats (1%), mostly GC-rich repeats near chromosome ends. Some of these were called thousands of
units long (all LOW_CONF, flag `signal_outside_training_range`). Cause: the reads at
these repeats had mapping quality 0 after realignment, but 60 in the original. Those regions also
have an alternative copy in the reference (`_alt` contigs). The 1000 Genomes data were aligned
ALT-aware, meaning BWA was given the reference's `.alt` file, which marks those contigs as
alternative copies, so reads keep their primary-chromosome placement. Our reference folder lacked
that file, so BWA split the reads between the two copies. Check: the 160 read pairs at
chr11:1,122,929 split 93/66 between chr11 and `chr11_KI270927v1_alt` (all mapping quality 0)
without the file, and 159/160 on chr11 with mapping quality above 0 with it. **Fixed:** vntrlen
now downloads the `.alt` file with the reference and refuses to align to a reference with ALT
contigs unless the file is present (`align.ensure_alt_file`); FASTQ input was affected the same
way. The realignment took 4.1 hours with 30 threads (not about 1 hour as first documented).

**Rerun with the fix (2026-12-11).** With the `.alt` file, the realigned calls match the
original alignment's: 98.4% of calls within 0.5 units of the original calls, mean absolute
difference 0.06 units, average shift -0.007 units (59,517 scored calls).

| HG00099 | Mean error | Within 1 unit | 90% interval coverage | PASS calls | PASS mean error |
|---|---|---|---|---|---|
| Original 1000 Genomes alignment | 0.780 | 88.95% | 95.8% | 98.75% | 0.703 |
| Realigned by vntrlen | 0.784 | 88.90% | 95.8% | 98.76% | 0.698 |

The two agree within 0.03 units of error at every spread level (largest gap: 24.13 against 23.86
at spread >=100). Realignment took 4.8 hours this time (machine shared with other jobs).
The tables above are the original scoring (groups by spread in repeat units, unrounded estimates). The paper uses the metrics below; where they differ, the text above refers to the original scoring.

**Paper metrics (2026-12-21).** Scores: `validation/work/realign/scores.tsv`.

| | Error (units) | Error (bp) | Improvement over average | Relative error | Within 1 unit | 90% coverage | Interval width | PASS | Shift from baseline |
|---|---|---|---|---|---|---|---|---|---|
| HG00099 original | 0.74 | 17.7 | 0.56 | 1.9% | 92% | 95.8% | 3.3 | 99% | – |
| HG00099 realigned by vntrlen | 0.74 | 17.9 | 0.56 | 2.0% | 92% | 95.8% | 3.3 | 99% | -0.01 |

Improvement over guessing the average, by spread (bp):

| | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| HG00099 original | 0.41 | 0.31 | 0.35 | 0.42 | 0.46 | 0.65 |
| HG00099 realigned by vntrlen | 0.39 | 0.31 | 0.35 | 0.41 | 0.46 | 0.65 |

**Claim:** `--realign` (and with it the BWA step used for FASTQ input) reproduces the original
alignment's accuracy, so the `realigned_from` flag was removed; the source build is recorded in
`run_info.json`. Caveat: one person, and the reads came from a GRCh38 file. Reads from hg19 or
CHM13 files go through the same steps (all primary reads, mapped or not, taken out and aligned
again), so we expect the same result, but did not test it directly.

---

## Planned tests

- **Test 2 — same person, different sequencing (D-G done, above; H skipped: no public data found).** HG002 and HG005 (long-read truth, never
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
  | G | HG00514 HiSeq 2500, PCR-free, ~75x (HGSVC, same reference; listed as 2x250, actually 2x126) | read length |
  | H | HG002 NovaSeq X, 30x: skipped, no public data found | newest Illumina |

  vntrlen reads each repeat +/- 11 kb, so a streamed file is about 25-30% of the whole file
  (not 5% as first estimated); datasets are therefore processed one at a time and the reads
  deleted after genotyping. Script: `validation/run_platform.py`. It also downloads the 3,000
  random depth windows vntrlen samples (fixed seed, computed in advance from the file header).
  **Check (2026-12-10):** our local HG00513 CRAM streamed this way (7.6 of 30.3 GB) gave
  calls identical to the whole file on 300 random repeats (estimate, interval, tier), and an
  identical measured depth, fragment size and GC profile. E and F use other GRCh38 versions;
  vntrlen accepts them and flags the calls `reference_version_untested`. (The flag was later
  lifted for the models' reference with contigs removed, tested on its own in Test 3; E and F
  are other versions and stay flagged.)

  Added baselines: the same Google collection has HG002 and HG005 NovaSeq 6000 **PCR-free**
  sets from the same lab, so each person has a 2x2 design (NovaSeq/HiSeq X x PCR-free/PCR-plus)
  in which every comparison changes one thing (script ids A0-A3, C0-C3). Check accuracy where truth exists, and whether calls change when only the sequencing
  changes.
- **Test 3 — aligner.** Realign test people's reads with other aligners (e.g. DRAGEN,
  minimap2) and from FASTQ with vntrlen's own BWA-MEM step; compare with the original calls.
  Decides how FASTQ input is supported. The same run checks `--realign`: one test person's
  CRAM realigned by vntrlen (the reads go through exactly the steps they would from an hg19 or
  CHM13 file) should give calls close to the original alignment's. Done: they did, and the
  `realigned_from` flag was lifted (see the realignment result above). Other aligners done: bwa-mem2 matches BWA-MEM, minimap2 is usable away from ALT regions, checked on two people (HG00099, HG02011; see Test 3 above); DRAGEN not available. A primary-chromosomes-only GRCh38 tested on its own for two people (error +5-6%, intervals unchanged); its flag lifted 2026-12-18.
- **Test 4 — PCR and GC.** PCR-free vs PCR-plus libraries of the same person (Test 2 data A, C, F); check whether
  applying the per-sample GC-coverage correction removes any difference. Done: it did not (see Test 4 above).
- **Test 5 — user-built models (`vntrlen build`), planned 2026-12-17. Done 2026-12-17 (see Test 5 above).**
  *Question.* When a user builds models for their own repeats from their own long-read truth,
  how accurate are the calls, how many people are needed, and is the accuracy the build reports
  for itself honest?
  *Why.* `vntrlen build` fits each repeat's own curve and panel statistics on the user's
  people, reuses the shipped transfer and combining models with intervals recalibrated on the
  user's people, and retrains the combining models when there are >= 50 people and >= 1,000
  repeats. None of this has been checked against truth the build never saw.
  *Design.*
  - Repeats: the 3,009 held-out test repeats. The shipped transfer and combining models never
    saw them, so they stand in for a user's new repeats.
  - Build people: random subsets of the 212 training people, families kept together, at
    20, 50, 100 and 212 people (3 draws each at 20 and 50, since small panels vary most).
  - Test people: the 52 test people, never used by any build.
  - Each build run twice where allowed: default (shipped combining models reused, intervals
    recalibrated) and `--retrain always`. With 3,009 repeats the default retrains at >= 50
    people, so `--retrain never` is the comparison there.
  - Compare with: the new-repeat model on the same repeats and test people (what a user gets
    without building), and the shipped catalogue models for these repeats (curves from all 212
    training people; the best case).
  *Measures.* Mean error, within 1 unit, 90% interval coverage overall and by population
  spread, PASS share and PASS error; and the build's own cross-validated accuracy
  (`performance_summary`) against its accuracy on the 52 test people.
  *Practical note.* `build` extracts features from read files. Reusing the research feature
  tables for these people would save re-reading 212 CRAMs; otherwise only reads near the 3,009
  repeats are needed (as in Test 2).
  *Decides.* The minimum number of people to recommend for `build`, whether its retraining
  threshold (50 people, 1,000 repeats) is right, and whether user-built repeats can be PASS.

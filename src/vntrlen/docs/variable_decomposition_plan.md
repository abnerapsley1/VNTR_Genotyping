# Plan: one sequencing variable at a time (simulation first)

Started 2026-12-26; restructured 2026-12-28 to put simulated reads first (user decision).  This is the
working record: everything done is written here as it happens (section 0 and the progress log, section 13).
Sections 4-9 end with **Decisions**; those were first written for real reads and now serve phase 3.

## 0. Approach and status (simulation first, decided 2026-12-28)

| Phase | What | Status |
|---|---|---|
| 1 | **Simulator pilot**: simulate reads at the standard training conditions from the long-read genome sequences of 8 test people; check the simulated reads score like those people's real reads | **stopped: fails the bar** (2026-12-28): after four tuning attempts on HG00514 the simulated reads still score far below the real reads (0.11 vs 0.54 overall); tuning stopped, results and options in "Phase 1 results" below; awaiting your decision |
| 1b | **Repeat-by-repeat comparison** (no new simulation): why does each repeat get a different number of reads in simulated and real data; do repeats fall into groups; can a per-repeat correction fix it; does the same approach work across real platforms | **done** (2026-12-30): a simulator bug found; the rest is repeat by repeat, not a few groups; no correction is exact enough; platforms: partly explained by GC, corrections help only a little.  See "Phase 1b" below; awaiting your decision |
| 2 | **Simulated campaign**: change one variable at a time in the simulator (depth, read length, fragment length, PCR, GC, machine/chemistry) | after phase 1 passes |
| 3 | **Real reads**: check the phase 2 findings on real data (sections 4-9 below, plus deep public data) | **running** (started 2026-12-31, user decision; phase 2 skipped because simulation cannot stand in for real reads).  Done: read length (section 4, incl. the 250 -> 150 arm), fragment length parts A and B (5), PCR (6), GC (7), machine step 1 (8).  Running: machine step 2 (error copies, N5 then N2).  Not started: section 9 (rebuilds; needs a scope decision)  See "Phase 3" below and each section's "Phase 3 run (2026-12-31)" |
| 4 | **Fixes** (section 10) | after review |

Decisions of 2026-12-28 (user's answers to the eight questions):

1. The running real-read read-length test is **stopped**; its scripts and anything finished are kept for phase 3
   (`src/vntrlen/validation/variables/`).
2. **Whole genome** simulation for the pilot (both chromosome copies, all reads aligned), so reads from look-alike
   regions elsewhere that map into repeats are included.  If simulating only the repeat regions (+/- 11 kb and the
   depth windows) gives the same answers on the pilot people, use regions-only for the many phase 2 scenarios.
3. **Realistic simulator**: learn each person's fragment lengths, error pattern and GC coverage from their own
   real data (NEAT can learn these from an alignment file), so the simulated reads are a close copy.
4. **Pilot people**: 8 of the 52 test people who have long-read genome sequences, spread across ancestry and
   real depth, including HG00514 (for the later HiSeq 2500 rebuild).
5. **Pass bar** (simulated standard data vs the same 8 people's real data):
   - overall improvement over guessing within 0.03;
   - each spread group within 0.05;
   - at least 90% of repeats get the same whole-unit estimate;
   - vntrlen's measured signals in the same range as real data;
   - the mismatch warning does not fire.

   If not met: tune the simulator first, and record each attempt here.
6. **All three tools** on simulated data (danbing-tk on the same 8 people).
7. **Deep real data** (option 1): look up now what exists (e.g. Genome in a Bottle HG002 deep runs, 2x250); no
   downloads until phase 3.
8. **Truth** for simulated reads = the repeat lengths in the same genome sequences the reads are simulated from.
   It must be the same assembly version that the long-read truth (vamos) was made from; checked in phase 1.

### Phase 1 details

- **Genome sequences**: the HPRC / HGSVC haplotype assemblies listed in `data/Benchmark/assemblies/assemblies.tsv`
  (two per person).  Downloaded to `data/Benchmark/assemblies/<sample>/` (new files only).
- **Simulation**: each chromosome copy at half the person's real depth, read length 150, paired.  Fragment
  length, error pattern and GC coverage learned from the person's real CRAM.
- **Processing**: the same path as real data: BWA-MEM, GRCh38 full analysis set, ALT-aware, duplicates marked
  (vntrlen's alignment code).  Then vntrlen (default settings), danbing-tk and GangSTR.
- **Scoring**: as figure 2 (per bp spread group), plus the pass bar above, plus a per-signal comparison of
  simulated vs real.
- **Extra check (cheap and strong)**: thin the simulated standard data to 20/15/10/5x.  The simulated depth curve
  should match the real depth curve (figure 2 panel A) for the same people.
- **Regions-only check**: simulate only the repeat regions for the same people and compare with whole genome
  (decision 2).
- **Where things go**: scripts in `src/vntrlen/validation/simulation/`, large files in
  `src/vntrlen/validation/work/simulation/`, tables in new files.  Nothing existing is overwritten.

### Phase 1 results (2026-12-29)

**In one line:** the simulator does **not** pass.  Even after four rounds of tuning, simulated reads of a
person's own genome give much worse answers than that person's real reads.  The main reason is that the
simulator puts a different number of reads at each repeat than a real Illumina run does.

Tested on HG00514 only.  The other seven people were not run through the full chain: one person was enough to show
the gap, and each person costs about 9-10 hours on the shared machine.

**Truth check (all 8 people):** the downloaded genome copies match the long-read truth at 95.1-95.6% of repeats
exactly and 96.6-96.9% within one motif copy (`work/simulation/truth/agreement.tsv`).  So the truth is right; the
problem is the reads.

**Real vs simulated, HG00514, best attempt (4).**  The numbers are improvement over guessing: 1 = perfect,
0 = no better than guessing the usual length, below 0 = worse than guessing.  Limit = largest allowed gap.

| Spread group | vntrlen real | vntrlen sim | danbing-tk real | danbing-tk sim | GangSTR real | GangSTR sim | Limit |
|---|---|---|---|---|---|---|---|
| 0 | 0.30 | -0.29 | -4.92 | -9.11 | -157.9 | -169.8 | 0.05 |
| 1-24 | 0.28 | 0.06 | -0.38 | -1.18 | -21.2 | -21.8 | 0.05 |
| 25-99 | 0.33 | 0.15 | 0.09 | -0.42 | -10.3 | -10.5 | 0.05 |
| 100-299 | 0.38 | 0.16 | -0.02 | -1.63 | -5.35 | -5.67 | 0.05 |
| 300-999 | 0.44 | 0.11 | 0.05 | -1.20 | -2.36 | -2.30 | 0.05 |
| >=1000 | 0.66 | 0.10 | 0.32 | -2.83 | -0.40 | -0.52 | 0.05 |
| all | 0.54 | 0.11 | 0.16 | -2.13 | -8.45 | -9.02 | 0.03 |

(`work/simulation/scores/seq4_passbar.tsv`, `seq4_pilot_by_group.tsv`)

**Pass bar, item by item (vntrlen, HG00514, attempt 4):**

1. Overall within 0.03: **fail** (0.11 vs 0.54).
2. Each spread group within 0.05: **fail** in all six groups (gaps 0.18-0.59).  danbing-tk also fails everywhere,
   and GangSTR fails in 6 of 7 rows.  So it is not a vntrlen-only problem.
3. At least 90% same whole-unit estimate: **fail**, 78% (92% at spread 0; 89% at 1-24; 67% at 25-99; 50% at
   100-299; 35% at 300-999; 16% at >=1000).  (`seq4_same_estimate.tsv`)
4. Signals in the same range: **averages yes, repeat by repeat no**.  Averages over all repeats are close: depth
   34.7 vs 35.6, in-repeat reads 56 vs 60, spanning pairs 27 vs 26.  The exceptions are clipped bases, about 20%
   higher, and anchored in-repeat reads, 20% lower.  But the pattern from repeat to repeat differs: simulated vs
   real depth pattern correlation 0.54, while two different real people agree at 0.73.  (`seq4_signals.tsv`)
5. Mismatch warning does not fire: **fail**, score 2.26 (real 0.49; the warning fires above 1.4).  The same in
   every attempt.

**Tuning attempts (all on HG00514; details in the progress log):**

| # | What was changed | vntrlen all | Mismatch score |
|---|---|---|---|
| 1 | NEAT with fragment lengths, GC coverage and error model learned from the real CRAM | -0.02 | 1.93 |
| 2 | + remove reads inside GC-rich repeats at the rate real data lacks them | 0.04 | 2.25 |
| 3 | + real-level sequencing errors (NEAT's own were nearly zero: a NEAT bug, worked around), extra errors in repeats | 0.03 | 2.24 |
| 4 | + remove read pairs rich in G/C runs (which real Illumina under-reads), extra errors in every repeat-like stretch | 0.11 | 2.26 |

Swap test (attempts 1, 3 and 4): when the simulated depth signals and in-repeat read counts are both replaced with
the real ones, the score returns to 0.54.  Fixing only one of the two does not help.

**Depth check (thinned, vntrlen, HG00514):**

| Depth | real | simulated |
|---|---|---|
| full (~33x) | 0.54 | 0.11 |
| 20x | 0.46 | 0.06 |
| 15x | 0.42 | 0.05 |
| 10x | 0.35 | 0.05 |
| 5x | 0.18 | 0.05 |

The simulated curve is flat at the bottom, so it cannot show the real fall with depth.
(`seq4_depth_by_group.tsv`)

**Regions-only check:** not usable (only 81% same estimate as the whole-genome simulation, and no faster).

**Time per person (shared machine):**
- NEAT: 1-2 h per genome copy (the two copies run side by side).
- Read changes: 46 min.
- BWA: 4.3 h, about 76 CPU-hours.
- vntrlen: 5 min, plus 4 min per thinned depth.
- GangSTR: 9 min for all five depths.
- danbing-tk: 1 h for all five depths.
- Total: about 9-10 h per person.
- Disk while running: 65-90 GB of reads and a 45 GB CRAM.

**What differs, in plain words:**
- Real Illumina runs put more reads at some repeats and fewer at others, for reasons tied to the local DNA
  sequence and the lab steps.
- The simulator spreads reads by a simple GC rule.  The overall GC curve matches, but repeat by repeat it does not.
- It also lets reads from look-alike repeats elsewhere in the genome land in catalogue repeats more often than
  real data does.
- We found and corrected the strongest known causes: missing reads in GC-rich and G/C-run-rich DNA, and too few
  sequencing errors.  Each one helped only a little.
- The rest seems to be many small sequence effects that no simple rule captures.

**Options for the next step (your decision; phase 2 not started):**

- **A. Real reads first (recommended).**
  - Go back to the real-read tests in sections 4-9.  Where possible, change one variable at a time on real reads:
    - cut reads shorter;
    - thin to lower depth;
    - keep pairs by fragment length;
    - drop reads by GC to tilt the curve;
    - add duplicate pairs.
  - Each of these keeps real repeat-by-repeat behaviour.
  - Use the existing other-platform samples for machine/chemistry.
  - Use the simulator only for things real reads cannot give (longer reads, Ultima-like errors).  Report those
    results as a direction, not a size.
- **B. One more simulator attempt (5): borrow the real depth pattern.**
  - Simulate deeper, then thin each repeat region to the average depth pattern of *other* real people at that
    repeat.  Other people agree at 0.73, against the simulator's 0.54.
  - Cheap per try: thinning the CRAM needs no new alignment.
  - It might fix the depth signals, but probably not the in-repeat read counts.
  - Cost about one day for HG00514.
- **C. Use the simulator only for relative changes** (simulated standard vs simulated variant).
  - Not recommended: the simulated standard is already at the bottom (0.11, flat across depth), so changes would
    not show.

**Files kept** (in `src/vntrlen/validation/work/simulation/`, about 340 GB):
- HG00514's original simulated FASTQ (64 GB) and the attempt-1 and attempt-4 CRAMs (45 + 46 GB), for option B or
  further checks.
- HG00128's NEAT FASTQ (92 GB) and HG01167's NEAT FASTQ with real-level errors (71 GB), so these need not be
  simulated again.
- Truth alignments (24 GB) and learned models (10 GB).

Deleted:
- the CRAMs of attempts 2 and 3 and of the regions-only run;
- the changed-read files of attempts 3 and 4;
- the regions-only FASTQs.

All score tables and vntrlen signal tables are kept.  All of the kept files can be deleted once you choose an
option.

### Phase 1b: repeat-by-repeat comparison (started 2026-12-30)

**Question (from you, 2026-12-30):** if we compare the real reads and the simulated reads repeat by repeat, can we
find exactly what differs?  Do repeats fall into a few groups?  And could the same method work on the other real
platforms we already have, so we can simulate changes (depth, read length and so on) for each platform?

**Plan (no new whole-genome simulation; everything uses files already on disk):**

1. For every catalogue repeat, compare vntrlen's signals (depth in the repeat, depth beside it, reads lying inside
   the repeat, pairs crossing it, and so on) between HG00514's real reads and the attempt-4 (and attempt-1)
   simulation.  Also compare HG00514's real reads with 7 other real people, to see the shared "real sequencing"
   pattern.  Estimate how much of the difference is plain counting chance (the noise floor).
2. Describe every repeat by things we can measure from the reference genome: GC, G/C runs, motif length, purity,
   look-alike copies elsewhere, segmental duplications, distance to the centromere, the person's repeat length.
3. Learn on half of the chromosomes how much of the real-vs-simulated difference these traits explain; test on the
   other half.
4. Look for a few plain groups of repeats that behave differently.
5. If the traits explain a lot: correct the simulated signals on the held-out half and score vntrlen again.
6. Platforms: the same comparison between real platforms of the same person (HG002, HG005, HG00514).

Scripts: `src/vntrlen/validation/simulation/compare/`.  Large files: `src/vntrlen/validation/work/simulation/compare/`.

**Results, part 1 (HG00514, real vs simulated; 2026-12-30):**

*In one line:* about three quarters of the repeat-by-repeat difference is real (not chance), but it does not
sort into a few groups, and no correction we can make from the DNA sequence is exact enough for vntrlen.

1. **How much is chance?**  (Chance = the spread expected from counting reads alone; checked by splitting each
   CRAM into two random halves: the simple Poisson value fits within 0-30%, up to 70% more for very high counts
   because reads come in pairs.  `noise_split_half.tsv`.)

   | Signal (log ratio, simulated vs real, repeat by repeat) | Spread | Share that is chance | Same, two real people |
   |---|---|---|---|
   | depth in the repeat | 0.16 | 23% | 0.08 (38% chance) |
   | depth beside the repeat (1 kb) | 0.09 | 8% | 0.03 (20% chance) |
   | reads fully inside the repeat | 0.15 | 27% | 0.10 (38% chance) |
   | depth in the repeat **relative to** depth beside it | 0.11 | 40% | 0.07 (58% chance) |
   | reads inside **relative to** depth beside it | 0.17 | 28% | 0.11 (39% chance) |

   (Spread = variance of the natural-log ratio; 0.16 means a typical repeat is off by a factor of about 1.5.
   Ratios capped at 7.4-fold; about 1% of repeats are capped, mostly places where a genome copy is missing from
   the assembly.  "Two real people" = HG00514 vs HG00128; the other people give the same.  `explain_by_signal.tsv`.)

2. **Why?  Two causes found.**
   - **A simulator bug** (see the progress log, 03:05): NEAT's depth changes with the position inside its 19 Mb
     work chunks (x0.74 to x1.43).  The exact factor was computed for every repeat (`neat_bug.py`,
     `neat_bug_factors.parquet`).  It explains **33%** of the depth-in-repeat difference and **57%** of the
     depth-beside-repeat difference.  But it moves the repeat and its surroundings together, so it explains only
     12-16% of the *relative* signals (in-repeat vs beside), which are the ones vntrlen relies on.
   - **Missing genome copies in the assembly**: 813 repeats have only one copy simulated, 1,160 none.
3. **Do the DNA traits explain the rest?**  Traits used: GC (repeat, 150/500 bp beside, 2/10/50/200 kb around),
   G/C runs, CpG, single-letter runs, very AT-rich stretches, purity, motif length and GC, look-alike copies
   elsewhere (bwa search of 150 bp pieces), segmental duplication, transposable elements, distance to centromere
   and chromosome end, HG00514's repeat length vs GRCh38.  Learned on odd chromosomes, tested on even ones and
   the other way round:

   | Signal | Not chance (the most that can be explained) | DNA traits | Bug | Traits + bug | + the usual real pattern of 7 other real people |
   |---|---|---|---|---|---|
   | depth in the repeat | 77% | 25% | 33% | 53% | 76% |
   | depth beside the repeat | 92% | 22% | 57% | 74% | 87% |
   | reads inside the repeat | 73% | 33% | 7% | 44% | 73% |
   | depth in vs beside | 60% | 18% | 12% | 37% | 69% |
   | reads inside vs beside | 72% | 24% | 16% | 45% | 72% |

   The DNA traits explain little of the person-to-person difference between real people (0-9%), as expected.
   The *usual real pattern* (how real reads behave at that repeat in other people) explains almost everything
   that is not chance: real HG00514 agrees with the average of 7 other real people at 0.85 (depth in vs beside),
   the simulation only at 0.69.  So each repeat has its own, repeatable "real sequencing" behaviour, but it is
   only partly written in the DNA traits we can measure.
4. **Groups?**  Small trees (at most 6 groups of 1,500+ repeats) explain only **2-5%** of the held-out difference
   (`groups_rules.txt`, `groups_by_signal.tsv`).  The groups that stand out:
   - repeats **longer in this person than in GRCh38** (by more than ~80 bp; ~1,500-1,600 repeats): the simulation
     has 1.14-1.27x the in-repeat reads and depth of the real data;
   - **GC-rich motifs with single-letter runs** (~1,300): depth in vs beside 1.12-1.32x in the simulation;
   - **long motifs (>34 bp) in short, GC-rich repeats** (~2,000): in-repeat reads 0.8x in the simulation.

   Inside every group the spread stays almost as large as overall (variance 0.07-0.27).  So repeats do **not**
   fall into a few clean categories: the difference is mostly repeat by repeat.
5. **Correction test** (signal level; learned on one half of the chromosomes, scored on the other (even) half;
   vntrlen improvement over guessing; `score_corrected.tsv`):

   | Variant | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
   |---|---|---|---|---|---|---|---|
   | real reads | 0.31 | 0.27 | 0.31 | 0.37 | 0.43 | 0.70 | 0.57 |
   | simulated (attempt 4) | -0.44 | 0.03 | 0.13 | 0.18 | 0.08 | 0.12 | 0.11 |
   | bug factor removed (exact, nothing learned) | -0.44 | 0.04 | 0.13 | 0.18 | 0.08 | 0.12 | 0.12 |
   | learned from traits | -0.81 | 0.01 | 0.01 | 0.07 | -0.06 | 0.06 | 0.03 |
   | learned from traits + bug | -0.37 | 0.03 | 0.08 | 0.10 | -0.04 | 0.07 | 0.05 |
   | + usual real pattern | -0.03 | 0.10 | 0.08 | 0.10 | -0.02 | 0.03 | 0.04 |
   | real depth and in-repeat signals put in (upper limit) | 0.17 | 0.17 | 0.24 | 0.30 | 0.37 | 0.68 | 0.53 |

   **No correction helps.**  The reason is shown by a tolerance test: take the *real* signals and add a random
   per-repeat error to the depth and in-repeat signals (`tolerance.py`):

   | Per-repeat error (typical size) | 3% | 5% | 10% | 20% | 30% |
   |---|---|---|---|---|---|
   | vntrlen, all repeats (real = 0.57) | 0.54 | 0.50 | 0.43 | 0.13 | -0.18 |

   vntrlen can bear only about 5% error per repeat.  After the best correction, the leftover real-vs-simulated
   error is still about 20% per repeat (and the learned correction pulls values toward the average, which removes
   part of the length signal itself).  So a per-repeat correction would have to be about four times more exact
   than anything the traits give.

6. **Would fixing the bug and simulating again help?  A free natural experiment.**  The bug means each repeat sits
   in one of five "zones" of NEAT's chunks (both genome copies counted).  Scoring vntrlen by zone
   (`zone_check.py`, `zone_score.tsv`; improvement over guessing, all spread groups):

   | Zone (Mb into NEAT's chunk) | What NEAT did there | Repeats | real | simulated |
   |---|---|---|---|---|
   | under 1.5 | GC curve applied almost exactly | ~4,000 | 0.59 | 0.19 |
   | 1.5-3 | GC curve applied almost exactly | ~3,700 | 0.61 | 0.16 |
   | 3-5.8 | GC curve, small rounding | ~7,400 | 0.57 | 0.17 |
   | 5.8-14 | GC curve badly rounded (x0.5 or x1) | ~24,800 | 0.53 | -0.03 |
   | over 14 | no GC curve at all (all weights equal) | ~16,600 | 0.55 | 0.32 |

   So where NEAT worked as intended the simulation scores about 0.17-0.19, not 0.55: fixing the bug alone would
   lift the overall score from 0.11 to roughly 0.2, not to the bar.  Surprisingly, the stretches where NEAT put
   reads **evenly** (no GC curve) score best (0.32).  The learned GC curve does not make the reads more real at
   repeats; it may make them less real.

**Results, part 2 (real platforms, same person; 2026-12-30):**

*In one line:* the platforms differ from the standard data in the same way the simulation does (repeat by repeat),
but the differences of the very different platforms are much more tied to GC; a per-repeat correction learned on
one person helps another person only a little.

1. **Size of the differences** (depth in vs beside the repeat, the signal vntrlen leans on; `platform_summary.tsv`):

   | Pair (same person) | Spread | Share that is chance | DNA traits explain |
   |---|---|---|---|
   | NovaSeq PCR-plus vs PCR-free (A1, C1) | 0.07 | 68-71% | 7-10% |
   | HiSeq X PCR-free vs NovaSeq PCR-free (A2, C2) | 0.07 | 67-70% | 4-5% |
   | HiSeq X PCR-plus (A3, C3) | 0.09-0.10 | 45-54% | 24-34% |
   | Element (E) | 0.17 | 29% | 36% |
   | MGI (F) | 0.40 | 13% | 14% |
   | Ultima (D) | 0.25 | 20% | 51% |
   | HiSeq 2500 (G, HG00514) | 0.13 | 26% | 40% |
   | *simulation (attempt 4)* | 0.11 | 40% | 18% (37% with the bug) |
   | *two different people, same NovaSeq data (C0 vs A0)* | 0.08 | 59% | 1% |

   For the close platforms (NovaSeq PCR-plus, HiSeq X) most of the difference is chance.  For the far ones
   (HiSeq 2500, Element, Ultima) DNA traits explain a third to a half, mainly GC: e.g. HiSeq 2500 has 0.59x the
   standard depth in repeats above 70% GC and 1.5x at 30-40% GC.
2. **Groups.**  The phase 1b simulation groups are not the platform groups: their typical ratios correlate with
   the simulation's in about half the pairs and are opposite in the rest (`platform_groups.tsv`).  The one group
   that matters on several platforms is **GC-rich motifs with single-letter runs**: depth in vs beside 0.59x
   (Ultima), 0.68x (Element), 0.72x (HiSeq 2500), 0.85x (MGI), but 1.12x in the simulation.  The same platform
   change behaves the same way in HG002 and HG005 at the group level (e.g. A1 vs C1 group ratios agree within
   0.01-0.02), but **repeat by repeat** the two people agree only weakly (correlation 0.17-0.54;
   `platform_repeatable.tsv`): HG002's per-repeat difference explains 3-31% of HG005's.
3. **Correction test** (signal level, vntrlen score, improvement over guessing, all repeats;
   `platform_correct_scores.tsv`):

   | Dataset | uncorrected | traits learned on the other person | other person's per-repeat factor | baseline depth + in-repeat put in (limit) |
   |---|---|---|---|---|
   | A1 NovaSeq PCR-plus | 0.27 | 0.24 | 0.14 | 0.36 |
   | A2 HiSeq X PCR-free | 0.05 | **0.13** | 0.04 | 0.31 |
   | A3 HiSeq X PCR-plus | 0.13 | 0.13 | 0.02 | 0.42 |
   | C1 | 0.22 | 0.21 | 0.09 | 0.34 |
   | C2 | 0.14 | 0.14 | 0.03 | 0.31 |
   | C3 | 0.05 | **0.10** | -0.01 | 0.36 |
   | G HiSeq 2500 (learned on the other half of the chromosomes, same person) | -0.76 | **-0.45** | - | 0.31 |
   | E Element (learned from MGI on HG002: different platform) | -0.36 | -1.16 | -1.35 | 0.35 |
   | F MGI (learned from Element) | -1.01 | -0.75 | -0.76 | 0.26 |

   Trait-based corrections help a little where the difference is GC-like (HiSeq 2500: -0.76 -> -0.45; HiSeq X:
   +0.05 to +0.08) and do nothing or harm elsewhere.  Using the other person's per-repeat factor directly always
   harms (it carries that person's counting chance).  E and F have no same-platform partner, so their
   "other person" rows only show that a correction from a different platform does not carry over.
4. **Long-read genome copies for HG002 and HG005** (looked up only; nothing downloaded):
   - not in `data/Benchmark/assemblies/assemblies.tsv` (that lists only the 48 training people);
   - HPRC release 2 lists **HG002 = the Q100 v1.1 assembly** (pat 0.77 GB + mat 0.80 GB, bgzipped; complete, no
     gaps) and **HG005 = hifiasm r2 v1.0.1** (pat 0.87 GB + mat 0.90 GB);
   - the scoring truth for both is the HPRC phase 2 vamos call set (`HPRC-phase2__HG002_mat`, `HG005_mat`), which
     follows HPRC release 2, so these are very likely the matching assemblies.  Not yet checked repeat by repeat
     (the phase 1 truth check, `truth.py`: ~1 h per copy after a 3.3 GB download).
5. **Feasibility: "simulator + per-repeat correction learned per platform" to change depth, read length etc.?**
   - **As an exact tool: no.**  vntrlen needs each repeat's signals right to about 5%.  The simulator is off by
     about 20-35% per repeat even after correction, and real platform-to-platform differences are only partly
     predictable (repeat by repeat, two people on the same platform agree weakly).  A correction learned per
     platform would need many people per platform to pin down each repeat's factor, which we do not have.
   - **What can work:**
     - change variables on **real** reads (option A: thin for depth, cut for read length, select pairs for fragment
       length); these keep each repeat's real behaviour exactly;
     - use group-level, GC-type corrections to describe the *direction* of a platform's effect (e.g. HiSeq 2500
       loses GC-rich repeats), not to reproduce the score.
   - **How to check any simulator claim:** learn on one person per platform and test on the other (HG002 <-> HG005,
     done here for A1-A3/C1-C3); and thin deep real data (G at 73x, E at 78x, F at 100x) to compare with the
     simulated depth change.
6. **If you still want one more simulation** (cheapest informative one): HG00514 again with NEAT's running sum
   fixed (64-bit), two arms: (i) the learned GC curve, (ii) no GC curve.  The zone check predicts about 0.2 for
   (i) and about 0.3 for (ii), against real 0.55, so it should not pass the bar, but it would show whether the
   GC curve itself is the problem.  Cost: NEAT 1-2 h per genome copy, BWA ~4-5 h, vntrlen 10 min: about 7 h
   per arm, ~14 h for both (or ~9 h side by side with 16 threads each), plus ~90 GB disk while running.
   Alternatively HG002 with the gap-free Q100 assembly (3.3 GB download + truth check ~2 h + ~7 h), which also
   gives a person with six real platforms to compare against.

### Phase 3: real reads, one variable at a time, deep data where it helps (started 2026-12-31)

**Your request (2026-12-31):** start the real-read tests again (sections 4-9, in order, read length first); use
very deep samples where that helps; change as few things as possible in each test, so we see exactly what gives
vntrlen a hard time.

**Why deep data help.**  Most changes we can make to real reads remove reads (keep only short fragments, only
some GC levels, cut reads shorter).  From standard 30x data that also lowers depth, and depth by itself changes
vntrlen's accuracy.  From 50-80x data we can make the change and still be at about 25-30x, and compare with the
untouched data thinned to exactly the same depth.  Then only the one variable differs.

**Rules for every test (smallest change):**

1. One **base** and one **changed** copy that differ in one variable only.  Both go through exactly the same
   steps: same region reads, same re-alignment if either needs it, same thinning rule, same vntrlen settings
   (default: depth check and mismatch warning on).
2. **Same depth**: base and changed copy are matched in depth (bases sequenced per position).
3. **Nested thinning**: reads are thinned by a hash of the read name (vntrlen's own rule).  With the same seed, a
   smaller share is always a subset of a larger share, so a changed copy that needs more read pairs to reach the
   same depth contains every base read pair plus some extra ones.
4. **Controls**, for every person:
   - *no-change control*: the base put through the same processing (e.g. re-aligned uncut);
   - *chance control*: the base thinned with a different seed (same depth, a different random half of the reads),
     which shows how much the calls move from read sampling alone.
5. **Scored** as the paper: per spread group (0, 1-24, 25-99, 100-299, 300-999, >=1000 bp), estimates rounded to
   whole units and floored at 0, improvement = 1 - error / error of guessing the long-read panel average; truth =
   the person's long-read (vamos) lengths.  Also: % of repeats with the same whole-unit call as the base; how each
   vntrlen signal moved (depth in the repeat, depth beside it, reads inside it, pairs crossing it); whether the
   mismatch warning fires.  Main numbers on autosomes; autosomes + chrX as a second view.  **chrY is never
   scored in phase 3**: vntrlen's chrY step changed at commit 8b2ffaa (2026-12-31 02:08; 30 chrY repeats no longer
   halved or removed) while the first phase 3 runs were going, so some copies were run before and some after it.
   Autosomes and chrX are the same before and after.
6. Each variable's exact test list is written in its section under "Phase 3 run (2026-12-31)" before it starts.

**Deep public data (looked up 2026-12-31).**  Only the reads vntrlen reads are downloaded (repeats +/- 11 kb and
the depth windows, about 30% of the genome, plus mates), by range requests; the whole file is never stored.

| id | Person | What | Whole file | Region download (estimate) | Use |
|---|---|---|---|---|---|
| N2 | HG002 | NovaSeq 6000 PCR-free 2x151, **50x** (Google; same lab and library type as A0) | 75 GB BAM | ~15-25 GB | base for read length, fragment length, GC, duplicates (sections 4-7) |
| N5 | HG005 | the same, 50x (same lab as C0) | 63 GB BAM | ~15-20 GB | second person for the same tests |
| P2, P5 | HG002, HG005 | NovaSeq 6000 PCR-plus 2x151, 50x (same lab as A1/C1) | 88 / 86 GB | ~25 GB each | PCR (section 6), at constant depth |
| W2 | HG002 | HiSeq 2500 PCR-free **2x250**, ~45x, 350 bp insert (NIST; novoalign) | 122 GB BAM | ~35-40 GB | longer reads than 150: cut 250 -> 150 (section 4, extra arm) |
| ES2, EL2 | HG002 | Element AVITI, **standard insert 80x** and **long insert 34x** (GIAB 2024; same lab, machine, person) | 122 / 70 GB | ~35 / ~20 GB | fragment length as a natural experiment (section 5) |
| ES5, EL5 | HG005 | the same for HG005 (78x / 35x) | 119 / 69 GB | ~35 / ~20 GB | second person |
| - | HG002 | HiSeq 2500 PCR-free 2x148, **300x**, 12 libraries (NIST; novoalign) | 560 GB | ~170 GB | not now: very deep but another machine and aligner; possible later for library-to-library differences |
| - | HG005 | HiSeq 2500 PCR-free 2x250, 300x (NIST) | 623 GB | ~190 GB | not now (same reason) |

No deep NovaSeq PCR-free HG002 run above 50x was found in the public Google and GIAB folders (Google's NovaSeq
sets stop at 50x; the 300x GIAB runs are HiSeq 2500 from 2014-15).  50x is enough for the rules above: thinned
to ~25x it should behave like standard data.  Disk: /data had 1.6 TB free on 2026-12-31; phase 3 is expected to
need well under 300 GB at any time (region copies only), keeping the 500 GB margin.

Scripts: `src/vntrlen/validation/variables/phase3.py` (fetch, re-align, vntrlen) and `score_phase3.py` (scoring).
Large files: `src/vntrlen/validation/work/variables/phase3/` (region reads) and
`src/vntrlen/validation/work/variables/<variable>/phase3/` (vntrlen results).  Isolated model store
`work/variables/phase3/home`.

### Phase 2 outline (each variable set in the simulator; details written here before each starts)

| Variable | Simulated levels (draft) |
|---|---|
| Depth | 5, 10, 15, 20x (also the phase 1 check) |
| Read length | 75, 100, 126, 150, 250 at full depth (no depth loss, unlike cut real reads) |
| Fragment length | middle value 280, 320, 370, ~430 (standard), 520; maybe 167 (cell-free DNA) |
| PCR | duplicate share 5/15/30% (marked and unmarked); flatter GC curve; motif copies gained or lost inside repeats (needs a small custom edit step) |
| GC bias | tilted GC curves (ratio 1.05, 0.85, 0.65, 0.5) and the measured curves of E, F, G, A1 |
| Machine/chemistry | error models learned from each real platform dataset (A0-G); Ultima-like extra/missing bases in runs of one letter, variable read length, single-end |
| Rebuilds | simulate each real platform by combining all its learned traits, then compare with the real data in phase 3 |

Sections 4-9 below are the **real-read versions** of these tests and are kept for phase 3.  Phase 3 also adds the
deep public datasets of decision 7.

## 1. Why, in one paragraph

vntrlen does well on data made like its training data and worse on other labs' and machines' data. The
data from other labs changes many things at once (lab, machine, library, read length, fragment length,
GC coverage), so we cannot yet say which change does the damage. Example: test person HG00514 scores
**0.54** on their usual 1000 Genomes data and **−0.79** on their HiSeq 2500 data. It is the same person,
so the drop is all from how the data were made. The plan is to change one variable at a time, starting
from our own standard reads, the way the depth test did. That tells us what hurts, how much, and what to
fix. Then we fix the worst ones.

## 2. The template: what the depth test did

| Step | Depth test |
|---|---|
| Start from | The 52 test people's own 1000 Genomes CRAMs (the training conditions). |
| Change | Kept a random share of read pairs (chosen by a hash of the read name), for 20x, 15x, 10x and 5x. |
| Kept fixed | Everything else: same person, reads, alignment, read length, fragments and GC. |
| Check the change worked | Measured depth of each copy against the target. |
| Run | vntrlen, danbing-tk (a fixed random 20 of the 52), GangSTR. |
| Score | Paper metrics per bp spread group (improvement over guessing, mean bp error, repeat_r), share of repeats called, 90% interval coverage. |
| Fix | Depth-aware check (shipped), then training copies (idea 3, waiting for decision). |

Every variable below follows the same steps, with three extra rules:

1. **A no-change control.** Several changes need the reads aligned again. Each such copy gets a twin
   that is aligned again *without* the change. Any difference between the twins is then from the change,
   not from re-aligning. (Our re-align test showed re-aligning alone changes little: 0.56 vs 0.55.)
2. **A same-depth control.** Changes that drop reads (fragment length, GC) also lower depth. Each such
   copy gets a twin thinned to the same depth without the change. Then we are not measuring depth again.
3. **Check the change worked.** vntrlen already measures read length, fragment length (insert median),
   GC coverage ratio and depth for every sample (`run_info.json`). Each copy must hit its target before
   it is scored.

Things common to all sections:

- **People.** Every level is first run on 20 test people (danbing-tk's fixed 20, so all three tools use the same people).
  The final chosen levels are then run on all 52.
- **Reads used.** Only the regions vntrlen reads: catalogue repeats ± padding, mates, and the depth-sampling
  windows (as the platform test). This keeps each copy small.
- **Re-aligning.** The same aligner and reference as the training data: BWA-MEM, GRCh38 full analysis set
  with ALT handling, then duplicates marked. This is vntrlen's own `--realign` step.
- **Nothing is overwritten.** All new work goes in a new folder, `src/vntrlen/validation/work/variables/<variable>/`,
  with scripts in `src/vntrlen/validation/variables/`. New tables are kept apart from the current ones.
- **Two extra outputs per copy:**
  - Does the mismatch warning (`sample_unlike_training`) fire? It should fire when accuracy drops a lot.
  - Results split by the repeat's own GC content as well as by spread group.

## 3. What we have to work with

| Base reads | Person | Use |
|---|---|---|
| 52 test people, 1000 Genomes NovaSeq PCR-free 2x150 | 52 people | One-variable tests (most sections) |
| A0: HG002 NovaSeq PCR-free (Google lab) | HG002 | Base to rebuild A1–A3 (same lab), F (MGI), D (Ultima) |
| C0: HG005 NovaSeq PCR-free (Google lab) | HG005 | Base to rebuild C1–C3 (same lab), E (Element) |
| HG00514 1000 Genomes data (a test person) | HG00514 | Base to rebuild G (HiSeq 2500) |
| The 12 real other-platform datasets | as above | The targets that rebuilt copies are compared with |

Every real platform dataset therefore has a base dataset **from the same person**. That makes it possible
to rebuild each platform from its parts and see how much of the real drop the parts explain (section 9).

---

## 4. Read length

**What users have:**

- 150 bases is the most common (training).
- 100 bases: older HiSeq 2000/2500 runs and BGISEQ-500.
- 125/126 bases: HiSeq 2500 (our G).
- 75 bases: some older and NextSeq runs.
- 250 bases: some runs; we cannot make reads longer.

**How we copy it:**

- Cut each read from its 3' end (the end where errors build up) to 126, 100 and 75 bases. Then re-align.
- Pairs and fragments stay the same. Only the read length changes.

**The catch, and the fix.** Shorter reads with the same number of pairs means fewer bases, so depth in
bp drops: 100-base reads give 2/3 of the depth. Real 100-base data at "30x" would have more pairs. So we
compare two ways:

- **(a) Same pairs:** cut reads only. This shows the combined effect.
- **(b) Same depth:** compare the 100-base copy with the 150-base twin thinned to the same depth in bp.
  This isolates read length. Our 30x 100-base copy is about 20x, so it is compared with the 150-base 20x copy.

**Levels:**

| Read length | Arms |
|---|---|
| 150 | no-change control (re-aligned) |
| 126 | (a), (b) |
| 100 | (a), (b) |
| 75 | (a), (b) |

**Expected effect:**

- Fewer reads fit inside a repeat, so "in-repeat" reads become rarer.
- The gap between the two reads of a pair grows.
- vntrlen's models were trained only at 150, so read-length-dependent signals may mislead it.

**Limits:**

- Cannot test reads longer than 150.
- A read that, once cut, would now map into a repeat region from elsewhere is missed. This is rare, and
  cut reads more often map *less* well, not more.

**Effort:** small–medium (cut, re-align region reads, genotype). About 1 day for 20 people × 3 levels × 2 arms.

**Decisions:**
- [ ] Levels 126 / 100 / 75? (add or drop any)
- [ ] Both arms (same pairs, same depth)?

### Phase 3 run (2026-12-31)

**Change:** read length only.  Each read is cut from its 3' end; then all reads are aligned again the vntrlen way
(BWA-MEM, ALT-aware, duplicates marked).  The uncut reads are aligned again the same way (no-change control).

**Adjustment to the plan (logged):** the base is now the **deep** NovaSeq PCR-free 50x data of HG002 (N2) and
HG005 (N5) instead of 20 standard 1000 Genomes people.  Reason: with 50x the cut copies can be brought to the
**same depth** as the uncut base (more read pairs for shorter reads), which the 30x data cannot do without
dropping to ~20x.  The 20-people run at standard depth is kept as an option for later (it is ~3.5 h of
alignment per person).  The original arms (a) and (b) are kept as extra rows.

**Depth:** base = uncut reads, 49% of read pairs kept (about 25x).  Share of pairs kept for each length so that the
bases sequenced are the same (reads are 151 long): 151 -> 0.49, 126 -> 0.587, 100 -> 0.740, 75 -> 0.987.
Nested thinning (seed 1): every cut copy contains all the base's read pairs plus extra ones.

**Copies per person (N2 = HG002, N5 = HG005; 12 vntrlen runs each):**

| Tag | Reads | Pairs kept | What it tests |
|---|---|---|---|
| `orig_f49` | original alignment (Google's BWA), uncut | 0.49 | no-change control for re-aligning (vs base) |
| `rl150_f49` | **base**: re-aligned, uncut | 0.49 | - |
| `rl150_f49_s2` | re-aligned, uncut, *seed 2* | 0.49 | chance control: same depth, other reads |
| `rl126_eq`, `rl100_eq`, `rl75_eq` | cut to 126 / 100 / 75 | 0.587 / 0.740 / 0.987 | **main test**: read length at the same depth |
| `rl126_f49`, `rl100_f49`, `rl75_f49` | cut | 0.49 | arm (a): exactly the same fragments, so depth falls with read length |
| `rl150_f41`, `rl150_f32`, `rl150_f24` | uncut | 0.49 x L/151 | arm (b) twins of arm (a): same lower depth, full-length reads |

What else unavoidably changes in the main test: shorter reads at the same depth means **more fragments** (each
fragment contributes fewer bases), and the **unread middle of each fragment grows** (fragment 380 bp: 78 bp unread
at 151, 230 bp at 75).  Mapping quality also changes (shorter reads are placed less surely).  These are part of
what "shorter reads" means on a real machine, so they are not removed; the signal comparison shows which of them
moves vntrlen.

**Extra arm, longer reads (250 -> 150), W2 = HG002 HiSeq 2500 PCR-free 2x250:** the same reads uncut (250) and cut to
150, both re-aligned, at the same depth (250 -> 0.55 of pairs, 150 -> 0.917).  This asks whether reads longer than
training (150) are a problem.  Base and change are on the same (older) machine, so only read length differs
between them.  Controls: original alignment (novoalign) at 0.55; seed-2 copy of the 250 base.  Runs after N2/N5.

**Cost:** fetch ~15 min per person; alignment ~2.5-3.5 h per length per person at 12 threads (4 lengths x 2 people
~ 20-25 h); vntrlen ~10-20 min per run (24 runs + 5 for W2).  Disk ~100 GB at most.

**People and truth:** HG002 and HG005 (never in training), truth = HPRC phase 2 vamos calls (as in the platform test).

#### Phase 3 results (2026-12-31; HG002 and HG005; 250 -> 150 arm added 2027-01-01)

*In one line:* **shorter reads hurt a lot, even at the same depth: 126 bases takes vntrlen from ~0.33 to ~0.04, 100
bases to about -0.6, 75 bases to about -1.5.  vntrlen calls repeats too long, because more of the shorter reads fit
inside a repeat and more pairs cross it, and its models read both as "longer repeat".**

Improvement over guessing, all repeats, autosomes (HG002 / HG005):

| Copy | Depth | All repeats | 100-299 bp | 300-999 bp | >=1000 bp | Same whole-unit call as base | Calls move (units) |
|---|---|---|---|---|---|---|---|
| base: 151 bases, re-aligned | 25.3x / 21.5x | 0.36 / 0.31 | -0.02 / 0.01 | 0.25 / 0.19 | 0.53 / 0.46 | - | - |
| no-change control: original alignment | same | 0.36 / 0.31 | -0.02 / 0.01 | 0.25 / 0.19 | 0.52 / 0.45 | 93% / 93% | -0.02 / -0.04 |
| chance control: other reads (seed 2) | same | 0.36 / 0.31 | 0.01 / 0.00 | 0.27 / 0.20 | 0.53 / 0.46 | 78% / 79% | 0.00 / +0.01 |
| **126 bases, same depth** | same | **0.05 / 0.03** | -0.37 / -0.34 | -0.16 / -0.21 | 0.26 / 0.23 | 75% / 77% | +0.18 / +0.24 |
| **100 bases, same depth** | same | **-0.61 / -0.58** | -1.15 / -1.12 | -0.89 / -1.02 | -0.39 / -0.32 | 69% / 71% | +0.58 / +0.58 |
| **75 bases, same depth** | same | **-1.48 / -1.50** | -2.26 / -2.30 | -1.90 / -2.01 | -1.25 / -1.26 | 66% / 69% | +1.47 / +1.40 |
| 126 / 100 / 75, same fragments (depth falls) | 21 / 17 / 13x (HG002) | 0.05 / -0.52 / -1.34 (HG002); 0.00 / -0.55 / -1.31 (HG005) | | | | | |
| 151 bases thinned to those depths | 21 / 17 / 13x | 0.34 / 0.32 / 0.27 (HG002); 0.26 / 0.26 / 0.26 (HG005) | | | | | |

- **The controls are clean.**  Re-aligning alone changes nothing (0.36 / 0.31; 93% same calls); reading a different
  random set of reads at the same depth changes 22% of whole-unit calls but not the score or the average call.
- **It is read length, not depth.**  Same depth and same fragments give the same loss; 151-base reads thinned to the
  lower depths lose only 0.02-0.09.
- **The two people agree within 0.03 at every level**, so this is a property of vntrlen, not of one person.
- **Which signal moved** (relative to depth, same-depth copies; HG002 and HG005 agree within 0.01-0.03):

  | Signal (x vs base) | 126 | 100 | 75 |
  |---|---|---|---|
  | reads fully inside the repeat, repeats >= 300 bp | 1.24 | 1.62-1.63 | 2.23-2.27 |
  | reads fully inside the repeat, repeats 100-299 bp | 1.35 | 1.92-1.99 | 2.85-2.93 |
  | pairs crossing the repeat, repeats < 300 bp | 1.17-1.18 | 1.44-1.48 | 1.91-1.95 |
  | depth in the repeat | 1.00 | 0.97-1.02 | 0.90-1.05 |
  | depth beside the repeat | 1.00 | 0.99-1.00 | 0.99-1.00 |
  | share of reads placed with MAPQ 0, repeats >= 1000 bp | 1.06 | 1.17-1.19 | 1.42-1.44 |

  Both moved signals are counts of reads or pairs.  At the same depth, shorter reads mean more reads and more
  fragments per position (x151/L), and a shorter read fits inside a repeat more easily.  vntrlen's models learned,
  at 150 bases, that "more reads inside / more pairs across, relative to depth" means "longer repeat".
- **Warnings:** vntrlen's flag `read_length_untested` fires on every cut copy, so users are told.  The mismatch
  warning fires on every copy including the base (Google-lab data; see the progress log), so it cannot tell them apart.
- **What else changed unavoidably:** more fragments at the same depth (x151/L), a larger unread middle of each
  fragment, and less sure placement of reads in long repeats (MAPQ-0 share x1.4 at 75).  The signal table shows
  the read counts, not the placement, carry the effect (depth in the repeat hardly moves).
- **What this points to (section 10):** make the count signals relative to read length (e.g. count bases inside the
  repeat rather than reads, or scale by fragments per position), or train on cut copies (idea 3).  Both are
  cheap to test now that the cut copies exist (`work/variables/phase3/reads/<N2|N5>/rl*.cram`, kept).

**250 -> 150 arm (W2, HG002 HiSeq 2500 PCR-free 2x250, ~38x, 2027-01-01):**

*In one line:* **reads longer than training also hurt; cutting the same reads back to 150 bases at the same depth
gives back about a fifth of the loss (-0.81 -> -0.61), almost all of it in repeats under 300 bp.**

| Copy (same depth, ~38x) | all | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 |
|---|---|---|---|---|---|---|---|
| 250 bases, re-aligned by vntrlen's BWA (base) | -0.81 | -0.51 | -0.28 | -0.46 | -0.61 | -0.86 | -0.90 |
| chance control (seed 2) | -0.80 | -0.58 | -0.28 | -0.44 | -0.60 | -0.86 | -0.90 |
| **cut to 150 bases** | **-0.61** | -0.13 | 0.07 | 0.05 | -0.03 | -0.42 | -0.91 |
| 250 bases, the lab's own novoalign alignment | -0.92 | -0.70 | -0.43 | -0.60 | -0.72 | -1.05 | -0.99 |

- Same whole-unit call as the base: cut 74%, chance control 82%, novoalign 83%.
- Signals when cut (cut / base): reads inside x1.31 (x4.9 in 100-299 bp, x2.1 in 300-999 bp repeats); pairs
  crossing x1.48 in repeats under 300 bp; depth x1.04.  The same count signals as section 4 move, in the same
  direction.  But here calls move **down** (-0.23 units), not up: at 250 bases the models are outside what they
  learned, so the 250-base calls were not "right but shifted"; cutting brings them back into the trained range.
- Even cut to 150, this dataset stays below guessing (-0.61): the rest is HiSeq 2500 itself (GC-rich ratio 0.92,
  wrong bases at the read end 9.9 per 1,000, section 8) and long repeats (>= 1000 bp stay at -0.9).  This matches the
  platform result for G (HiSeq 2500 2x126).
- Aligner check: the lab's novoalign alignment scores worse than vntrlen's own BWA on the same reads (-0.92 vs
  -0.81), so re-aligning with `--realign` helps a little here.
- Flags: `read_length_untested:250bp` fires on the 250-base copies, not on the cut copy; all copies carry
  `instrument_untested`, `gc_coverage_untested` and the mismatch warning.
- **Verdict:** vntrlen works best at the read length it was trained on; both shorter (section 4) and longer reads
  hurt, and cutting long reads to 150 before running vntrlen is a cheap fix worth offering.

Files: calls and signals `work/variables/read_length/phase3/vntrlen/`; tables
`src/VNTR_Benchmark/figures/variables_read_length_phase3_{by_group,agreement,signals,checks}.tsv`.

---

## 5. Fragment length (insert size)

**What users have:**

- Training: middle value 395–463 bp.
- Most other labs: 300–380 (PCR libraries and HiSeq X here: about 300–320).
- Some: longer (G: 570).
- Cell-free DNA: about 167.

**How we copy it:**

- Keep each read pair with a probability set by its fragment length, so the kept pairs have the target
  middle value. Pairs are chosen by a hash of the read name, as for depth.
- No re-aligning needed: the reads themselves do not change.

**The catch, and the fix (important).**

- The fragment length a file reports for a pair is measured on the reference. When a pair crosses a
  repeat that is longer in this person than in the reference, the reported length is *shorter* than the
  real fragment, by the extra repeat length.
- So choosing pairs by the reported length would keep too many pairs over long repeats. That would change
  the very signal vntrlen uses to measure length, making repeats look longer than they are.
- The idea-3 "short-fragment" training copies were chosen this way, so they have this small bias. They
  were training copies, not test results.
- **Fix:** for pairs that cross a catalogue repeat, correct the reported length by the person's own
  long-read repeat length before choosing. The long-read data give both copies; we use their average.
- **Check:** after correction, fragments that cross repeats should have the same length spread as
  fragments elsewhere.

**Levels (target middle value):**

| Target | Matches |
|---|---|
| ~430 | no-change control (same-depth twin) |
| 370 | modest |
| 320 | PCR / HiSeq X here |
| 280 | short library |
| 520 | long, near G (only the upper part kept, so depth falls a lot) |

**Same-depth control:**

- Shortening by choosing pairs keeps about 30–60% of pairs, so depth falls to roughly 10–18x.
- Every level is compared with the plain-thinned twin at the same depth.

**Limits:**

- We can only *choose* from the fragments that exist. That gives a shifted, narrower spread, not a real
  short library's shape.
- 167 bp (cell-free DNA) is out of reach: too few such pairs in these libraries.

**Effort:** small (no re-aligning). About half a day.

**Decisions:**
- [ ] Use the repeat-corrected fragment length for choosing (recommended)?
- [ ] Levels 370 / 320 / 280 / 520?
- [ ] Re-make the idea-3 short-fragment training copies with the corrected method before any adoption?

### Phase 3 run (2026-12-31)

**Change:** fragment length only.  No re-aligning: the reads and their alignment are untouched; only which read
pairs are kept differs.

**Part A, choose pairs (N2 = HG002 50x, N5 = HG005 50x).**  Each pair's fragment length is |TLEN|, corrected for
catalogue repeats lying fully inside the fragment by the person's long-read allele length (the plan's fix).  A
pair is kept when its hash number u (vntrlen's own thinning hash, seed 1) is below a weight w(length).  w is a
smooth exponential tilt, w = exp(-k (length - L0)) capped at 1, the gentlest change that moves the middle value to
the target.  Pairs without a usable fragment (mate unmapped, other chromosome, |TLEN| > 2000) are kept at the plain
share s.  Script `variables/pairsel.py` (+ `phase3_fragment.py`).

- **Same-depth twin** for every level: plain thinning to the same share s of pairs (`flat<s>`), made by the same
  tool, so base and changed copy go through identical steps.  Because both use the same u, where w >= s the changed
  copy has every twin pair.
- **Chance control:** the twin of the lowest share again with seed 2.
- **Levels (target middle fragment length) and the share of pairs kept** (from a 2% sample; HG005 shown, HG002 is
  measured the same way):

  | Target | 340 | 320 | 280 | 450 | 520 |
  |---|---|---|---|---|---|
  | HG005 share kept | 0.77 | 0.61 | 0.35 | 0.32 | 0.18 |
  | depth, about | 40x | 32x | 18x | 17x | 9x |

  Source middle values: HG005 366 bp (10-90%: 220-637).
- **Adjustments to the plan (logged):** 370 is replaced by **340** (the deep data are already at ~366-379, so 370
  would change nothing); **450** added (the middle of the training data, 395-463: "longer, like training").
  520 keeps only ~18% of pairs (about 9x), so its comparison is at low depth; it is kept but read with care.

**Part B, a natural experiment (Element AVITI, HG002 and HG005): standard insert (80x / 78x) vs long insert
(34x / 35x)**, same lab, machine and person, both thinned to the same depth (~30x).  This changes the library's
fragment length for real (not by choosing pairs), but the two libraries may also differ in other small ways.
Needs four whole-file downloads (122 + 70 + 119 + 69 GB, one at a time, deleted after the region reads are taken
out).  Runs after part A.

**Scoring:** as section 0 "Phase 3"; each level vs its own same-depth twin.  Signals: pairs crossing the repeat and
their length spread are expected to move most.

**Cost:** pair selection ~10-15 min per copy (10 copies per person), vntrlen ~10-20 min per copy; no alignment.

#### Phase 3 results, part A (2026-12-31; HG002 and HG005)

*In one line:* **any move of the fragment length away from the sample's own hurts, in both directions**: shorter
fragments make repeats look longer, longer fragments make them look shorter; the signal that moves is the number of
pairs crossing the repeat.

Improvement over guessing, all repeats, autosomes (each level vs its own same-depth twin; depth in brackets):

| Middle fragment | HG002 changed | HG002 twin | HG005 changed | HG005 twin | Calls move (units, HG002 / HG005) | Pairs crossing the repeat (x, all repeats) |
|---|---|---|---|---|---|---|
| own (380 / 366) | - | - | - | - | - | - |
| 340 | 0.26 | 0.39 (36x) | 0.30 | 0.37 (34x) | +0.47 / +0.31 | 0.85 / 0.91 |
| 320 | 0.10 | 0.37 (29x) | 0.14 | 0.35 (27x) | +0.66 / +0.50 | 0.77 / 0.82 |
| 280 | -0.36 | 0.32 (17x) | -0.31 | 0.27 (16x) | +1.62 / +1.42 | 0.62 / 0.67 |
| 450 | 0.21 | 0.34 (21x) | 0.09 | 0.26 (14x) | -0.44 / -0.54 | 1.22 / 1.27 |
| 520 | 0.07 | 0.28 (11x) | -0.08 | 0.18 (8x) | -0.65 / -0.76 | 1.40 / 1.45 |
| chance control (twin, seed 2) | 0.29 | 0.28 | 0.16 | 0.18 | +0.02 / +0.03 | 1.00 |

- The chance control moves nothing (calls +0.02 units; signals x1.00), so the shifts are real.
- By spread group the damage is largest in the 100-999 bp groups and in >=1000 bp (e.g. HG002 at 280 bp:
  >=1000 bp 0.50 -> -0.48).  Pairs crossing change most in repeats under 300 bp (x0.50 at 280, x1.5 at 520); depth
  in and beside the repeat and the in-repeat reads do not change (x0.98-1.02).
- vntrlen's own flag `fragment_size_untested` fires at 340, 320, 280 and 520 bp, but not at 450 bp (inside the
  trained range), which still loses 0.13-0.17.  **vntrlen reads any change in how many pairs cross a repeat as a
  change in the repeat's length.**
- Surprise: 450 bp (inside the training range, 395-463) also hurts.  This says the damage comes from the change
  relative to what the person's other repeats look like, not from leaving the training range; worth a look in
  section 10 (e.g. scaling the crossing-pair signals by the sample's own fragment length).

#### Phase 3 results, part B (2027-01-01; Element standard vs long insert, HG002 and HG005)

*In one line:* **the real long-insert library (middle fragment ~1,100-1,200 bp) breaks vntrlen: the score falls from
-0.33 / -0.36 to -1.17 / -1.14, and calls drop by ~1.1 units.**  This fits part A's rule (longer fragments -> repeats
look shorter), just much bigger.

| Copy (~30x, same depth) | HG002 all | 100-299 | 300-999 | >=1000 | HG005 all | 100-299 | 300-999 | >=1000 |
|---|---|---|---|---|---|---|---|---|
| standard insert (`ES.eq`; 379 / 359 bp) | -0.33 | -0.19 | -0.28 | -0.42 | -0.36 | -0.22 | -0.36 | -0.41 |
| chance control (seed 2) | -0.32 | -0.18 | -0.29 | -0.41 | -0.36 | -0.20 | -0.38 | -0.42 |
| **long insert** (`EL.eq`; 1,196 / 1,058 bp) | **-1.17** | -2.68 | -1.38 | -0.73 | **-1.14** | -2.83 | -1.39 | -0.69 |
| long insert, all of it (34x / 36x) | -1.15 | | | | -1.11 | | | |

- Same whole-unit call as standard insert: 63% / 64% (chance control 82%).  Mean call shift -1.13 / -1.18 units.
- **Which signal moved:** pairs crossing the repeat x5.6 / x5.2 overall (x26-32 in 300-999 bp repeats, which
  standard fragments rarely cross); depth in the repeat x1.07-1.09; depth beside x1.02; reads inside x1.0-1.13.
  So, as in part A, vntrlen reads "more pairs cross" as "the repeat is shorter".
- **Even the standard Element copy scores below guessing (-0.33 / -0.36)**, as the platform test found for E.
  Both Element files are aligned to a GRCh38 without ALT contigs (vntrlen flags `reference_version_untested`)
  and have a low GC-rich coverage ratio (0.89 / 0.80), so this part only compares the two Element libraries with
  each other.
- **What else changed (unavoidable):** the long-insert runs have 3-4.5x more wrong bases (EL 4.1 / 2.9 vs ES 0.9 /
  1.0 per 1,000; section 8 step 1) and a higher GC-rich ratio (1.14 / 1.03 vs 0.89 / 0.80).  Section 7 says GC
  closer to the base helps, not hurts, and section 8 step 2 will show how much errors alone matter; the fragment
  change is by far the largest difference and matches the direction of part A.
- Flags: `fragment_size_untested` fires on both long-insert copies; the mismatch warning fires on all.
- **Verdict:** long-insert libraries are a hard failure for vntrlen today; fragment length is the single most
  damaging variable we have measured on real reads.

Tables: `src/VNTR_Benchmark/figures/variables_fragment_length_phase3_*.tsv` (sources ES2, EL2, ES5, EL5).

---

## 6. PCR

PCR is not one thing. In these data it shows up as four effects, three of which are handled elsewhere:

| PCR effect | Seen in our data (A0 → A1, C0 → C1) | Where it is tested |
|---|---|---|
| Shorter fragments | 379 → 302, 365 → 304 | Section 5 |
| Flatter GC coverage | 1.25 → 1.08, 1.24 → 1.07 | Section 7 |
| Duplicate reads | to be measured from the real files | **This section** |
| Slipped copies inside repeats (a motif copy gained or lost during copying) | not measured | **This section, part 2** |

**Part 1: duplicates.**

- vntrlen skips reads marked as duplicates. So duplicates matter only when the user did not mark them,
  or when marking misses some.
- **How we copy it:** add extra copies of a share of read pairs, chosen by a hash of the read name.
  Make two copies of each level:
  - one with duplicates marked (as most pipelines do);
  - one not marked.
- **Levels:**

  | Duplicate share | Matches |
  |---|---|
  | 0 | control |
  | 5% | PCR-free typical |
  | 15% | PCR typical |
  | 30% | high |

  Before running, measure the real duplicate rates in A0/A1/C0/C1/F and use them to set the levels.
- **Effort:** small.

**Part 2: slipped copies inside repeats (needs simulation).**

- In a fraction of reads that lie inside a repeat, add or remove one motif copy, then re-align.
- **Levels:** 0, 1%, 3% of in-repeat reads.
- Real rates for VNTRs (long motifs) are thought to be low; slippage is mostly an issue for short tandem
  repeats. So this may matter little, but it is cheap to check once the read-editing code exists
  (section 8).
- **Effort:** medium (edits read sequences).

**Part 3: rebuild PCR from its parts.**

- Apply A1's measured fragment length, GC curve and duplicate rate to A0 together. Does the score drop
  match the real A0 → A1 drop (0.40 → 0.26)?
- Same for C0 → C1 (0.36 → 0.22).
- If yes, PCR is fully explained by these parts. If not, the remainder is something we have not copied.

**Decisions:**
- [ ] Duplicate levels (after measuring the real rates)?
- [ ] Include part 2 (slippage) now, or later with section 8?
- [ ] Part 3 rebuild for A1 and C1?

### Phase 3 run (2026-12-31)

**Data:** the same lab's 50x NovaSeq runs, PCR-free (N2 = HG002, N5 = HG005) and PCR-plus (P2, P5), both aligned by
the lab the same way (BWA 0.7.17, Picard duplicate marking).  Whole files downloaded (88 / 86 GB), region reads +
mates taken out, whole files deleted.

**Part 1, the whole PCR change at the same depth:** PCR-free vs PCR-plus, each thinned to the **same measured
depth** (the PCR-free base is `orig_f49` of section 4: HG002 25.5x, HG005 21.7x; the PCR-plus share is set so its
depth matches).  Original alignments on both sides (same pipeline), so no re-aligning.  What else unavoidably
differs: a different library and sequencing run (as for A0 -> A1).  Chance control: the base with seed 2.

**Part 2, rebuild PCR from its parts, on the PCR-free reads** (pair selection, `pairsel.py`; one part at a time,
then together; every copy at the same share of pairs as one plain-thinned twin):

| Tag | What is copied from the PCR-plus run |
|---|---|
| `pcr_frag` | its fragment-length spread (repeat-corrected, measured the same way) |
| `pcr_gc` | its GC coverage curve |
| `pcr_both` | both |

Share explained = (base - rebuilt) / (base - real PCR-plus), per spread group.  If it is near 100%, PCR is fully
fragment length + GC; if not, the rest is something not copied (e.g. slipped copies inside repeats).

**Part 3, duplicates:** measure the duplicate share in N and P (region reads).  Then the PCR-plus copy with its
duplicate marks removed (`samtools view --remove-flags 0x400`), same reads, same depth otherwise: this is "a user
who did not mark duplicates".  Compared with the same copy with marks kept.

**Not done now (logged departure):** part 2 of the original plan (slipped motif copies inside repeats) needs
read editing + re-aligning; it is postponed to section 8 step 2, where the read-editing code will exist.

**Cost:** two downloads (~45 min), region extraction ~10 min each, pair selection ~18 min per copy (8 copies),
vntrlen ~15 min per run (~16 runs).

#### Phase 3 results (2027-01-01, both people)

**Bird's eye:** PCR-plus data costs vntrlen about a third of its score (0.36 -> 0.24 for HG002, 0.31 -> 0.19 for
HG005, same depth).  Almost all of that drop comes back when we only shorten the fragments of the PCR-free reads to
the PCR-plus spread.  Copying the GC curve alone does almost nothing.  But the real PCR-plus calls move **down**
(repeats look shorter) while the rebuilt calls move **up**, so the rebuild gets the size of the damage right, not its
whole cause.  The missing piece: the real PCR-plus reads have ~7% less depth inside repeats than beside them, which
the whole-genome GC curve does not copy.  Keeping duplicates (not marking them) costs a little more (about 0.03).

Score (improvement over guessing the long-read average; autosomes; 1 = perfect, 0 = no better than the guess):

| Copy | HG002 all | HG002 300-999 | HG002 >=1000 | HG005 all | HG005 300-999 | HG005 >=1000 |
|---|---|---|---|---|---|---|
| PCR-free base (`N.orig_f49`; 25.5x / 21.7x) | 0.36 | 0.25 | 0.52 | 0.31 | 0.19 | 0.45 |
| chance control (seed 2) | 0.35 | 0.26 | 0.52 | 0.32 | 0.20 | 0.47 |
| **real PCR-plus, same depth** (`P.orig_eq`) | **0.24** | 0.13 | 0.39 | **0.19** | 0.07 | 0.32 |
| real PCR-plus, same share of pairs (more depth: 31x / 30x) | 0.25 | 0.16 | 0.40 | 0.23 | 0.13 | 0.38 |
| real PCR-plus, duplicate marks removed, same share | 0.21 | 0.11 | 0.36 | 0.16 | 0.05 | 0.28 |
| rebuild twin (plain thinning, same share as below) | 0.36 | 0.24 | 0.51 | 0.31 | 0.20 | 0.46 |
| rebuild: PCR-plus fragment spread (`pcr_frag`) | 0.19 | 0.13 | 0.28 | 0.21 | 0.14 | 0.31 |
| rebuild: PCR-plus GC curve (`pcr_gc`) | 0.34 | 0.21 | 0.51 | 0.31 | 0.19 | 0.45 |
| rebuild: both (`pcr_both`) | 0.21 | 0.14 | 0.31 | 0.22 | 0.14 | 0.33 |

- Groups with spread below 300 bp barely move (all within about 0.06 of the base, except the 0 and 1-24 bp groups,
  which are unstable because their guess error is tiny; see the tables).
- **Share explained** (all repeats): HG002 (0.36 - 0.21) / (0.36 - 0.24) = ~120%; HG005 (0.31 - 0.22) / (0.31 -
  0.19) = ~80%.  By size alone, fragment length explains PCR's damage.
- **Direction does not match:** mean call shift vs base: real PCR-plus -0.19 (HG002) / -0.26 (HG005) units;
  `pcr_frag` +0.48 / +0.34; `pcr_both` +0.39 / +0.26; `pcr_gc` -0.06 / -0.07.  Same whole-unit call as base: real
  PCR-plus 71% / 75%; rebuild 79% / 80%; chance control 78% / 79%.
- **Which signal moved** (middle ratio, copy / base): pairs crossing the repeat x0.68 / x0.75 for real PCR-plus and
  x0.72 / x0.79 for `pcr_frag` (the shorter fragments, copied well).  Depth inside the repeat x0.93 / x0.94 for real
  PCR-plus but only x0.99-1.01 for `pcr_frag` and x0.985 for `pcr_gc`; reads partly in long (>= 1000 bp) repeats
  x0.87 (HG005 real).  So real PCR-plus also loses reads inside repeats, beyond what the genome-wide GC curve
  predicts; that pulls calls down and is what the rebuild misses (slipped copies, or repeat-specific PCR loss).
- **Duplicates** (flag share of region reads, `work/variables/pcr/phase3/duplicates.tsv`): PCR-free 15.0% / 15.4%,
  PCR-plus 9.1% / 9.4% (HG005 / HG002).  The PCR-free files carry more marked duplicates than the PCR-plus ones;
  these are region reads plus mates and the lab's own marks, so this is not a clean library measure.  Removing the
  marks on PCR-plus: 0.24 -> 0.21 and 0.19 -> 0.16, calls -0.11 units, depth in repeats x0.99.
- Mismatch warning: fires on every copy, base included (score 18-24, limit 1.4), so it cannot tell these apart.
  `fragment_size_untested` fires on every PCR-plus copy and on `pcr_frag` / `pcr_both` (middle fragment 301-306 bp),
  not on the base, twin or `pcr_gc`.
- **Verdict:** PCR-plus hurts long repeats (300 bp and up) by about a third of the score; shorter fragments are the
  main reason, and lost reads inside repeats are a second reason that GC copying does not capture.

Tables: `src/VNTR_Benchmark/figures/variables_pcr_phase3_{by_group,agreement,signals,checks}.tsv`.

---

## 7. GC bias

**What users have** (GC-rich coverage ratio = depth in 55–65% GC windows ÷ depth in 30–40% GC windows):

| Data | Ratio |
|---|---|
| Training | 1.05–1.34 |
| PCR / HiSeq X here | ~1.0–1.1 |
| Ultima | 0.90 |
| MGI | 0.85 |
| Element | 0.79 |
| HiSeq 2500 (G) | 0.51 |

GC bias hits GC-rich repeats hardest. It fits the 10–30% underestimates of long repeats seen on Element,
MGI and Ultima.

**How we copy it:**

- Work out each fragment's GC share from the reference sequence it spans. (For pairs crossing a repeat,
  the repeat's own motif GC is used, so its length does not matter.)
- Keep each pair with probability *target coverage at that GC ÷ this person's coverage at that GC*,
  scaled so the highest is 1. Pairs are chosen by hash.
- No re-aligning needed.

**Two kinds of levels:**

- **Strength sweep:** target ratios 1.05, 0.85, 0.65, 0.5. The target curve is the person's own curve,
  tilted. The no-change control is the person's own ratio, about 1.25.
- **Copy a real lab:** use the exact GC curves vntrlen measured on E, F, G and A1.

**Same-depth control:** yes. Lowering GC-rich coverage drops reads.

**Extra arm:** run every GC copy with and without vntrlen's `--gc-correct` (Test 4). This shows whether
the existing GC correction recovers the loss. If it does, the fix is simply to recommend or switch on
`--gc-correct` when the ratio is out of range.

**Limits:**

- We can only *remove* coverage. So we can lower GC-rich coverage, but cannot raise it above the person's own.
- Ratios above ~1.3 (some PCR-free runs) can be made only by removing AT-rich pairs instead, at a further cost in depth.

**Effort:** small–medium. About 1 day.

**Decisions:**
- [ ] Strength levels 1.05 / 0.85 / 0.65 / 0.5?
- [ ] "Copy a real lab" arms for E, F, G, A1?
- [ ] With and without `--gc-correct`?

### Phase 3 run (2026-12-31)

**Change:** GC coverage only.  No re-aligning; only which read pairs are kept differs.  A pair is kept when its hash
number u (vntrlen's thinning hash, seed 1) is below w(fragment GC); GC = share of G/C in the reference over the
fragment span.  Pairs without a usable fragment are kept at the plain share.  Scripts `pairsel.py --mode gc`,
`phase3_gc.py`.

**Same depth for every level (adjustment, logged):** all levels of one person are scaled to the **same** share of
pairs kept (the lowest any level needs), so a single plain-thinned twin is the base for all of them and the levels
can be read as one curve.  HG005 (N5): share 0.63 (about 30x).  HG002 (N2): set the same way.

**Levels per person (N2 = HG002, N5 = HG005):**

| Tag | Weight | Expected GC-rich ratio (HG005; own 1.22) |
|---|---|---|
| `tilt105`, `tilt085`, `tilt065`, `tilt050` | exp(b (GC - 0.30)), capped at 1 | 1.05 / 0.85 / 0.65 / 0.50 |
| `lab_E` (HG005) / `lab_F` (HG002) | Element / MGI curve over this person's own curve | 0.82 (E real: 0.79) |
| `lab_G` | HiSeq 2500 (G) curve over own | 0.54 (G real: 0.51) |
| `lab_C1` (HG005) / `lab_A1` (HG002) | NovaSeq PCR-plus curve over own | 1.08 (C1 real: 1.07) |
| `flat<share>` | **base**: plain thinning to the same share, same tool | own |
| `flat<share>_s2` | chance control: plain thinning, seed 2 | own |

Every changed copy and the base are also run **with `--gc-correct`** (tag suffix `_gccorr`), to see whether the
existing correction wins back the loss.  vntrlen's measured GC ratio on each copy is the check that the change
worked.  Curves = vntrlen's own measured window curves (`gc_depth_curve`), applied to fragments; the measured
ratio is reported, not the target.

**Cost:** pair selection ~10-15 min per copy (8 per person), vntrlen ~16 min per run (17 per person); no alignment.

#### Phase 3 results (2026-12-31; HG002 and HG005; done)

*In one line:* **losing GC-rich coverage makes vntrlen call repeats too short, step by step; at the HiSeq 2500
level it loses most of its accuracy; `--gc-correct` makes every case worse.**

The change worked: vntrlen's measured GC-rich ratio on the copies was 1.05 / 0.85-0.86 / 0.66 / 0.51 for the tilts,
and 1.09-1.11 (PCR-plus curve), 0.84 (Element), 0.89 (MGI), 0.57 (HiSeq 2500) for the copied curves.  All copies of
one person have the same share of pairs (HG002 62%, ~32-35x; HG005 63%, ~28-30x; the GC-poor DNA keeps its reads,
so the measured depth rises a little as GC-rich DNA is lost).

Improvement over guessing, all repeats, autosomes:

| Copy (GC-rich ratio) | HG002 | HG005 | with `--gc-correct` (HG002 / HG005) | Calls move (units) | Depth in the repeat (x) |
|---|---|---|---|---|---|
| base (1.25 / 1.22) | 0.38 | 0.35 | 0.37 / 0.34 | - | - |
| chance control | 0.38 | 0.34 | - | +0.01 | 1.00 |
| tilt 1.05 | 0.37 | 0.33 | 0.35 / 0.30 | -0.10 / -0.08 | 0.96-0.97 |
| PCR-plus curve (1.09-1.11) | 0.38 | 0.34 | 0.37 / 0.32 | -0.06 | 0.98 |
| tilt 0.85 | 0.29 | 0.24 | 0.17 / 0.15 | -0.20 / -0.18 | 0.92 |
| Element (0.84) / MGI (0.89) curve | 0.31 (MGI) | 0.23 (Element) | 0.22 / 0.14 | -0.15 / -0.18 | 0.93-0.94 |
| tilt 0.65 | 0.15 | 0.11 | -0.09 / -0.13 | -0.31 / -0.32 | 0.85-0.86 |
| HiSeq 2500 curve (0.57) | 0.10 | 0.06 | -0.25 / -0.29 | -0.29 | 0.81-0.82 |
| tilt 0.50 | 0.01 | -0.03 | -0.37 / -0.42 | -0.37 / -0.36 | 0.79-0.80 |

- Which signal moved: **depth inside the repeat** (x0.80 at 0.50; x0.74 in 100-299 bp repeats) and reads inside
  the repeat (x0.60 in repeats of 1000 bp+); depth beside the repeat moves less, because the flanks are less GC-rich
  than the repeats.  So the repeat looks "thinner than its neighbours" and is called shorter.
- Spread groups: the loss is spread over all groups; the 100-299 bp group goes negative first (HG002 0.04 ->
  -0.20 at 0.50).
- vntrlen's flag `gc_coverage_untested` fires at 0.86 and below, which is where the loss becomes clear (0.06 or more).
- **`--gc-correct` (the experimental correction) does not help; it makes every GC-shifted copy worse** (e.g.
  HiSeq 2500 curve 0.10 -> -0.25).  This repeats VALIDATION.md Test 4 in a clean, one-variable setting: the
  correction should not be recommended; a different fix is needed (section 10).
- Real-data link: the HiSeq 2500 curve alone takes HG002 from 0.38 to 0.10 and HG005 from 0.35 to 0.06.  The real
  HiSeq 2500 data of HG00514 (G) fall much further (0.54 -> -0.76), so GC is a large part of G's loss but not all
  of it (read length 126 and fragment length 570 add to it; see sections 4, 5 and 9).

---

## 8. Machine and chemistry

After read length, fragments, PCR and GC are taken out, what is left of "machine" is mostly the
**pattern of reading errors** and **read-length variation**:

| Machine | Main traits |
|---|---|
| Illumina (all) | Few errors, mostly wrong bases, rising toward the read's end |
| MGI/DNBSEQ | Similar, different pattern |
| Element | Very few errors |
| Ultima | Single reads, lengths vary widely, extra/missing bases in runs of one letter (homopolymers) |

vntrlen does not use base qualities, so quality scores matter only through alignment.

**Step 1: measure** each real dataset's error pattern outside repeats, from the reads we already have
(A0–A3, C0–C3, D, E, F, G vs the base data):

- wrong-base rate by position in the read;
- extra/missing base rate, and the rate in runs of one letter;
- read-length spread.

This is cheap, and gives a table that belongs in the paper either way.

**Step 2: copy each error type alone** (edit read sequences, then re-align; no-change control is the re-aligned twin):

| Error type | Levels |
|---|---|
| Wrong bases, even along the read | 0.5%, 1%, 2% |
| Wrong bases, rising toward the end | matched to the worst measured dataset |
| Extra/missing bases in runs of one letter | Ultima's measured rate, and 2× |
| Read-length variation | Ultima's measured spread, single-end |

**Limits:**

- Real chemistries make errors that depend on the sequence. A plain random copy can miss those. Where
  that seems to matter, a read simulator built from the measured profiles (e.g. ART or NEAT) is the next step.
- A whole real machine cannot be copied. Section 9 measures how much is left over after rebuilding.

**Effort:**
- Step 1: small.
- Step 2: medium (sequence editing + re-aligning). About 2 days.

### Phase 3 run (2026-12-31)

Written 2027-01-01 01:19, before step 1 starts.  Step 1 only measures; nothing is changed or re-aligned.

**Step 1 test list** (`variables/phase3_errors.py`, outputs `work/variables/machine/phase3/errors.tsv` and
`errors_by_cycle.tsv`):

- Where: the same 800 windows of 2,000 bases for every dataset, 3 kb past the end of a randomly picked autosomal
  catalogue repeat, with no repeat within 1 kb.  So the numbers describe ordinary sequence, not repeats.
- Datasets: the kept read copies A0-A3, C0-C3, D (Ultima), G (HiSeq 2500, HG00514), and the deep phase 3 copies
  N2, N5, P2, P5, W2 (HiSeq 2500 2x250), ES2/EL2, ES5/EL5 (Element standard / long insert).  E and F were not kept;
  ES5 is E's own file, so E is covered.
- Aligner check: N2 and N5 again after re-alignment by vntrlen's BWA (rl150 copies).  Same reads, other aligner.
- Measures (reads with mapping quality >= 30): wrong bases per 1,000 bases (overall, first 10 and last 10 cycles);
  extra/missing bases per 1,000 bases inside runs of one letter (4 or more) and outside; read length spread;
  soft-clipped share; MAPQ-0 share; duplicate flag share; middle fragment length.  Sites where 20% or more of
  reads agree on a change are the person's own variants and are left out.
- What else unavoidably differs: each file was aligned by its own lab's tool; the aligner check shows how much
  that alone moves the numbers.

#### Step 1 results (2027-01-01 01:34; 800 windows, ~0.2-0.9 million reads per dataset, ~1 min each)

**Bird's eye:** outside repeats, all Illumina and Element data make very few reading errors: 1-5 wrong bases per
1,000, rising 2-20x toward the read's end.  PCR-plus libraries have ~2x more extra/missing bases in runs of one
letter than PCR-free ones.  Ultima is the odd one out: ~25x more extra/missing bases in runs of one letter and ~80x
more elsewhere, and reads of very different lengths.  The aligner alone (Google's BWA vs vntrlen's BWA on the same
reads) moves these numbers by less than 10%.

| Data | Wrong bases /1,000 | first 10 / last 10 cycles | Extra/missing /1,000, in runs / outside | Read length (5th-50th-95th pct) | Clipped share | Dup. flag share | Middle fragment |
|---|---|---|---|---|---|---|---|
| N2 / N5 NovaSeq PCR-free 50x | 2.9 / 2.8 | 1.2 / 5.0 | 0.18-0.20 / 0.03 | 151 | 3.4% | 15.7% / 15.3% | 381 / 366 |
| N2 / N5 re-aligned by vntrlen's BWA | 2.9 / 2.7 | 1.2 / 4.5 | 0.18-0.21 / 0.03 | 150 (cut) | 3.3% | 15.8% / 15.3% | 381 / 367 |
| A0 / C0 NovaSeq PCR-free 30x | 3.0 / 2.9 | 1.3 / 5.0 | 0.26-0.28 / 0.03 | 151 | 3.4% | 9.4% / 10.9% | 380 / 367 |
| A1 / C1, P2 / P5 NovaSeq PCR-plus | 3.8-4.0 | 1.8-2.0 / 6.1-6.4 | **0.51-0.57** / 0.03 | 151 | 4.2% | 5% (30x), 9-10% (50x) | 304-305 |
| A2 / C2 HiSeq X PCR-free | 4.6 / 3.5 | 1.4 / 9.3 and 1.2 / 6.4 | 0.28-0.32 / 0.04 | 150 | 3-4% | 11% | 308 / 322 |
| A3 / C3 HiSeq X PCR-plus | 3.9 / 3.4 | 1.6-1.8 / 6.2-7.1 | **0.63-0.70** / 0.04 | 150 | 3.5% | 10-13% | 395 / 359 |
| G HiSeq 2500 2x126 (HG00514) | 4.6 | 2.3 / 7.3 | 0.17 / 0.03 | 126 | 3.5% | 0.5% | 568 |
| W2 HiSeq 2500 2x250 (novoalign) | 4.3 | 0.4 / **9.9** | 0.24 / 0.04 | 248-250-250 | **18%** | 0 | 405 |
| ES2 Element standard insert | **0.9** | 0.4 / 1.1 | 0.06 / 0.02 | 150 | 1.1% | 0 | 380 |
| EL2 Element long insert | 4.1 | 1.2 / 6.5 | 0.18 / 0.02 | 150 | 2.4% | 0 | 1,229 |
| D Ultima single-end | 1.4 | 0.9 / 3.7 | **5.7 / 2.5** | **213-306-348** | 8.1% | 3.7% | (single) |

- Wrong bases include the person's own rare variants only where fewer than 20% of reads carry them, so the rates
  are slight over-estimates and the same for every dataset of one person.
- W2's 18% clipped share is novoalign's style (it clips poor read ends); the other files were aligned by BWA.
- Duplicate flags: Element and W2 files have none marked; G almost none; the Google files 5-16%.
- **Surprise for section 5 part B:** the Element long-insert run (EL2) has 4.5x more wrong bases than the standard
  run (ES2).  So ES2 vs EL2 changes reading errors as well as fragment length.  Step 2 below shows how much that
  alone can matter; the part B write-up will say so.
- Where the real data sit vs the base (N): wrong bases at most +1.8 per 1,000 (A2, G); read-end rate at most +5
  per 1,000 (W2); extra/missing in runs +0.5 (PCR-plus) to +5.5 (Ultima) per 1,000.

### Phase 3 run, step 2 test list (written 2027-01-01 01:55, before it starts)

- Base: N5 (HG005) first, then N2 (HG002), PCR-free 50x.  Each copy keeps the same 49% of read pairs (vntrlen's
  thinning rule, seed 1: the same pairs as section 4's base), then gets **one** kind of error added
  (`variables/fqerr.c`), then is re-aligned exactly as vntrlen's `--realign` does (`phase3_errinject.py`).
- Twin (`err_none`): the same pipe with no errors added.  Every level is compared with its twin; the twin is
  compared with section 4's base (`orig_f49`, the lab's own alignment) as the aligner check.
- Levels:

| Tag | Error added | Why this level |
|---|---|---|
| `err_sub025` | wrong bases, even along the read, 2.5 per 1,000 | lifts N just above the worst real data (A2, G: 4.6) |
| `err_sub100` | wrong bases, even, 10 per 1,000 | stress level, ~3x the worst real data |
| `err_ramp080` | wrong bases rising to 8 per 1,000 at the last base (0 at the first, curved) | last 10 cycles ~13 per 1,000, above the worst real (W2, 9.9) |
| `err_hp055` | one-letter runs (4+) gain or lose one letter, 5.5 per 1,000 run bases | Ultima's measured rate |
| `err_hp110` | the same at 11 per 1,000 | twice Ultima |

- Depth: the same pairs at every level (errors add or remove no pairs), so depth can only change through alignment.
- Scored like the other variables (`score_phase3.py machine`).
- **Departures (logged):** the plan's 0.5% / 1% / 2% even levels are replaced by 0.25% / 1%: the measured real
  data never exceed +0.18%, so 2% would only test an impossible case.  Read-length spread and single-end are not
  re-tested here: single-end was tested already (VALIDATION.md: error 2.1 vs 0.78 paired, same reads) and read
  length is section 4.  Ultima's extra/missing bases outside runs (2.5 per 1,000) are not copied (the editing tool
  only changes runs of 4+).  PCR slippage inside repeats (postponed here from section 6) needs edits placed at repeat
  positions in each read; it is not in this list and stays open.

#### Step 2 results (2027-01-02 06:40; `score_phase3.py machine`, tables `variables_machine_phase3_*.tsv`)

**Bird's eye:** added reading errors at the levels real machines make barely move vntrlen.  Only the stress level
(even wrong bases at 1%, ~3x the worst real data) costs something, and mostly at the stable repeats.  Re-aligning
the same reads with vntrlen's own BWA (the error-free twin) does *better* than the lab's own alignment.

Improvement over guessing the panel average, autosomes, per spread group (HG002 / HG005):

| Copy | 0 bp | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| lab's own alignment (`orig_f49`) | -0.51 / -0.31 | 0.08 / 0.10 | 0.01 / -0.02 | -0.02 / 0.01 | 0.25 / 0.19 | 0.53 / 0.45 | 0.36 / 0.31 |
| error-free twin, re-aligned (`err_none`) | -0.38 / -0.06 | 0.10 / 0.13 | 0.03 / -0.00 | 0.03 / 0.04 | 0.28 / 0.20 | 0.56 / 0.47 | 0.39 / 0.33 |
| wrong bases 0.25% even (`sub025`) | -0.40 / -0.06 | 0.07 / 0.12 | 0.01 / -0.01 | 0.03 / 0.04 | 0.27 / 0.21 | 0.56 / 0.46 | 0.38 / 0.32 |
| wrong bases 1% even (`sub100`, stress) | -0.47 / -0.14 | 0.04 / 0.09 | -0.02 / -0.03 | 0.03 / 0.03 | 0.26 / 0.21 | 0.55 / 0.46 | 0.37 / 0.32 |
| wrong bases rising to the read end (`ramp080`) | -0.42 / -0.08 | 0.09 / 0.13 | 0.01 / -0.01 | 0.03 / 0.04 | 0.28 / 0.22 | 0.56 / 0.47 | 0.38 / 0.33 |
| one-letter runs, Ultima's rate (`hp055`) | -0.39 / -0.03 | 0.10 / 0.13 | 0.03 / -0.00 | 0.03 / 0.04 | 0.28 / 0.20 | 0.56 / 0.47 | 0.39 / 0.33 |
| one-letter runs, 2x Ultima (`hp110`) | -0.40 / -0.03 | 0.09 / 0.12 | 0.03 / -0.00 | 0.03 / 0.04 | 0.27 / 0.20 | 0.56 / 0.47 | 0.39 / 0.33 |

- Same whole-unit call as the error-free twin (all repeats): 95% with the realistic wrong-base levels, 96-98% with
  one-letter-run errors, 90% at the stress level.  For scale, two different random halves of the same library agree
  on only 78-79% (section 4), so realistic errors change calls far less than ordinary sampling does.  The long
  repeats move most (>=1000 bp: 67-69% same call at 0.25% errors; chance halves 20-24%).
- Reads inside the repeat (old rule): 1.2% fewer at 0.25% even errors, 5% fewer at 1% (14% fewer at 100-299 bp
  repeats); one-letter-run errors change them by less than 0.1%.  The new error-tolerant rule (10b-4) cuts these
  losses about 2-3 fold.
- No check changed: depth, fragment length, GC ratio, mapping-quality-0 share and the mismatch warning are the same
  as the twin's (all these Google copies carry the "unlike training" flag either way).
- The copies keep the original base qualities (the editing tool leaves them), so a quality-aware rule gets no help
  here; real data (10b-4) test that.
- **Conclusion for section 10:** reading errors are not a main cause of the platform drops.  No training on
  error copies is needed; the 10b-4 rule is a cheap safety margin.  (Limits as listed above: sequence-dependent
  errors and PCR slippage inside repeats were not copied.)


**Decisions:**
- [ ] Step 1 measurement table (recommended in any case)?
- [ ] Which error types and levels in step 2?
- [ ] Use a read simulator now, or only if step 2 leaves a large unexplained part?

---

## 9. Putting it together: rebuild each real platform from its parts

For each real dataset, start from the same person's base data and apply all of its measured traits at once:

- read length;
- fragment length;
- GC curve;
- duplicates;
- error pattern;
- depth.

Then compare three scores:

| | Score |
|---|---|
| Base data | e.g. HG00514 1000 Genomes: 0.54 |
| Rebuilt copy | ? |
| Real data | e.g. G HiSeq 2500: −0.79 |

**Share explained** = (base − rebuilt) / (base − real).

- Near 100%: we know the cause, and copies like these can train vntrlen to resist it (idea 3, extended).
- Near 0%: the cause is something we did not copy (lab-specific chemistry, or something about the person or sample).

Also add the traits one at a time, in a fixed order, to see which step makes the biggest drop.

| Rebuild | From |
|---|---|
| G | HG00514 1000 Genomes data (training lab and machine) |
| A1, A2, A3 | A0 (same lab: isolates PCR and machine) |
| C1, C2, C3 | C0 |
| F (MGI) | A0 |
| D (Ultima) | A0 |
| E (Element) | C0 |

**Caveat:** A0 and C0 are not identical to training data themselves (another lab: 0.40 / 0.36 vs 0.53).
The rebuilds explain the change *from A0/C0*, not from training.

**Effort:** small once sections 4–8 exist (they supply the tools). About 1 day.

**Decisions:**
- [ ] Do the rebuilds? All 12, or G + one per machine first?
- [ ] One-at-a-time order: read length → fragments → GC → duplicates → errors → depth?

---

## 10. After measuring: making vntrlen resist what hurts

For each variable that clearly hurts, the options are, in order of effort:

1. **State the limit.** Give the tested range in the docs, plus a flag when a sample is outside it.
   vntrlen already measures read length, fragment length and GC ratio, so these flags are cheap.
2. **Use an existing fix.** For example `--gc-correct` for GC, if section 7 shows it works.
3. **Train on copies.** This is idea 3, extended: add training copies with that variable changed (shorter
   reads, other GC curves, error-injected reads). Same training-people pool and fair-testing rules as
   rounds 1–2. This is the main tool, and round 2 showed it costs nothing at full depth.
4. **Change the signals.** Make signals relative to the sample's own read length or fragment length
   (e.g. in-repeat reads per read length) so they mean the same thing across platforms.

Which fix for which variable is decided after the measurements, variable by variable.

### 10a. Fragment length fix (started 2027-01-02)

**Your decision (2027-01-02):** tackle one variable at a time, starting with fragment length.  Order agreed:
(1) find which features move with fragment length and cause the damage; (2) make those features fragment-proof
by design (e.g. turn the crossing-pair count into "the repeat length that best explains it, given this sample's
own fragment lengths"); (3) if still needed, train so that copies of the same person with different fragment
lengths agree (starting from round 2's short-library copies); (4) other-lab people with long-read truth (GIAB
etc.) stay the test set for now.  Success = the Google samples move toward the 1000 Genomes scores, the
fragment-shifted copies of HG002/HG005 stop losing accuracy, and the 52 test people do not get worse.

**Step 1 test list (written before it ran).**  Script `validation/fragment_features/analyze.py`; uses only the
section 5 copies already on disk (no new reads, no model change).
- Comparisons: N2 and N5 at middle fragment 280, 320, 340, 450, 520 bp, each vs its same-depth twin; Element long
  vs standard insert for HG002 and HG005.
- Part 1, which features move: for each model feature, how much it changes (changed copy minus twin, over all
  autosomal repeats) compared with how much it changes from read sampling alone (the chance-control copy).  The
  chance copies are the lowest-depth ones (about 8-11x; ~30x for Element), so the noise yardstick is on the
  generous side for the higher-depth levels.
- Part 2, which features cause the damage (swap-back): run vntrlen's model on the changed copy with one feature
  group put back to the twin's values, and score as the paper.  Share of the lost score recovered.  Groups: pairs
  crossing the repeat (`n_spanning*`, `spanning_*`, `pa_*`), reads inside/anchored, depth in and beside, clipped /
  discordant, motif content, sample-level values (`nuis_*`), plus 16 single features.
- Check done first: re-running the model on saved features reproduces the saved calls exactly (max difference
  5e-5 units, the file rounding; same score 0.26 for N5 450 bp twin).
- Output: `src/VNTR_Benchmark/figures/fragment_features_{moves,sample_values,swap}.tsv` (new).

**Step 1 results (2027-01-02).**  *In one line:* **longer fragments hurt through the count of pairs crossing the
repeat; shorter fragments hurt through small shifts in depth-in-repeat and reads-inside, not through crossing
pairs.**  Two different mechanisms, so two different fixes.

- *Which features move* (`fragment_features_moves.tsv`, median changed/twin ratio over all repeats): the crossing
  pair count `n_spanning_norm` x0.55-0.59 at 280 bp, x0.74-0.79 at 320, x1.26-1.33 at 450, x1.50-1.58 at 520,
  x4.7-5.1 Element long insert; the crossing pairs' own lengths (`spanning_tlen_*`, `pa_*`) shift with it.
  Reads inside the repeat (`irr_count_norm`) +5-6% at 280 bp, -4% at 520; depth in vs beside the repeat +2% at
  280, -1.5% at 520.  Clipped, discordant and motif features do not move.
- *Which features cause the damage* (swap-back; share of the lost score recovered, `fragment_features_swap*.tsv`):

  | Put back to the twin's values | 280 | 320 | 340 | 450 | 520 | Element long |
  |---|---|---|---|---|---|---|
  | crossing-pair features only | 0.02-0.04 | 0.05 | -0.01 to -0.07 | 0.37-0.46 | 0.32-0.34 | **0.84-0.91** |
  | `n_spanning_norm` only | 0.03 | ~0 | ~0 | 0.49 | 0.34 | 0.62-0.72 |
  | everything except crossing pairs | **0.97-0.99** | **0.90-1.00** | **0.90-1.13** | 0.53-0.58 | 0.67-0.69 | -0.08 to -0.16 |
  | reads inside + depth only | 0.95 | 0.78-0.89 | 0.86-1.11 | 0.66-0.69 | 0.70-0.71 | 0.10-0.17 |
  | sample-level fragment values (`nuis_insert_*`) | ~0 | ~0 | ~0 | -0.3 to 0 | ~0 | ~0 |

  (pairs of numbers: HG005 and HG002; single groups of reads inside or depth alone recover little, together
  they recover most: the model reads the two together.)
- **Reading:** (1) long fragments: the crossing-pair count is the main cause, and for the real long-insert library
  almost the only one; (2) short fragments: the crossing pairs hardly matter; a +2% depth-in-repeat and +5%
  reads-inside shift is enough to cost 0.3-0.6 of score (fits phase 1b: vntrlen tolerates only ~5% signal error);
  (3) the sample's own fragment-length values are not the problem.
- **Caveat on (2):** the short-fragment copies were made by choosing read pairs, and section 6 found that the
  real PCR-plus library (shorter fragments) moved calls *down* while the chosen-pairs rebuild moved them *up*.  So
  part of the short-fragment effect may come from the pair-choosing method itself.  Next check: the same
  feature comparison on a real shorter-fragment library of the same person (Google PCR-plus P2/P5 vs N2/N5, which
  also changes PCR) before building a fix for (2).
- Script `validation/fragment_features/complement.py` (everything-but-one and pairs of groups).

**Step 1b, the real-library check (2027-01-02; `validation/fragment_features/realcheck.py`,
`fragment_features_real_{signals,swap}.tsv`).**  Real Google PCR-plus (middle fragment ~303 bp) vs PCR-free
(380 / 366 bp), same person, lab and depth (~25x), side by side with section 6's chosen-pairs copy of the PCR-plus
fragment spread.

| Signal (median changed / base) | HG002 real | HG002 chosen pairs | HG005 real | HG005 chosen pairs | chance |
|---|---|---|---|---|---|
| pairs crossing (`n_spanning_norm`) | 0.64 | 0.68 | 0.70 | 0.75 | 1.00 |
| reads inside (`irr_count_norm`) | **0.94** | **1.02** | **0.93** | **1.02** | 1.00 |
| depth in the repeat (`array_depth_d20_norm`) | **0.96** | **1.01** | **0.96** | **1.01** | 1.00 |
| anchored reads inside | 0.60 | 1.00 | 0.54 | 1.00 | 0.95-0.96 |
| MAPQ-0 share at the repeat | 0.81 | 1.00 | 0.81 | 1.00 | 0.97 |

- **Crossing pairs: the chosen-pairs method copies the real library well** (x0.64-0.70 real vs x0.68-0.75).
- **Reads inside and depth in the repeat: opposite directions.**  The real shorter library has *fewer* reads in
  repeats (-4 to -6%; section 6's "PCR-plus loses ~7% of reads inside repeats"); the chosen-pairs copies have
  *more* (+1 to +2%, +8.5% in repeats >= 1,000 bp).  So the short-fragment "reads inside / depth go up" of step 1
  is mostly **a side effect of how the copies were made**, not of shorter fragments.  The real drop is PCR-related
  (section 6/7 territory), not fragment length.
- **What carries the damage in the real library:** reads inside + depth (75-100% recovered when put back), not
  crossing pairs (putting the real crossing-pair values back *lowers* the score by 0.03-0.05: the model seems to
  partly balance the two errors).
- **Consequence for the fix:** fragment length hurts mainly **through the crossing-pair count when fragments are
  longer** (Element long insert: 84-91% of the damage).  The fix below targets that.  For shorter real libraries
  the crossing-pair count also falls (x0.64-0.70), and a fragment-proof count should remove that part too; the
  remaining read-loss in repeats belongs to the PCR/GC fix.

**Step 2a-b, the geometry (2027-01-02; `fraghist.py`, `physics_check.py`, `fragment_physics_check.tsv`).**
Full fragment-length histograms were measured for every dataset (same 800 ordinary windows as section 8 step 1;
training people: middle 415-445 bp; Google 365-380; PCR-plus 300-305; Element standard 360-380, long insert
1,075-1,230).  A read pair crosses a repeat of length L when its fragment is longer than L plus a margin, so per
unit of flank depth the expected count is G_F(L) = E[max(0, f - L - c)] / E[min(f, 2 x read length)].  With one
fitted margin, **c = 70 bp** (vntrlen itself asks 30 bp on each side), this predicts the observed change in
crossing pairs for repeats up to ~500-700 bp in every comparison, real or chosen-pairs (e.g. Element long vs
standard, 350-500 bp: observed x35, predicted x39; PCR-plus vs PCR-free: x0.38 vs x0.34).  Above ~700 bp almost no
pair truly crosses; the few counted pairs are misplaced ones and do not follow the geometry.

**Step 2c, first fix test on the shipped models (no retraining; `fix_test.py`, `fragment_fix_test.tsv`).**
Each sample's crossing-pair count is converted to what it would be with the training lab's fragments:
n x G_ref(L*) / G_sample(L*), L* = the repeat's panel average allele length capped at 500 bp.  "+shift" also
moves the crossing pairs' middle-length shift by its geometric change.  Improvement over guessing, all repeats:

| Sample | shipped | count adjusted | count + shift |
|---|---|---|---|
| HG002 / HG005 Element long insert | -1.17 / -1.14 | -0.66 / -0.60 | **-0.65 / -0.57** |
| HG002 / HG005 Element standard (the target) | -0.33 / -0.36 | -0.33 / -0.37 | -0.33 / -0.36 |
| HG002 / HG005 chosen pairs 450 bp (twin 0.34 / 0.26) | 0.22 / 0.09 | 0.27 / 0.14 | 0.29 / 0.18 |
| HG002 / HG005 chosen pairs 520 bp (twin 0.28 / 0.18) | 0.07 / -0.08 | 0.13 / 0.00 | 0.14 / 0.00 |
| HG002 / HG005 Google PCR-free 30x (A0 / C0) | 0.40 / 0.36 | 0.40 / 0.36 | **0.42 / 0.40** |
| HG002 / HG005 Google PCR-free 25x | 0.36 / 0.31 | 0.35 / 0.30 | 0.37 / 0.34 |
| HG002 / HG005 Google PCR-plus 25x | 0.24 / 0.19 | 0.22 / 0.18 | 0.25 / 0.20 |
| 52 1000 Genomes test people (mean) | 0.534 | 0.533 | 0.533 |

- The long-insert library's loss is more than halved with no retraining; the 450/520 bp copies recover 40-50%
  of their loss; the Google samples gain 0.02-0.04 (their fragments are ~60 bp shorter than training).
- The 52 test people are unchanged on average (-0.001; worst NA19776 -0.026: middle fragment 404 bp, the panel's
  shortest, whose adjusted count no longer matches what the shipped model learned from people like them).  This
  is expected: the shipped model learned from *unadjusted* counts of training people at 395-459 bp.
- PCR-plus barely moves: its damage is the read loss in repeats (step 1b), not the count.
- **What is left for the Element long insert (-0.6 vs -0.35):** repeats >= 700 bp, where the geometry does not
  hold and the other crossing-pair features (`pa_*`, `spanning_tlen_p10/p90`) still differ; plus its 3-4.5x more
  reading errors (section 8).

**Next (proposed):** (a) store each sample's fragment histogram in vntrlen's sample check (today it keeps only
median/MAD/p10/p90), so the adjustment can run inside vntrlen; (b) retrain with the adjusted count for the training
people too (each adjusted to the common reference), so the model learns a fragment-proof count; re-test on the
same samples and the 52 test people; (c) handle the long repeats (e.g. scale the misplaced-pair background
separately, or leave crossing-pair features out above ~700 bp panel length).

**Step 3a, histogram saved in vntrlen (2027-01-02, done).**  vntrlen's sample check now also keeps the
fragment-length histogram (`insert_hist` in the `.nuisance.json`: 5 bp bins up to 3,000 bp, pairs with mapping
quality >= 30, ~1 KB).  Nothing else changes: on HG00099 every old sample value is identical, no new model input,
calls unchanged.  New test `tests/test_insert_hist.py`.  Not released; the shipped bundle is untouched.

**Step 3b test list (written 2027-01-02, before the runs).**  Experimental retrain, nothing shipped.
- Histograms: all 290 people (212 training, 26 interval group, 52 test) and platform datasets A0-A3, C0-C3, D,
  E, F, G, measured the same way as step 2a (`fragment_features/fraghist_all.py`; 1000 Genomes people not on
  this machine read remotely, 800 windows only).  Each person's own histogram is used (step 2c used a rescaled
  training histogram for the test people).
- The adjustment is fixed in advance, exactly step 2c's "count + shift" (margin 70 bp, L* capped at 500 bp,
  reference = the 10 training people of step 2a).  No design choice is left to make on any data.
- Arms (new model folders under `validation/work/robust_retrain/home/models/52ec291b8f70/`; script
  `analyses/robust_retrain/fragment_retrain.py`):
  - shipped: as released.
  - shipped + adjusted: shipped models, each sample's count adjusted (= step 2c, no retrain).
  - fragR0: retrain with no adjustment (same procedure as the shipped models; measures what retraining alone
    does).
  - fragADJ: every person's count adjusted to the reference (the 212 training people, the 26 interval-group
    people used to set the intervals, and every evaluated sample), then the same retrain.
- Scored (`fragment_eval.py`, paper metrics, per spread group 0 / 1-24 / 25-99 / 100-299 / 300-999 / >=1000 bp, plus
  all): in this order, (1) design data: 26 interval-group people at full, 20, 15, 10, 5x; Google A0-A3; G
  (HiSeq 2500); (2) only after that: the 52 test people at the same depths (and person by person at full depth,
  to check NA19776), held-back C0-C3, D (single-end, nothing to adjust), E (Element), F (MGI), and the section 5
  copies (Element standard / long insert, Google PCR-free and PCR-plus 25x, chosen-pairs 450 / 520 bp and
  their twins).
- Success: ADJ keeps the 52 test people at least as good as shipped and fragR0 (including NA19776-type people,
  who lost 0.026 in step 2c), and keeps the step 2c gains on the long-insert, 450/520 bp and Google samples.
- For comparison: robustness round 1 tried *dropping* the fragment signals (`drop_abs+frag`); its numbers are
  quoted next to the results.

**Step 3b, histograms (done).**  All 290 people and 12 platform datasets measured (302 of 302, no failures; new
file `validation/work/fragment_features/fraghist_all.parquet`).  Remeasured sets equal step 2a exactly (the 10
training people, A0, C0).  Middle fragment: training 398-463 bp, interval group 413-463, test 408-463 (NA19776 408);
reference 438.  Platforms: A0 383, A1 303, A2 308, A3 398, C0 368, C1 308, C2 323, C3 358, E 363, F 333, G 568
(HiSeq 2500; longer than training), D single-end (none).

**Step 3b, design data (26 interval-group people, A0-A3, G only; written before any test person was scored).**
- *Change from the test list:* the first run of "shipped + adjusted" broke A2 (0.05 -> -0.36).  A2 (HiSeq X) has
  no fragment above 600 bp, so at repeats of 300-500 bp the factor became 15 to 30 million.  Added a limit: the
  factor may not exceed R_MAX; beyond that repeat length the sample's values are held (like the 500 bp cap).
  Scan on the shipped models, design data only: R_MAX 4 / 3 / 2 gave A3 0.098 / 0.113 / 0.130, A2 0.091 / 0.100 /
  0.103, A1 0.281 / 0.281 / 0.275, interval group unchanged -> **R_MAX = 2 chosen.**  It also caps a few training
  people at their longest repeats (largest factor among the 290 people 3.2), so the retrain was run with it
  (`fragADJ2`, the main arm).  The first retrain (R_MAX 4, `fragADJ`) is kept as a side arm.
- *Retrain control:* `fragR0` reproduces the shipped models almost exactly (same estimates to 0.00003 units;
  same scores to the 3rd decimal everywhere).  So every difference below comes from the adjustment, not from
  retraining.  (Round 1's R0 of 2026-12-24 did not reproduce them exactly; the shipped bundle was rebuilt since.)
- Improvement over guessing, by spread group (fragR0 = shipped, not repeated):

  | Data | Arm | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
  |---|---|---|---|---|---|---|---|---|
  | 26 people, full | shipped | 0.255 | 0.274 | 0.359 | 0.393 | 0.437 | 0.624 | 0.525 |
  | | shipped + adjusted | 0.249 | 0.271 | 0.357 | 0.391 | 0.434 | 0.620 | 0.521 |
  | | **retrained ADJ** | 0.262 | 0.274 | 0.361 | 0.394 | 0.436 | 0.623 | 0.524 |
  | 26 people, 20x | shipped | 0.200 | 0.205 | 0.247 | 0.281 | 0.347 | 0.554 | 0.444 |
  | | **retrained ADJ** | 0.194 | 0.206 | 0.246 | 0.284 | 0.350 | 0.562 | 0.449 |
  | 26 people, 15x | shipped | 0.199 | 0.162 | 0.179 | 0.226 | 0.310 | 0.520 | 0.404 |
  | | **retrained ADJ** | 0.193 | 0.161 | 0.176 | 0.219 | 0.304 | 0.524 | 0.404 |
  | 26 people, 10x | shipped | 0.179 | 0.095 | 0.096 | 0.152 | 0.245 | 0.464 | 0.342 |
  | | **retrained ADJ** | 0.172 | 0.093 | 0.098 | 0.150 | 0.240 | 0.458 | 0.338 |
  | 26 people, 5x | shipped | 0.132 | -0.009 | -0.014 | 0.015 | 0.103 | 0.321 | 0.205 |
  | | **retrained ADJ** | 0.134 | -0.011 | -0.017 | 0.009 | 0.093 | 0.308 | 0.195 |
  | A0 Google PCR-free | shipped | -0.43 | 0.100 | 0.049 | 0.056 | 0.306 | 0.566 | 0.401 |
  | | shipped + adjusted | -0.07 | 0.160 | 0.205 | 0.181 | 0.313 | 0.540 | 0.416 |
  | | **retrained ADJ** | -0.37 | 0.062 | 0.180 | 0.160 | 0.309 | 0.544 | 0.407 |
  | A1 Google PCR-plus | shipped | -1.82 | -0.326 | 0.039 | 0.054 | 0.169 | 0.429 | 0.264 |
  | | shipped + adjusted | -1.58 | -0.294 | 0.075 | 0.072 | 0.175 | 0.433 | 0.275 |
  | | **retrained ADJ** | **-0.32** | **0.016** | 0.122 | 0.086 | 0.196 | 0.443 | **0.312** |
  | A2 HiSeq X PCR-free | shipped | -3.27 | -0.697 | -0.185 | -0.199 | 0.010 | 0.228 | 0.049 |
  | | shipped + adjusted | -3.08 | -0.597 | 0.010 | -0.051 | 0.059 | 0.247 | 0.103 |
  | | **retrained ADJ** | **-0.24** | **0.047** | 0.105 | -0.084 | 0.040 | 0.231 | **0.141** |
  | A3 HiSeq X PCR-plus | shipped | 0.041 | 0.163 | 0.147 | 0.006 | -0.068 | 0.223 | 0.133 |
  | | **retrained ADJ** | 0.043 | 0.124 | 0.188 | 0.045 | -0.052 | 0.209 | 0.132 |
  | G HiSeq 2500 | shipped | -2.85 | -0.733 | -0.497 | -0.931 | -0.853 | -0.741 | -0.774 |
  | | shipped + adjusted | -1.78 | -0.528 | -0.384 | -0.455 | -0.741 | -0.750 | -0.690 |
  | | **retrained ADJ** | -1.69 | -0.575 | -0.375 | -0.446 | -0.767 | -0.787 | -0.716 |

  (R_MAX 4 side arm `fragADJ`: 26 people 0.524 / 0.447 / 0.396 / 0.333 / 0.191; A0 0.424, A1 0.336, A2 0.141,
  A3 0.106, G -0.677.)
- **Reading (design data):** the retrain is what turns the adjustment into a large gain at the stable repeats on
  the shorter-fragment Google libraries (A1 0 bp -1.82 -> -0.32, A2 -3.27 -> -0.24; 1-24 bp both turn positive);
  full depth unchanged; the 300-999 / >=1000 bp groups lose 0.01 at 5-10x (and G's long repeats lose 0.03-0.05).
  Design fixed here: `fragADJ2`.  Test people and the held-back data are scored next, once.

**Step 3b results, scored once after the design was fixed (2027-01-02).**  "ADJ" = retrained `fragADJ2`;
"adjusted only" = shipped models with adjusted counts (no retrain).  The retrain control (fragR0) equals shipped
everywhere (to 0.001), so it is not repeated.  Full tables: `src/VNTR_Benchmark/figures/fragment_retrain_scores.tsv`
(every arm, set, condition, spread group, all metrics) and `fragment_retrain_test_people.tsv` (per test person).

*52 test people*, improvement over guessing:

| Depth | Arm | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|---|
| full | shipped | 0.253 | 0.274 | 0.363 | 0.404 | 0.444 | 0.630 | 0.532 |
| | adjusted only | 0.253 | 0.275 | 0.362 | 0.402 | 0.442 | 0.628 | 0.531 |
| | **ADJ** | **0.267** | 0.276 | 0.364 | 0.404 | 0.444 | 0.629 | **0.532** |
| 20x | shipped | 0.193 | 0.201 | 0.241 | 0.277 | 0.348 | 0.557 | 0.446 |
| | **ADJ** | 0.194 | 0.202 | 0.239 | 0.280 | 0.353 | 0.568 | **0.453** |
| 15x | shipped | 0.221 | 0.156 | 0.168 | 0.218 | 0.305 | 0.521 | 0.404 |
| | **ADJ** | 0.215 | 0.154 | 0.164 | 0.212 | 0.303 | 0.527 | 0.406 |
| 10x | shipped | 0.211 | 0.078 | 0.081 | 0.142 | 0.238 | 0.456 | 0.336 |
| | **ADJ** | 0.207 | 0.073 | 0.082 | 0.141 | 0.235 | 0.452 | 0.332 |
| 5x | shipped | 0.176 | -0.039 | -0.036 | -0.004 | 0.088 | 0.315 | 0.195 |
| | **ADJ** | 0.162 | -0.043 | -0.037 | -0.006 | 0.076 | 0.304 | **0.186** |

- **Person by person at full depth** (the NA19776 question): adjusted only, the shortest-fragment people lose most
  (NA19776, 408 bp: 0.458 -> 0.437; change tracks fragment length, r = 0.81).  With the retrain, NA19776 is 0.453
  (-0.005); the worst person is -0.007, nobody loses more than 0.01, average -0.0004.  **The NA19776-type drop is
  fixed.**  (R_MAX 4 side arm: worst -0.015.)
- Lower depth: +0.007 at 20x, +0.002 at 15x, -0.004 at 10x, **-0.009 at 5x** (long repeats, 300-999 and >= 1,000
  bp, -0.01).  Same small cost as on the 26 interval-group people, so it is real, not chance.

*Held-back platforms and the section 5 copies*, all repeats (0 bp and 1-24 bp groups in brackets):

| Sample | shipped | adjusted only | **ADJ** |
|---|---|---|---|
| C0 HG005 Google PCR-free 30x | 0.360 (-0.68 / 0.06) | 0.395 (-0.08 / 0.09) | 0.378 (-0.53 / 0.02) |
| C1 HG005 Google PCR-plus | 0.222 (-2.98 / -0.32) | 0.239 | **0.289 (-0.56 / -0.01)** |
| C2 HG005 HiSeq X PCR-free | 0.135 (-5.31 / -0.68) | 0.177 | **0.222 (-0.29 / 0.07)** |
| C3 HG005 HiSeq X PCR-plus | 0.053 (-1.21 / -0.09) | 0.066 | **0.077 (0.00 / 0.05)** |
| D HG002 Ultima (single-end, nothing adjusted) | -1.48 | -1.48 | -1.41 |
| E HG005 Element | -0.359 | -0.367 | **-0.319** |
| F HG002 MGI | -0.807 | -0.787 | **-0.701** |
| HG002 / HG005 Element standard | -0.326 / -0.358 | -0.328 / -0.363 | -0.281 / -0.318 |
| HG002 / HG005 Element long insert | -1.17 / -1.14 | **-0.65 / -0.57** | **-0.67 / -0.57** |
| HG002 / HG005 Google PCR-free 25x | 0.354 / 0.304 | 0.369 / 0.343 | 0.357 / 0.340 |
| HG002 / HG005 Google PCR-plus 25x | 0.235 / 0.189 | 0.237 / 0.200 | **0.282 / 0.259** |
| HG002 / HG005 chosen pairs 450 bp (twin 0.336 / 0.255) | 0.214 / 0.087 | 0.289 / 0.176 | 0.283 / 0.169 |
| HG002 / HG005 chosen pairs 520 bp (twin 0.281 / 0.183) | 0.066 / -0.081 | 0.139 / 0.003 | 0.137 / 0.000 |

**Reading, in short:**
1. The retrain keeps the 52 test people as good as shipped at full depth (0.532 = 0.532; 0 bp group +0.014) and
   removes the small loss the adjustment alone caused for short-fragment people like NA19776.
2. It keeps every gain the adjustment alone gave (long insert halved, 450/520 bp copies recover 40-50% of their
   loss) and adds a large gain at the stable repeats on other-lab data: the 0 bp group on C1 -2.98 -> -0.56, C2
   -5.31 -> -0.29, C3 -1.21 -> 0.00, E -1.19 -> -0.67, F -1.84 -> -0.59; the 1-24 bp group turns positive on C2, C3.
   All seven held-back sets improve (all repeats +0.02 to +0.11).
3. Costs: -0.009 at 5x (-0.004 at 10x) on the test people, in the long-repeat groups; on the Google PCR-free
   samples (A0, C0, HG002 25x) the "adjusted only" version is a little better than the retrain at the 0 bp group.
4. Versus round 1's "drop the fragment signals" (`drop_abs+frag`, same harness, same test people): that arm scored
   test full 0.529, C0 0.418, C1 0.331, C2 0.153, C3 0.018, E -0.302, F -0.790 and *helped* lower depth (it also
   dropped the absolute-depth signals).  ADJ keeps the fragment information instead of throwing it away: better on
   C2, C3, F and the full-depth test people, worse on C0, C1, E.  The two are not exclusive.
5. R_MAX 4 side arm (`fragADJ`): similar overall (test full 0.532; C1 0.309, C2 0.190, C3 0.041; 5x 0.184).
Nothing shipped.  Open: the 5x cost (could combine with round 2's thinned copies), repeats >= 700 bp on the long
insert library (step 2c point c).

---

### 10b. Signal fixes from the tool review (started 2027-01-02)

**Your decision (2027-01-02):** go ahead with all five improvements (1 refinement, 2, 3, 4, 5 of
`docs/tool_methods_review.md` as explained in chat), run every analysis without waiting to be asked, report
progress on each.  Same testing route for each: (a) apply to the saved signals and re-score with the shipped models,
per spread group; (b) if it helps, retrain (new model folder, not shipped) and check the Google, PCR-plus, Element,
read-length and error copies improve and the 52 test people do not get worse.  Each fix alone first, then combined.

| # | Fix | Status |
|---|---|---|
| 1r | Crossing-pair count: expected count from the person's own first-pass length (not the panel average) | stage (a) done: no gain over 10a's panel-length fix (+-0.01); not retrained.  Found on the way: the count factor must be capped (2) for narrow libraries |
| 2 | Crossing-pair lengths measured against the sample's own fragment spread | stage (a) done: helps other labs' 0-24 bp groups; stage (b) retrain `sfLEN` (= fragADJ2 + fix 2): +0.01 overall over fragADJ2, +0.1-0.4 in 0-24 bp for Google data, test people unchanged; keep (not shipped) |
| 3 | Per-sample read-loss factor from stable repeats, incl. reads inside (differs from the 2026-12-23 self-calibration, which corrected depth only, only beyond a tolerance, no retraining) | stage (a) done: worse on every other-lab dataset (-0.02 to -0.09) though it halves the average under-call; dropped, not retrained |
| 4 | Error-tolerant "read inside the repeat" test (ExpansionHunter-style weighted match) | kcov rule 2-3x more stable to errors and on HiSeq X; ExpansionHunter's rule unsuitable; step 3 retrain (`irr_kcovq85`): small gains at >=1000 bp and on HiSeq 2500/Ultima 100-999 bp, but PCR-plus at 0-24 bp gets much worse (error 1.9 -> 4.8 bp), MGI worse; **not adopted** |
| 5 | Read length built into the reads-inside count | stage (a) done: big win for shorter reads (100 bases -0.59 -> +0.05; HiSeq 2500 2x126 +0.23); hurts reads longer than 150; no retrain needed (training is all 150); with sfLEN the best arm on nearly every dataset; keep for reads < 150 |

Details and results of each fix go under its own heading below.

#### 10b-1r / 2 / 3 / 5 (saved signals; `validation/signal_fixes/`)

**Stage (a) test list (written 2027-01-02, before the runs).**  Shipped models, no retraining; the saved read
signals of each sample are changed, then the shipped models are re-run exactly as vntrlen does
(`stage_a.py`; formulas in `fixes.py`).
- **Fix 1r** (own length): 10a's count adjustment used the panel's average length for every person.  Now: run the
  model once, take each repeat's own estimate (allele bp = estimate x bp per unit / 2, capped at 500 bp), adjust the
  crossing-pair count and shift with it, re-run; repeat 3 times and check the calls settle.  Compared with 10a's
  "count + shift" (called fix 1 below).
- **Fix 2** (crossing pairs' lengths): only per-repeat summaries are stored, not the pairs.  So each repeat gets one
  map: "a crossing pair at the q-th position of this library's crossing fragments -> the q-th position of the
  training library's", where "crossing fragments" = fragments long enough to cross a repeat of that length (longer
  fragments more likely).  Applied to the middle, 10th and 90th percentile, spread (MAD), shift, largest gap and
  the two-allele split (`pa_*`).  Limits: one map for both alleles; panel length; above ~700 bp the geometry fails.
- **Fix 3** (read loss from the ~18,000 stable repeats, "rulers"): for reads inside (`irr_count_norm`,
  `anchored_irr_count_norm`, `irr_frac`, `partial_repeat_frac`) and depth (`array_depth_d20_norm`, all 16
  `depth_ratio_*`), the sample's median ratio to the 212 training people at the rulers, per bin of GC (4) x motif
  length (4) [x repeat length (3)]; each repeat's signals are divided by its bin's factor (full gap, no tolerance;
  rulers corrected with the other chromosome half's factors).  New training reference
  `work/signal_fixes/ruler_ref.parquet` (the shipped one holds only two signals).  **Different from the 2026-12-23
  self-calibration**, which did not help: that one corrected depth and fragment-shift only, removed only the part
  of the gap beyond a tolerance (so small gaps like PCR-plus's 4-7% were left alone), and binned by GC or by length
  separately.  Fix 3 adds the reads-inside signals (where step 1b found the real PCR-plus damage), corrects the full
  gap, and bins GC and motif length together.
- **Fix 5** (read length): a read of length r counts as "inside" when >= 80% of it is in the repeat, so per base of
  depth the count is about (L - 0.6 r)/r.  The count is turned into the length it implies and back into the count
  a 150-base read would give; `anchored_irr_count_norm` follows the same ratio; `irr_frac` and
  `partial_repeat_frac` by their expected shares.  Nothing is fitted (0.6 comes from vntrlen's 80% rule).
  Checked first against the cut copies (below).
- **Combined:** 5, then 3, then the own-length loop with the count and fix 2's lengths.
- **Samples.**  Design (settings chosen only here): 26 interval-group people (full depth), Google HG002 A0-A3, HiSeq
  2500 G.  Held back (scored once settings are fixed): 52 test people (full depth), C0-C3, D, E, F; HG002/HG005
  Element standard and long insert, Google PCR-free and PCR-plus 25x, PCR rebuilds (`pcr_frag/gc/both`),
  chosen-pairs 280-520 bp and twins, read-length copies (126/100/75 same depth and same fragments; W2 250 and cut
  150), error copies that exist (`err_*`; the rest are still being made).  Fragment histograms: each dataset's own
  (`fraghist_all`), else the training histogram rescaled to its middle length.
- **Design choices to make:** fix 3 bins with or without repeat length; number of own-length iterations.
- **Output:** `src/VNTR_Benchmark/figures/signal_fixes_stage_a*.tsv` (new), per spread group and all.

**Fix 5 check first (2027-01-02; `check5.py`, `signal_fix5_check.tsv`).**  Does the read-length rule predict how
the reads-inside count changes on the cut copies (same depth)?  Change in `irr_count_norm`, observed / predicted /
left after the conversion (1.00 = fixed), by the person's true repeat length (HG002; HG005 within ~0.1):

| Copy vs 150 bases | 100-150 bp | 150-200 | 200-300 | 300-500 | 500-1000 | >=1000 |
|---|---|---|---|---|---|---|
| 126 bases | 1.70 / 2.28 / 1.15 | 1.36 / 1.39 / **1.00** | 1.37 / 1.30 / 1.09 | 1.37 / 1.25 / 1.11 | 1.77 / 1.22 / 1.47 | 1.25 / 1.20 / 1.04 |
| 100 bases | 2.65 / 3.84 / 1.17 | 2.01 / 2.03 / **1.06** | 1.83 / 1.78 / 1.11 | 1.78 / 1.65 / 1.10 | 1.68 / 1.58 / 1.08 | 1.73 / 1.52 / 1.14 |
| 75 bases | 4.63 / 6.32 / 1.42 | 3.32 / 3.06 / 1.24 | 3.19 / 2.57 / 1.43 | 2.82 / 2.30 / 1.27 | 2.52 / 2.15 / 1.19 | 3.95 / 2.05 / 1.96 |
| W2: cut 150 vs 250 bases | 12.1 / - / 1.10 | 6.1 / - / 0.98 | 3.11 / 2.69 / 1.21 | 2.38 / 2.08 / 1.08 | 2.00 / 1.85 / 1.06 | 1.79 / 1.72 / 1.03 |

- The simple rule predicts the change well from 150 bp up (within ~5-20%), with no setting fitted.  The conversion
  removes most of it: what is left is x1.0-1.15 for 126 and 100 bases, x1.2-1.4 for 75 bases.
- The shares convert better still: `irr_frac` left at x0.96-1.09 and `partial_repeat_frac` at x0.9-1.0 for repeats
  of 150-1,000 bp (all copies).
- Where it does not work: repeats under ~100 bp (no read can be 80% inside, yet counts rise x1.4-7.6 with shorter
  reads: reads partly in a repeat-like flank pass the rule); and for 250-base reads, repeats shorter than ~200 bp
  (nothing is inside a 250-base read there, so there is nothing to convert).  `anchored_irr_count_norm` follows
  the count only roughly (x0.65-1.4 left).

**Stage (a) results (2027-01-02; shipped models, no retraining; `stage_a.py`, `signal_fixes_stage_a.tsv` and
`_summary.tsv`).**  All numbers: change in improvement over guessing vs the shipped models (+ = better), per spread
group; "all" also shows the shipped level in brackets.  Samples of the two people are averaged.  (In the 0 bp group
guessing is almost perfect, so small changes in calls give large swings there.)

*In one line:* **read length (fix 5) is the big win: reads cut to 100 bases go from -0.59 to +0.05, HiSeq 2500
2x126 from -0.75 to -0.52; crossing-pair lengths (fix 2) mostly help the 0-24 bp groups of other labs; own
length (fix 1r) adds nothing over 10a's fix; the ruler read-loss factor (fix 3) makes things worse, like the
December self-calibration.  Combined: better or equal on every dataset except the 323-base single-end one, the
52 test people unchanged.**

*Design choices made on the design set only (interval group, A0-A3, G) before the rest was read:*
- **Count factor cap 2** (new; not in the test list).  For the narrow HiSeq X libraries (A2: 10th-90th percentile
  fragment 238-388 bp) almost no fragment can cross a 300-500 bp repeat, so the factor G_ref/G_sample explodes
  (15 at 300 bp, 10^7 at 500 bp) and A2 fell from 0.05 to -0.36.  Upper cap 2 / 3 / 5 on design data: mean 0.052 /
  0.048 / 0.040 (uncapped -0.004); cap 2 chosen.  It changes nothing for A0, A1, G.  (The fragment-fix agent found
  the same and chose the same limit for fragADJ2, with a slightly different form: it stops L* where the factor
  reaches 2.)  All "fix 1" numbers below use the cap.
- **Own-length loop: 2 rounds.**  The calls settle fast: after round 1 the median repeat moves 0.14 units, after
  round 2 0.011, after round 3 0.007 (Element long insert: 1.48 -> 0.14 -> 0.04).  Round 2 scored best on design.
- **Fix 3 without `anchored_irr_count_norm`, bins GC x motif length.**  The first try (all signals) lost 0.02-0.19
  even on interval-group people: the sparse anchored count gave unstable factors (x0.13 to x1.3 for one person).
  Without it, GC x motif length and GC x motif x length were equal; the simpler one was kept.  It still lost on
  every design platform (below), so **fix 3 is left out of the combination.**

**Fix 1 (10a's count + shift, panel length, capped), for reference:**

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | 0 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| A0 Google NovaSeq PCR-free (design) | +0.36 | +0.06 | +0.16 | +0.12 | +0.01 | -0.03 | +0.01 (0.40) |
| A2 Google HiSeq X PCR-free (design) | +0.20 | +0.10 | +0.18 | +0.13 | +0.05 | +0.02 | +0.05 (0.05) |
| G HiSeq 2500 2x126 (design) | +1.06 | +0.21 | +0.11 | +0.47 | +0.11 | -0.01 | +0.08 (-0.75) |
| 52 test people (held) | 0 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| C0-C3 HG005 Google (held, mean) | +0.40 | +0.04 | +0.10 | +0.10 | +0.03 | 0 | +0.03 (0.19) |
| Element long insert | +2.05 | +0.65 | +1.05 | +2.25 | +0.86 | +0.08 | +0.55 (-1.16) |
| Google PCR-free 25x | +0.37 | +0.04 | +0.13 | +0.11 | +0.01 | 0 | +0.03 (0.33) |
| chosen pairs 450/520 bp | +0.26 | +0.06 | +0.24 | +0.33 | +0.10 | +0.01 | +0.08 (0.07) |
| reads cut to 75 | +0.36 | +0.03 | -0.02 | 0 | 0 | +0.02 | +0.01 (-1.49) |

**Fix 1r (own first-pass length instead of the panel average), change vs fix 1:**

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| A0 Google NovaSeq PCR-free (design) | 0 | 0 | 0 | -0.01 | 0 | +0.02 | +0.01 |
| A3 Google HiSeq X PCR-plus (design) | +0.01 | 0 | +0.01 | +0.02 | +0.01 | 0 | +0.01 |
| G HiSeq 2500 2x126 (design) | -0.04 | 0 | +0.02 | -0.04 | -0.01 | +0.02 | +0.01 |
| 52 test people (held) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| C0-C3 HG005 Google (held, mean) | 0 | 0 | 0 | -0.01 | 0 | 0 | 0 |
| Element long insert | -0.10 | 0 | -0.01 | -0.07 | -0.02 | +0.01 | -0.01 |
| Google PCR-free 25x | -0.01 | 0 | -0.01 | -0.01 | 0 | +0.02 | +0.01 |
| chosen pairs 450/520 bp | +0.01 | 0 | -0.01 | -0.02 | 0 | +0.01 | 0 |
| reads cut to 75 | 0 | -0.01 | -0.03 | -0.09 | -0.05 | -0.01 | -0.03 |

- No gain: +-0.01 overall everywhere; slightly better for >= 1000 bp, slightly worse for 100-999 bp with short reads
  and for the long insert's 0 bp group.  Only the worst test person (NA19776, fragments 404 bp) loses half as much
  (-0.011 vs -0.022).  **Not worth a retrain** (it would also need a first-pass call for every training person).

**Fix 2 (crossing pairs' lengths quantile-mapped to the training fragment spread; count untouched):**

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | 0 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| A0 Google NovaSeq PCR-free (design) | +0.44 | +0.05 | +0.15 | +0.09 | +0.02 | 0 | +0.03 (0.40) |
| A1 Google NovaSeq PCR-plus (design) | +1.73 | +0.39 | +0.04 | -0.04 | 0 | -0.01 | +0.02 (0.27) |
| A2 Google HiSeq X PCR-free (design) | +3.07 | +0.73 | +0.22 | +0.05 | +0.01 | 0 | +0.08 (0.05) |
| 52 test people (held) | -0.01 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| C0-C3 HG005 Google (held, mean) | +2.35 | +0.33 | +0.10 | +0.03 | 0 | 0 | +0.03 (0.19) |
| F MGI (held) | +1.25 | +0.26 | +0.08 | +0.03 | +0.01 | 0 | +0.03 (-0.81) |
| Element long insert | -0.14 | +0.28 | +0.18 | +0.10 | 0 | 0 | +0.03 (-1.16) |
| Google PCR-plus 25x | +0.81 | +0.21 | +0.05 | -0.03 | -0.01 | 0 | +0.01 (0.21) |
| chosen pairs 450/520 bp | +0.19 | +0.03 | +0.18 | +0.16 | +0.03 | +0.02 | +0.05 (0.07) |

- Helps mainly the 0-24 bp groups of other-lab data, a lot where the spread is very different from training
  (PCR-plus, HiSeq X, MGI: +0.4 to +3 in the 0 bp group); little above 100 bp.  Nothing changes for the 52 test
  people (-0.001 on average, worst -0.003).  With fix 1 it adds up (see combined).  **Worth a retrain.**

**Fix 3 (ruler read-loss factor), first try with all signals:**

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | -0.01 | -0.01 | -0.01 | -0.03 | -0.04 | -0.10 | -0.07 (0.53) |
| A0 Google NovaSeq PCR-free (design) | -0.04 | -0.01 | -0.04 | -0.07 | -0.11 | -0.26 | -0.18 (0.40) |
| A1 Google NovaSeq PCR-plus (design) | -0.06 | -0.05 | -0.05 | -0.06 | -0.10 | -0.02 | -0.04 (0.27) |
| 52 test people (held) | -0.02 | -0.01 | -0.02 | -0.03 | -0.04 | -0.13 | -0.09 (0.53) |
| Google PCR-plus 25x | +0.07 | -0.01 | -0.05 | -0.11 | -0.11 | -0.12 | -0.11 (0.21) |
| reads cut to 100 | +0.12 | +0.01 | +0.35 | +0.71 | +0.72 | +0.49 | +0.53 (-0.59) |
| error copies (all) | -0.11 | 0 | -0.05 | -0.14 | -0.18 | -0.23 | -0.19 (0.35) |

**Fix 3 without the anchored count (the version kept):**

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | 0 | -0.01 | -0.01 | -0.01 | -0.01 | 0 | 0 (0.53) |
| A0 Google NovaSeq PCR-free (design) | -0.01 | -0.02 | -0.02 | -0.04 | -0.07 | -0.03 | -0.04 (0.40) |
| A1 Google NovaSeq PCR-plus (design) | -0.06 | -0.05 | -0.05 | -0.04 | -0.08 | 0 | -0.03 (0.27) |
| G HiSeq 2500 2x126 (design) | +0.77 | +0.05 | +0.12 | +0.15 | 0 | -0.20 | -0.09 (-0.75) |
| 52 test people (held) | -0.01 | -0.01 | -0.01 | -0.01 | -0.01 | 0 | -0.01 (0.53) |
| C0-C3 HG005 Google (held, mean) | -0.13 | -0.04 | -0.04 | -0.07 | -0.07 | -0.01 | -0.03 (0.19) |
| D single-end (held) | -0.69 | -0.15 | -1.34 | -2.90 | -2.38 | -0.68 | -1.27 (-1.48) |
| Google PCR-plus 25x | +0.05 | -0.01 | -0.04 | -0.08 | -0.09 | -0.01 | -0.04 (0.21) |
| reads cut to 100 | +0.09 | +0.01 | +0.35 | +0.72 | +0.73 | +0.56 | +0.57 (-0.59) |
| W2 250-base reads | -0.85 | -0.12 | -0.29 | -0.58 | -0.35 | -0.01 | -0.17 (-0.81) |
| error copies (all) | -0.11 | 0 | -0.05 | -0.10 | -0.14 | -0.05 | -0.07 (0.35) |

- The rulers do see the read loss: reads inside x0.92 for PCR-plus, x0.95 for Google PCR-free, x0.88 for the
  heaviest error copy; depth x0.96-0.98.  And dividing by it does remove about half of the average under-call
  (A1 300-999 bp: -0.80 -> -0.35 units; >= 1000 bp: -8.7 -> -5.9).  But the score gets worse: the loss is not the
  same at every repeat, so raising all of them adds more scatter than it removes bias.
- It helps only the read-length copies (shorter reads give more reads inside at every repeat, a uniform change
  the rulers measure well), and fix 5 does that job better and without rulers.
- **What is different from the 2026-12-23 self-calibration, and why both fail:** that one corrected depth and the
  fragment shift beyond a tolerance; this one the full gap, reads inside too, GC x motif bins.  Both assume one
  factor per bin fits every repeat; at the repeats that matter it does not.  **Not worth a retrain.**

**Fix 5 (reads-inside counts converted to 150-base reads):**

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | 0 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| G HiSeq 2500 2x126 (design) | +0.35 | +0.01 | +0.10 | +0.21 | +0.34 | +0.22 | +0.23 (-0.75) |
| 52 test people (held) | 0 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| D single-end (held) | +0.10 | -0.10 | -0.28 | -0.31 | -0.32 | -0.12 | -0.19 (-1.48) |
| reads cut to 126 (same depth) | +0.24 | -0.01 | +0.13 | +0.29 | +0.33 | +0.15 | +0.20 (0.04) |
| reads cut to 100 | -0.01 | -0.02 | +0.41 | +0.83 | +0.93 | +0.59 | +0.64 (-0.59) |
| reads cut to 75 | -0.45 | -0.07 | +0.84 | +1.62 | +1.60 | +1.24 | +1.27 (-1.49) |
| W2 250-base reads | -0.16 | -0.05 | +0.06 | +0.25 | +0.19 | -0.07 | +0.02 (-0.81) |

- Big gains for shorter reads, largest in 25-999 bp (100 bases: +0.41 to +0.93; 75: +0.84 to +1.62); HiSeq 2500
  2x126 (G) +0.23.  No change for 150/151-base data.
- **Longer reads do not convert well:** W2 (250 bases) +0.25 at 100-299 bp but -0.16 at 0 bp; D (single-end, 323
  bases) -0.19 to -0.32 in most groups.  As the check above showed, a read longer than the repeat cannot be
  "inside", so nothing is there to convert.  Section 4's advice stands for long reads: cut them to 150 first.
- Training people all have 150-base reads, so fix 5 changes nothing in training: **no retrain needed; apply it
  at calling time, for reads shorter than 150.**

**Combined (fix 5, then the own-length loop with the capped count and fix 2's lengths; no fix 3):**

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | -0.01 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| A0 Google NovaSeq PCR-free (design) | +0.45 | +0.09 | +0.17 | +0.12 | +0.01 | 0 | +0.03 (0.40) |
| A1 Google NovaSeq PCR-plus (design) | +1.80 | +0.41 | +0.12 | +0.04 | +0.02 | +0.01 | +0.05 (0.27) |
| A2 Google HiSeq X PCR-free (design) | +3.20 | +0.82 | +0.34 | +0.16 | +0.06 | +0.02 | +0.12 (0.05) |
| A3 Google HiSeq X PCR-plus (design) | 0 | -0.06 | +0.03 | +0.03 | +0.02 | -0.01 | 0 (0.13) |
| G HiSeq 2500 2x126 (design) | +1.64 | +0.29 | +0.40 | +0.80 | +0.47 | +0.24 | +0.36 (-0.75) |
| 52 test people (held) | -0.01 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| C0-C3 HG005 Google (held, mean) | +2.46 | +0.35 | +0.16 | +0.11 | +0.03 | 0 | +0.05 (0.19) |
| D single-end (held) | +0.10 | -0.10 | -0.28 | -0.31 | -0.32 | -0.12 | -0.19 (-1.48) |
| E Element (held) | +0.37 | +0.09 | +0.03 | +0.02 | +0.02 | -0.01 | 0 (-0.36) |
| F MGI (held) | +1.39 | +0.27 | +0.14 | +0.08 | +0.03 | 0 | +0.04 (-0.81) |
| Element long insert | +2.02 | +0.79 | +1.13 | +2.25 | +0.85 | +0.10 | +0.57 (-1.16) |
| Element standard | +0.09 | -0.01 | 0 | +0.02 | +0.01 | -0.01 | 0 (-0.34) |
| Google PCR-free 25x | +0.44 | +0.07 | +0.14 | +0.10 | +0.01 | +0.02 | +0.04 (0.33) |
| Google PCR-plus 25x | +0.87 | +0.20 | +0.09 | +0.03 | +0.02 | 0 | +0.03 (0.21) |
| chosen pairs 450/520 bp | +0.27 | +0.09 | +0.27 | +0.32 | +0.10 | +0.03 | +0.09 (0.07) |
| reads cut to 126 (same depth) | +0.68 | +0.07 | +0.32 | +0.43 | +0.34 | +0.18 | +0.24 (0.04) |
| reads cut to 100 | +0.52 | +0.11 | +0.60 | +1.00 | +0.92 | +0.62 | +0.70 (-0.59) |
| reads cut to 75 | +0.32 | +0.09 | +1.02 | +1.76 | +1.58 | +1.26 | +1.31 (-1.49) |
| W2 250-base reads | -0.16 | -0.03 | +0.08 | +0.25 | +0.18 | -0.07 | +0.02 (-0.81) |
| error copies (all) | +0.31 | +0.08 | +0.15 | +0.10 | +0.02 | +0.02 | +0.04 (0.35) |

- Better or equal on every dataset but D (the 323-base single-end one, from fix 5).  The 52 test people: -0.001
  on average, worst NA19776 -0.010 (fix 1 alone -0.022).
- What stays bad: Element standard (-0.34) and long insert (-0.59 after the fix), MGI (-0.77), HiSeq 2500 (-0.39)
  and the >= 1000 bp groups, which no fix here reaches.

**Verdicts for stage (b):** fix 2 -> retrain (on top of the fragment agent's fragADJ2); fix 5 -> no retrain
needed, applied at calling time; fix 1r and fix 3 -> no retrain.

**Stage (b) test list (written 2027-01-02, before the run).**  Experimental retrain, nothing shipped
(`stage_b.py`; same retrain code, split, settings and interval calibration as 10a's `fragment_retrain.py`).
- **Arm `sfLEN`** = the fragment agent's `fragADJ2` (crossing-pair count on the training fragment scale, cap 2; its
  code imported unchanged) + fix 2 (the crossing pairs' lengths quantile-mapped, replacing fragADJ2's shift), for
  the 212 training people, the 26 interval-group people (interval calibration) and every scored sample.  Model
  folder `validation/work/robust_retrain/home/models/52ec291b8f70/sfLEN/`.
- **Scored with the stage (a) harness** on the same samples (design first, then held back), per spread group:
  shipped; `fragR0` (retrain, no adjustment); `fragADJ2` (the fragment agent's main arm); `sfLEN`; each also with
  fix 5 at calling time (`+5`), and fragADJ2 / sfLEN also with the own-length loop (`+5+1r`).
- Success: sfLEN at least as good as fragADJ2 on the 52 test people, and better on the other-lab data.

**Stage (b) results (2027-01-02; `stage_b.py`, `signal_fixes_stage_b.tsv` and `_summary.tsv`).**  Retrain
`sfLEN` built in 19 min.  Check first: `fragR0` (retrain, no adjustment) gives exactly the shipped scores on
every sample, so differences below come from the fixes, not from retraining.

*In one line:* **retraining with fix 2 adds a little over fragADJ2 (+0.01 overall; +0.1 to +0.4 in the 0 and 1-24 bp
groups of Google and other-lab data); with fix 5 at calling time it is the best arm on nearly every dataset; the
52 test people stay unchanged (mean -0.001, worst -0.008).**

sfLEN minus fragADJ2 (what fix 2 adds after retraining):

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | -0.01 | 0 | 0 | 0 | 0 | 0 | 0 |
| A0 Google NovaSeq PCR-free (design) | +0.41 | +0.11 | +0.04 | +0.02 | 0 | 0 | +0.01 |
| A1 Google NovaSeq PCR-plus (design) | +0.26 | +0.07 | +0.05 | +0.02 | +0.01 | 0 | +0.01 |
| A2 Google HiSeq X PCR-free (design) | +0.10 | +0.03 | 0 | -0.01 | 0 | 0 | 0 |
| A3 Google HiSeq X PCR-plus (design) | -0.01 | 0 | 0 | 0 | +0.01 | 0 | 0 |
| G HiSeq 2500 2x126 (design) | -0.12 | -0.02 | +0.03 | +0.02 | +0.06 | +0.03 | +0.03 |
| 52 test people (held) | -0.01 | 0 | 0 | 0 | 0 | 0 | 0 |
| C0-C3 HG005 Google (held, mean) | +0.28 | +0.08 | +0.03 | +0.02 | 0 | 0 | +0.01 |
| D single-end (held) | -0.89 | -0.01 | +0.22 | -0.10 | -0.27 | -0.11 | -0.12 |
| E Element (held) | -0.01 | 0 | -0.01 | +0.01 | +0.01 | -0.01 | 0 |
| F MGI (held) | +0.09 | +0.12 | -0.02 | +0.06 | -0.03 | -0.02 | -0.01 |
| Element long insert | -0.38 | +0.19 | -0.01 | +0.02 | +0.03 | 0 | +0.01 |
| Element standard | 0 | -0.01 | -0.01 | +0.01 | +0.01 | 0 | 0 |
| Google PCR-free 25x | +0.29 | +0.08 | +0.03 | +0.02 | 0 | -0.01 | 0 |
| Google PCR-plus 25x | +0.14 | +0.05 | +0.03 | +0.01 | +0.01 | -0.01 | 0 |
| chosen pairs 450/520 bp | -0.03 | +0.04 | +0.03 | +0.01 | 0 | 0 | +0.01 |
| reads cut to 126 (same depth) | +0.29 | +0.08 | +0.04 | +0.02 | +0.02 | -0.02 | +0.01 |
| reads cut to 100 | +0.30 | +0.06 | +0.01 | 0 | +0.02 | 0 | +0.01 |
| reads cut to 75 | +0.32 | +0.08 | -0.01 | -0.01 | +0.02 | 0 | +0.01 |
| W2 250-base reads | -0.03 | 0 | -0.09 | +0.01 | 0 | -0.01 | -0.01 |
| error copies (all) | +0.29 | +0.08 | +0.05 | +0.02 | +0.01 | -0.01 | +0.01 |

- Gains are in 0-24 bp for Google (A0, C0-C3, 25x copies, error copies, cut-read copies).  Losses: the long insert's
  0 bp group (-0.38, but +0.19 at 1-24) and D (single-end; no crossing pairs, so the difference is the retrained
  single-end models themselves: -0.12).
- Compared with applying fix 1+2 to the shipped models (stage a), the retrain gives about the same: on the design
  data A0 0.417 vs 0.418, A1 0.327 vs 0.314, A2 0.143 vs 0.169, G -0.66 vs -0.66.

**sfLEN + fix 5 at calling time, change vs shipped (the best arm):**

| Samples | 0 | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 26 interval-group people (design) | 0 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| A0 Google NovaSeq PCR-free (design) | +0.48 | +0.07 | +0.17 | +0.13 | 0 | -0.03 | +0.01 (0.40) |
| A1 Google NovaSeq PCR-plus (design) | +1.76 | +0.41 | +0.13 | +0.05 | +0.04 | +0.02 | +0.06 (0.27) |
| A2 Google HiSeq X PCR-free (design) | +3.16 | +0.78 | +0.29 | +0.11 | +0.03 | 0 | +0.09 (0.05) |
| A3 Google HiSeq X PCR-plus (design) | -0.01 | -0.04 | +0.04 | +0.04 | +0.03 | -0.01 | 0 (0.13) |
| G HiSeq 2500 2x126 (design) | +1.49 | +0.14 | +0.42 | +0.86 | +0.50 | +0.24 | +0.37 (-0.75) |
| 52 test people (held) | +0.01 | 0 | 0 | 0 | 0 | 0 | 0 (0.53) |
| C0-C3 HG005 Google (held, mean) | +2.47 | +0.37 | +0.17 | +0.11 | +0.03 | +0.01 | +0.06 (0.19) |
| D single-end (held) | +2.85 | -0.31 | -0.33 | -0.45 | -0.45 | -0.17 | -0.25 (-1.48) |
| E Element (held) | +0.51 | +0.15 | +0.07 | +0.06 | +0.07 | +0.01 | +0.04 (-0.36) |
| F MGI (held) | +1.35 | +0.31 | +0.17 | +0.16 | +0.09 | +0.05 | +0.10 (-0.81) |
| Element long insert | +1.05 | +0.39 | +1.04 | +2.24 | +0.86 | +0.11 | +0.55 (-1.16) |
| Element standard | +0.27 | +0.02 | +0.04 | +0.07 | +0.07 | +0.03 | +0.05 (-0.34) |
| Google PCR-free 25x | +0.38 | +0.07 | +0.13 | +0.11 | +0.01 | -0.01 | +0.02 (0.33) |
| Google PCR-plus 25x | +0.87 | +0.23 | +0.12 | +0.06 | +0.05 | +0.04 | +0.06 (0.21) |
| chosen pairs 450/520 bp | +0.22 | +0.09 | +0.26 | +0.34 | +0.11 | +0.01 | +0.08 (0.07) |
| reads cut to 126 (same depth) | +0.64 | +0.05 | +0.33 | +0.46 | +0.35 | +0.16 | +0.24 (0.04) |
| reads cut to 100 | +0.57 | +0.09 | +0.62 | +1.05 | +0.95 | +0.60 | +0.70 (-0.59) |
| reads cut to 75 | +0.40 | +0.07 | +1.03 | +1.85 | +1.63 | +1.26 | +1.33 (-1.49) |
| W2 250-base reads | -0.20 | -0.05 | +0.03 | +0.29 | +0.25 | -0.03 | +0.06 (-0.81) |
| error copies (all) | +0.28 | +0.07 | +0.16 | +0.11 | +0.02 | -0.01 | +0.02 (0.35) |

- Better than shipped everywhere except D (single-end 323-base reads: fix 5 should not be applied to reads longer
  than 150) and the 0-24 bp groups of W2 (250 bases) and A3 (-0.01 to -0.05).
- Adding the own-length loop (`sfLEN+5+1r`) changes nothing (+-0.01; table in the TSV).
- Still bad: Element long insert -0.61, MGI -0.71, HiSeq 2500 -0.38, Element standard -0.29, and the >= 1000 bp groups.

**Verdicts:** fix 2 -> keep (in sfLEN; small, consistent gain, no cost to the test people); fix 5 -> keep, at calling
time, for reads shorter than 150 only; fix 1r -> drop; fix 3 -> drop.  Nothing shipped.

#### 10b-4 (error-tolerant in-repeat reads; `validation/irr_rule/`)

**What ExpansionHunter actually does** (checked in its source, master `dc477e1`):
`ehunter/core/WeightedPurityCalculator.cpp` lays the read against the motif repeated in step (every rotation of
the motif and of its reverse complement; no gaps allowed) and adds per base: +1 for a match, +0.5 for a mismatch
whose base quality is 20 or lower, -1 for any other mismatch.  The total divided by the read length is the
"weighted purity".  `ehunter/locus/IrrPairFinder.hh` calls a read in-repeat at purity >= 0.90;
`ehunter/core/HtsHelpers.cpp` marks bases with quality <= 20 as low quality.

**Problem for vntrlen:** ExpansionHunter scores one short motif.  Our repeats have up to hundreds of motif
variants of different lengths, and a unit of another length breaks the "in step" lay-out.  So two new rules were
built, both options only (the shipped rule stays the default; `vntrlen/features/irr_rules.py`,
`extract_locus_signals(..., irr_rule=...)`; tests `tests/test_irr_rules.py`; full test suite passes):

- **eh**: ExpansionHunter's rule exactly, best score over the repeat's first 10 motifs.
- **kcov** (our adaptation): keep today's motif 5-mers (they already hold every motif variant), but score
  **bases, not 5-mers**: a base counts if at least one motif 5-mer that contains it is in the read.  One wrong base
  then costs 1 base out of 150 instead of 5 of the 146 5-mers.  Bases that do not count are weighted as
  ExpansionHunter does: quality <= 20 counts 3/4 (its +0.5 on a -1..+1 scale), otherwise 0.

**Speed:** the new scores add about 20 microseconds per read (kcov) and about 100 (eh, only for reads that pass a
cheap 5-mer pre-check).  Counting every rule on one 50x person's repeat reads takes ~5 min on 8 cores.
Check: on the same reads, the counting script's old-rule numbers equal vntrlen's saved `irr_count`,
`partial_repeat_count`, `anchored_irr_count` and motif features exactly (2,017 repeats, 0 differences).

**Step 2 test list** (written 2027-01-02 before the runs; no retraining; `validation/irr_rule/count_irr.py` counts
every rule on the same reads in one pass, `compare.py` scores):

- Rules and cut-offs: old (>= 80% of 5-mers); kcov at 0.80 / 0.85 / 0.90 / 0.95 of bases, also without the
  quality weight at 0.85 / 0.90; eh at ExpansionHunter's 0.90 (and 0.80).
- Pairs of libraries of the same person (same reads where possible):
  - error copies vs their error-free twin (section 8 step 2): `err_sub025`, `err_sub100`, `err_ramp080`,
    `err_hp055`, `err_hp110` vs `err_none`, HG002 (N2) and HG005 (N5).  Note: these copies keep the original base
    qualities, so they test error tolerance only, not the quality weight.
  - noise floor: two different random halves of the same library (N2, N5: seed 1 vs seed 2).
  - PCR-plus vs PCR-free: P2 vs N2, P5 vs N5 (same Google lab, same share of reads).
  - Element vs NovaSeq: ES2 vs N2, ES5 vs N5 (depth-matched); Element long vs standard insert: EL2 vs ES2, EL5 vs ES5.
  - Kept platform copies: A1, A2, A3 vs A0 (HG002); C1, C2, C3 vs C0 (HG005); Ultima D vs A0; Element E vs C0;
    MGI F vs A0; G (HiSeq 2500) vs the same person's 1000 Genomes file (HG00514).
- Per pair and per spread group (0, 1-24, 25-99, 100-299, 300-999, >=1000 bp; "all" extra): in-repeat reads per
  unit of flank depth (the model's `irr_count_norm`):
  - **shift**: middle (median) per-repeat change of the count between the two libraries (%; see the change below);
  - **typical change**: middle per-repeat change (%), on repeats with >= 5 old-rule reads in the twin.
- Does the rule still tell lengths apart: correlation of the count with the long-read length (across repeats, per
  copy; and within each repeat across the 35 training people with local CRAMs).
- **Fairness:** the rule and cut-off are chosen on A0-A3, G and the 35 training people only; the error copies,
  C0-C3, D, E, F, PCR and Element pairs are reported after the choice.
- Success: the chosen rule moves clearly less than the old rule between libraries (error copies, PCR, Element)
  while telling lengths apart at least as well.  Then step 3 (re-count for all training people and retrain).

(results below as they come)

**Change to the measure (06:45, before any held-back pair was looked at):** "shift" is now the middle (median)
per-repeat change, not the change of the total: the total was dominated by a handful of very deep repeats (e.g.
+1,600% in A3's 0 bp group from a few piled-up repeats).  The total is still in the table (`pooled_pct`).

**Step 2 interim results (2027-01-02 06:50; design pairs A1-A3 vs A0 and the N5 error copies)**

Bird's eye: **ExpansionHunter's rule does not suit our repeats** (it keeps only ~20% of the reads the old rule
keeps, because VNTR units vary, and its counts track length much worse: correlation with long-read length 0.59 vs
0.91 on HG005).  **kcov works**: it counts ~30% more reads, tells lengths apart as well as the old rule, and moves
2-3x less with added errors and with real HiSeq X data at long repeats.  It does not fix PCR read loss (that is not
an error problem).

Middle per-repeat change of reads inside, % (old rule / kcov 0.85 with quality weight / kcov 0.85 without / EH 0.90):

| Pair | 0 bp | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| A1 PCR-plus vs A0 | -4.6 / -3.1 / -3.8 / -3.5 | -5.6 / -4.9 / -5.2 / -6.2 | -6.1 / -5.1 / -5.3 / -3.5 | -5.7 / -4.4 / -4.7 / -4.6 | -5.7 / -5.4 / -5.6 / -5.5 | -3.8 / -6.4 / -6.0 / -3.7 | -5.3 / -4.7 / -4.9 / -4.4 |
| A2 HiSeq X vs A0 | 1.5 / 2.4 / 1.7 / 6.4 | 2.2 / 2.0 / 1.7 / 1.9 | 6.1 / 6.1 / 5.3 / 19.8 | 6.3 / 5.8 / 5.7 / 17.0 | 9.4 / 6.1 / 6.7 / 17.9 | **18.7 / 8.8** / 10.8 / 36.4 | 5.5 / 4.6 / 4.5 / 14.3 |
| A3 HiSeq X PCR-plus vs A0 | 2.3 / 2.3 / 1.8 / 9.0 | -1.3 / -2.1 / -1.9 / 0.2 | 2.6 / 0.1 / 0.8 / 18.2 | 2.0 / -0.5 / -0.1 / 14.4 | 3.4 / -1.7 / -0.6 / 12.9 | **16.3 / 5.2** / 7.4 / 33.7 | 2.7 / 0.4 / 0.7 / 12.7 |

Error copies (HG005, same reads, errors added; total change %, old / kcov 0.85):

| Errors added | 0 bp | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 |
|---|---|---|---|---|---|---|
| 0.25% wrong bases | -1.9 / -0.5 | -1.7 / -1.3 | -1.6 / -1.5 | -2.0 / -0.9 | -2.7 / -1.8 | -1.3 / -0.5 |
| 1% wrong bases | -5.7 / -2.1 | -5.2 / -2.1 | -3.8 / -1.9 | -4.4 / -1.5 | -5.4 / -2.8 | -5.8 / -3.1 |

- The quality weight helps on real data (A2/A3 >=1000 bp: 8.8 and 5.2 with it, 10.8 and 7.4 without).
- Cut-off: 0.80 and 0.85 move least; 0.90-0.95 drift back toward the old rule.  Final choice after G and the 35
  training people (length correlation within each repeat).
- The rest (noise floor, PCR, Element, C0-C3, D, E, F, all error copies) is still counting.

**Decision: go to step 3** (the rule is clearly more stable against errors and on the HiSeq X design data, and
costs nothing in telling lengths apart).

**Cut-off chosen (10:55, on design data only, before the held-back pairs were scored): kcov 0.85 with the
quality weight.**  G vs the same person's 1000 Genomes file (middle change, old / kcov 0.80 / 0.85 / 0.90):
0 bp 13 / 8 / 11 / 16%, 1-24 9 / 6 / 8 / 11, 25-99 14 / 9 / 13 / 18, 100-299 18 / 10 / 13 / 17, 300-999 29 / 15 / 18 / 21,
>=1000 **63 / 30 / 32 / 37**.  Within each repeat, across the training people with local CRAMs (23 of 35 counted
so far), correlation of the count with the long-read length, old / 0.80 / 0.85 / 0.90: 0 bp 0.26 / 0.21 / 0.23 / 0.24,
1-24 0.11 / 0.09 / 0.10 / 0.11, 25-99 0.30 / 0.27 / 0.30 / 0.31, 100-299 0.44 / 0.44 / 0.45 / 0.47, 300-999
0.49 / 0.52 / 0.53 / 0.53, >=1000 0.64 / 0.70 / 0.70 / 0.70, all 0.37 / 0.36 / 0.38 / 0.39.  0.80 moves least but
tells people apart worse at stable repeats; 0.90 keeps less of the stability gain (at 0 bp it moves as much as the
old rule or more); 0.85 is the balance.  (The HG005 error copies and HG005 length correlation were looked at early,
while the design data were still counting; they played no part in choosing the cut-off.)

**Step 2 full results (2027-01-02 11:20; all pairs; tables `src/VNTR_Benchmark/figures/irr_rule_stability.tsv`,
`irr_rule_separation.tsv`)**

Bird's eye: **mixed.**  The kcov rule (0.85) moves much less than the old rule with added errors, HiSeq X and
HiSeq 2500 data, PCR-plus and Ultima, and tells lengths apart as well or better.  But it moves **more** on Element
and MGI data at long repeats.  The reason (checked on the reads, below) is that it rescues NovaSeq reads with poor
low-quality tails, which Element and MGI do not have.

Middle per-repeat change of reads inside, %, old rule -> kcov 0.85 (held-back pairs, scored after the choice):

| Pair | 0 bp | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| noise floor: another random half (HG002 / HG005) | -0.3 -> 0.2 / -0.8 -> -0.4 | ~0 | ~0 | ~0 | ~0 | ~0 | ~0 |
| 1% wrong bases (HG002) | -6.2 -> 0.0 | -3.3 -> 0.0 | -5.6 -> -0.1 | -5.2 -> -0.1 | -3.7 -> 0.0 | -3.7 -> 0.0 | -4.7 -> 0.0 |
| 1% wrong bases (HG005) | -5.8 -> 0.0 | -3.1 -> 0.0 | -5.4 -> 0.0 | -5.0 -> 0.0 | -3.5 -> 0.0 | -3.7 -> 0.0 | -4.6 -> 0.0 |
| realistic errors (0.25%, rising, one-letter runs) | 0 -> 0 | 0 -> 0 | 0 -> 0 | 0 -> 0 | -0.6..0.1 -> 0 | -0.6..0.1 -> 0 | 0 -> 0 |
| PCR-plus vs PCR-free, HG002 (P2/N2) | -5.2 -> -3.7 | -6.2 -> -5.2 | -6.4 -> -5.8 | -6.7 -> -5.4 | -5.8 -> -5.8 | -4.8 -> -7.3 | -5.9 -> -5.2 |
| PCR-plus vs PCR-free, HG005 (P5/N5) | -5.4 -> -3.1 | -6.3 -> -4.2 | -8.4 -> -6.2 | -7.5 -> -5.2 | -6.4 -> -6.0 | -6.5 -> -7.5 | -6.7 -> -5.0 |
| C1 PCR-plus vs C0 | -5.1 -> -3.4 | -6.8 -> -4.8 | -8.0 -> -5.6 | -7.9 -> -5.9 | -6.2 -> -5.4 | -6.3 -> -6.8 | -6.7 -> -5.1 |
| C2 HiSeq X vs C0 | 2.7 -> 2.0 | 1.2 -> -0.1 | 5.8 -> 3.7 | 6.8 -> 4.2 | 8.7 -> 4.4 | **14.8 -> 6.5** | 5.4 -> 3.1 |
| C3 HiSeq X PCR-plus vs C0 | 3.5 -> 2.2 | -1.5 -> -3.1 | 3.0 -> -0.5 | 4.2 -> 0.8 | 4.4 -> -0.5 | **18.0 -> 5.9** | 3.6 -> 0.5 |
| D Ultima vs A0 | -74.6 -> -56.1 | -58.7 -> -51.0 | -78.3 -> -67.0 | -77.7 -> -64.8 | -69.8 -> -62.2 | -69.4 -> -69.1 | -72.0 -> -60.3 |
| Element vs NovaSeq, HG002 (ES2/N2) | -3.7 -> -8.2 | -7.4 -> -12.5 | -10.4 -> -17.0 | -7.8 -> -14.8 | -10.5 -> -19.1 | **-10.0 -> -24.2** | -7.5 -> -14.1 |
| Element vs NovaSeq, HG005 (ES5/N5) | -5.9 -> -8.9 | -8.1 -> -13.0 | -12.3 -> -17.6 | -9.2 -> -15.6 | -10.9 -> -19.5 | **-9.9 -> -24.0** | -8.9 -> -14.7 |
| E Element vs C0 | -4.8 -> -8.3 | -7.4 -> -12.2 | -11.1 -> -16.8 | -8.4 -> -15.1 | -8.5 -> -18.4 | **-8.4 -> -21.2** | -7.8 -> -13.8 |
| Element long vs standard insert (HG002 / HG005) | -3.9 -> -0.2 / -0.8 -> 2.6 | -2.3 -> 1.4 / 3.1 -> 4.9 | -0.2 -> 4.7 / 4.2 -> 8.5 | 1.9 -> 5.8 / 6.4 -> 9.0 | 2.4 -> 4.8 / 9.5 -> 10.6 | 4.5 -> 5.8 / 7.7 -> 8.1 | -0.6 -> 3.0 / 3.9 -> 6.3 |
| F MGI vs A0 | -11.1 -> -9.6 | -20.2 -> -21.4 | -24.5 -> -24.8 | -19.4 -> -22.5 | -23.3 -> -28.9 | **-23.2 -> -34.7** | -18.6 -> -20.4 |

- Per-repeat "typical change" is mostly sampling noise: two random halves of one library already differ by 12-13%
  (old) and 10-11% (kcov: it counts more reads, so less noise).
- Within each repeat across all 35 training people with local CRAMs (final; the choice above used 23): old / kcov
  0.85 = 0.23 / 0.20 (0 bp), 0.11 / 0.10, 0.30 / 0.30, 0.45 / 0.46, 0.49 / 0.53, 0.65 / 0.71 (>=1000 bp), all 0.36 /
  0.36.  Same picture as with 23: a little weaker at 0 bp, better from 100 bp up.
- Telling lengths apart, across repeats (mean over every counted read set with long-read truth, Spearman): old / kcov 0.85 = 0.88 /
  0.89 (0 bp), 0.76 / 0.76, 0.93 / 0.92, 0.88 / 0.87, 0.79 / 0.80, 0.68 / 0.72 (>=1000 bp), all 0.91 / 0.91.
- **Why Element and MGI move more** (checked read by read on 40 of the worst and 40 random >=1000 bp repeats, HG002):
  the reads kcov adds but the old rule rejects are, in the NovaSeq file, mostly reads with a long soft-clipped
  low-quality tail (middle: 70 clipped bases, 5-9 uncovered bases at quality <= 20) lying wholly inside the repeat;
  there are 0.3-1.8 of them per old-rule read.  In the Element file they are rare (0.06-0.12 per read) and are simply
  reads reaching a little into the flank.  So the old rule was losing many NovaSeq reads inside long repeats to poor
  read tails; kcov gets them back, and the Element/MGI gap that was partly hidden becomes visible.  The training
  data are NovaSeq too, so a retrain learns kcov counts at NovaSeq's scale; whether the other signals make up for it
  on Element/MGI is what step 3 shows.


**Step 3 cost estimate (written 06:50, before starting):**

- Only the in-repeat columns change (irr_count, irr_frac, irr_count_norm, partial_repeat_*, anchored_irr_*, mc_*:
  14 of the 144 model inputs).  So only the reads overlapping each repeat are read, no flanks (the flank depth used
  for `_norm` is taken from each person's saved signals): `count_multi.py`, one pass per person, full depth and the
  thinned 20/15/10/5x copies at once.  Check: with the old rule it reproduces vntrlen's saved columns exactly.
- Time per 30x person: ~3.5-4 min on 8 cores (CRAM decoding + Python per read).
- 177 training people without a local CRAM: download each public 1000 Genomes CRAM (~15 GB, AWS mirror, ~5-10 min),
  count, delete (no cutting step).  Counting is the bottleneck: ~177 x 4 min = ~12 h on 8 cores; ~2.7 TB downloaded
  in total, at most 3 files (~45 GB) on disk at once.
- Local: 35 training people (~2.3 h), 26 interval-group people x 5 depths (~1.5 h), 52 test people x 5 depths
  (~3.5-4 h): ~7.5 h on 8 cores, run next to the downloads.
- Retrain: ~40 min on the GPU after the fragment retrain (10a) has finished; scoring ~1-2 h.
- Total: ~13-15 h of wall time, mostly counting.  Control: robust_retrain's R0 (every signal, retrained by the
  same code on the same people, old rule).
- (Actual: counting 06:50-17:15, ~10.5 h; retrain 13 min; scoring 8 min.  Control changed twice, see below.)

**Step 3 results (2027-01-02 18:30; not shipped; tables `src/VNTR_Benchmark/figures/irr_rule_retrain_scores.tsv`,
`irr_rule_retrain_gaps.tsv`; model set `irr_kcovq85`)**

What was done: the in-repeat columns were re-counted with kcov 0.85 for all 212 training people, the 26
interval-group people and the 52 test people (each at full, 20, 15, 10 and 5x), and for every platform and copy
read set.  Then vntrlen was retrained by robust_retrain's code in a new model folder and scored per spread group.

Control: the old rule, retrained by the **same** code (`irr_kmer`).  This matters: the retrain code keeps the
shipped first-stage curves when the signal list is unchanged, so 10a's `fragR0` and `fragADJ` sets still use the
shipped curves (60,288 of 60,504 identical).  My retrain refits them, so a fair control must refit them too.  (The
old R0 set of 2026-12-24 no longer works with the current package: -4.3 on the interval group.)

Bird's eye: **do not adopt.**  The new rule gains a little at long repeats (>=1000 bp) and on HiSeq 2500/Ultima
data at 100-999 bp.  But it **badly hurts PCR-plus libraries at stable repeats (0-24 bp)**: the average error there
more than doubles (A1 0 bp 1.9 -> 4.8 bp; C1 1.5 -> 4.3 bp; P2 1.9 -> 4.6 bp), and the 90% intervals cover only 87%
instead of 96%.  It is also worse on MGI at every size and a little worse for the test people at 1-99 bp.

Improvement over guessing, old rule -> kcov 0.85, both retrained the same way (bold = changes by 0.05 or more):

| Read set | 0 bp | 1-24 | 25-99 | 100-299 | 300-999 | >=1000 | all |
|---|---|---|---|---|---|---|---|
| 52 test people, full depth | 0.24 -> 0.26 | 0.27 -> 0.26 | 0.36 -> 0.35 | 0.40 -> 0.40 | 0.44 -> 0.44 | 0.63 -> 0.64 | 0.53 -> 0.54 |
| 52 test people, 5x | 0.17 -> 0.18 | -0.04 -> -0.06 | -0.03 -> -0.05 | -0.00 -> -0.01 | 0.09 -> 0.09 | 0.30 -> 0.34 | 0.18 -> 0.20 |
| 26 interval group, full (design) | 0.25 -> 0.26 | 0.28 -> 0.27 | 0.36 -> 0.35 | 0.39 -> 0.39 | 0.44 -> 0.44 | 0.62 -> 0.63 | 0.53 -> 0.53 |
| 26 interval group, 5x (design) | 0.13 -> 0.15 | -0.00 -> -0.03 | -0.01 -> -0.03 | 0.02 -> 0.01 | 0.10 -> 0.10 | 0.30 -> 0.34 | 0.20 -> 0.22 |
| A0 NovaSeq PCR-free (design) | -0.46 -> -0.42 | 0.10 -> 0.11 | 0.04 -> 0.04 | 0.06 -> 0.05 | 0.31 -> 0.31 | 0.57 -> 0.56 | 0.40 -> 0.40 |
| A1 PCR-plus (design) | **-1.09 -> -5.04** | **-0.20 -> -1.11** | **0.06 -> -0.15** | 0.07 -> 0.05 | 0.17 -> 0.17 | 0.44 -> 0.43 | **0.28 -> 0.20** |
| A2 HiSeq X (design) | **-1.82 -> -2.27** | -0.34 -> -0.38 | **-0.14 -> -0.35** | **-0.17 -> -0.26** | 0.01 -> 0.01 | 0.22 -> 0.25 | 0.08 -> 0.07 |
| A3 HiSeq X PCR-plus (design) | 0.04 -> 0.04 | 0.16 -> 0.14 | 0.15 -> 0.13 | 0.01 -> 0.02 | -0.06 -> -0.07 | 0.22 -> 0.26 | 0.13 -> 0.15 |
| G HiSeq 2500 (design) | **-3.04 -> -2.79** | **-0.80 -> -0.63** | -0.50 -> -0.49 | **-0.90 -> -0.69** | **-0.84 -> -0.64** | **-0.73 -> -0.79** | -0.77 -> -0.73 |
| C0 NovaSeq PCR-free | **-0.64 -> -0.71** | 0.04 -> 0.04 | 0.07 -> 0.06 | 0.10 -> 0.11 | 0.28 -> 0.28 | 0.50 -> 0.51 | 0.36 -> 0.37 |
| C1 PCR-plus | **-1.93 -> -9.04** | **-0.28 -> -1.10** | **0.03 -> -0.15** | 0.05 -> 0.02 | 0.14 -> 0.13 | 0.38 -> 0.36 | **0.24 -> 0.15** |
| C2 HiSeq X | **-2.53 -> -3.02** | **-0.22 -> -0.29** | **-0.07 -> -0.21** | -0.13 -> -0.16 | 0.07 -> 0.08 | 0.32 -> 0.33 | 0.17 -> 0.16 |
| C3 HiSeq X PCR-plus | **-0.46 -> -0.79** | -0.01 -> -0.03 | **0.05 -> -0.01** | -0.15 -> -0.12 | -0.21 -> -0.19 | 0.20 -> 0.21 | 0.06 -> 0.07 |
| D Ultima | **-21.21 -> -21.95** | **-5.67 -> -5.77** | **-2.77 -> -2.83** | **-1.70 -> -1.26** | **-1.41 -> -1.11** | -1.14 -> -1.11 | **-1.71 -> -1.59** |
| E Element | **-0.89 -> -1.01** | **-0.13 -> -0.29** | **-0.14 -> -0.21** | -0.19 -> -0.18 | **-0.36 -> -0.29** | -0.41 -> -0.36 | -0.35 -> -0.32 |
| F MGI | **-0.83 -> -1.48** | **-0.27 -> -0.47** | **-0.38 -> -0.44** | **-0.50 -> -0.56** | -0.80 -> -0.83 | **-0.93 -> -1.02** | **-0.80 -> -0.88** |
| PCR-plus copy HG002 (P2) | **-0.95 -> -4.79** | **-0.23 -> -1.00** | **0.03 -> -0.15** | 0.08 -> 0.04 | 0.17 -> 0.15 | 0.40 -> 0.41 | **0.26 -> 0.18** |
| PCR-plus copy HG005 (P5) | **-1.62 -> -8.41** | **-0.26 -> -1.19** | **0.00 -> -0.17** | 0.04 -> 0.02 | 0.13 -> 0.13 | 0.39 -> 0.38 | **0.24 -> 0.16** |
| Element standard HG002 | -0.28 -> -0.32 | **0.02 -> -0.09** | **-0.07 -> -0.13** | -0.18 -> -0.15 | -0.26 -> -0.21 | -0.41 -> -0.38 | -0.31 -> -0.29 |
| Element long insert HG002 | **-5.35 -> -4.29** | **-1.85 -> -1.59** | **-1.96 -> -1.70** | **-2.68 -> -2.58** | -1.36 -> -1.33 | **-0.72 -> -0.67** | **-1.21 -> -1.12** |
| HG002 error-free twin | -0.45 -> -0.46 | 0.08 -> 0.08 | 0.03 -> 0.04 | 0.04 -> 0.03 | 0.28 -> 0.27 | 0.56 -> 0.55 | 0.39 -> 0.38 |
| HG002 1% wrong bases | **-0.53 -> -0.48** | **0.02 -> 0.08** | -0.00 -> 0.03 | 0.04 -> 0.03 | 0.26 -> 0.26 | 0.55 -> 0.54 | 0.38 -> 0.37 |

(Big numbers at 0 bp look dramatic because guessing is already good there, about 1-2 bp off; the bp errors above
are the plain view.)

- **The PCR-plus damage is real and comes from the rule, not from the retrain**: it is on the design set (A1) and
  repeats on every held-back PCR-plus set (C1, P2, P5).  It was not visible in step 2, because there the PCR-plus
  counts moved *less* under kcov at 0-24 bp (e.g. P2 -5.2% -> -3.7% at 0 bp) and the composition signals moved less
  too.  So the inputs are steadier, but the model trained on kcov counts leans on them in a way that PCR-plus data
  break.  Not traced further.
- Reading errors: the rule does what it was built for (1% wrong bases now costs nothing at 0-99 bp), but realistic
  error levels already cost almost nothing with the old rule (section 8), so this buys little in practice.
- Gains: test people and interval group at >=1000 bp (+0.01 at full depth, +0.04 at 5x), HiSeq X >=1000 bp (A2
  +0.03, A3 +0.04), HiSeq 2500 G 100-999 bp (+0.2), Ultima 100-999 bp (+0.3-0.4), Element >= 300 bp (+0.05-0.07).
- Side finding: refitting the curves with the old rule (`irr_kmer`) already beats shipped/`fragR0` on PCR-plus at
  0 bp (A1 -1.82 -> -1.09, C1 -2.98 -> -1.93, P2 -1.42 -> -0.95), with the test people unchanged (0.532).  So 10a's
  fragment retrain should also refit its curves (see the note above about `fragR0`/`fragADJ`).
- Possible next step (not done): use kcov only for long repeats (e.g. motif x copies >= 300 bp reference), where it
  helps, and keep the old rule for short ones.  Needs one more re-count-free retrain (the counts are saved).

## 11. Order, effort and output (real-read phase; superseded for now by section 0)

| Order | Section | Why this order | Effort |
|---|---|---|---|
| 1 | 8 step 1: measure real error patterns + duplicate rates | Cheap; sets the levels for 6 and 8 | ~½ day |
| 2 | 5 Fragment length | No re-aligning; also fixes the idea-3 copy method | ~½ day |
| 3 | 7 GC bias | No re-aligning; likely the biggest single effect | ~1 day |
| 4 | 4 Read length | First test that needs re-aligning (builds that pipeline) | ~1 day |
| 5 | 6 PCR (duplicates, rebuild) | Uses 5 and 7 | ~½ day |
| 6 | 8 step 2: error injection | Uses the re-align pipeline | ~2 days |
| 7 | 9 Rebuilds | Uses all of the above | ~1 day |
| then | 10 Fixes | After you review the results | — |

Total for sections 4–9: roughly 1–1.5 weeks of computer time on 20 people, plus the final 52-person runs.

**Paper figure:** one row per variable, laid out like figure 2 panel A:

- x = level (read length, fragment length, GC ratio, duplicate share, error rate);
- one plot per spread group;
- three tools per plot.

Plus a bar chart showing how much of each real platform's drop the rebuild explains.

---

## 12. All decisions in one list

1. Read length: levels 126 / 100 / 75, both arms.
2. Fragment length:
   - use the repeat-corrected method;
   - levels 370 / 320 / 280 / 520;
   - re-make the idea-3 copies with the corrected method.
3. PCR:
   - duplicate levels (set after measuring);
   - slippage now or later;
   - rebuild A1 and C1.
4. GC:
   - strength levels;
   - copy-a-lab arms;
   - with and without `--gc-correct`.
5. Machine:
   - measurement table;
   - error types and levels;
   - read simulator now or later.
6. Rebuilds: all 12 or a subset; one-at-a-time order.
7. People: 20 for the level sweeps, then all 52 for the chosen levels.
8. Tools: all three in every test (danbing-tk on the fixed 20)?
9. Order of work as in section 11?

## 13. Progress log (dated, newest last)

- 2026-12-26: plan drafted (real-read versions, sections 1-12).
- 2026-12-28: user approved section 4 (read length, real reads); work started, then paused the same day when the
  user chose simulation first.  Restructured this plan (section 0).  Phase 1 (simulator pilot) starting.
- 2026-12-28: real-read read-length test (section 4) paused before any copy finished; no results.  Kept: scripts
  in `src/vntrlen/validation/variables/` (README has a resume note; commit b194ffa).  Learned: pairs whose mate maps
  outside the regions are 2.6% of reads (fetched, so pairs stay whole; 0.05% dropped).  Re-aligning one person's
  region reads takes ~1 h, so section 4 needs ~3-3.5 h per person (~3 days for 20 people, not the ~1 day in
  section 4/11).
- 2026-12-28 (phase 1, setup):
  - **Finding:** `data/Benchmark/assemblies/assemblies.tsv` lists only the 48 *training* people (it was made for
    danbing-tk's graph, which must never see a test person). So none of the 52 test people are in it. The test
    people's assemblies are found with the same rules as `src/VNTR_Benchmark/fetch_assemblies.py` (the assembly
    set that matches the vamos call set each person came from: HPRC phase 2 -> HPRC release 2 hifiasm v1.0.1;
    HGSVC phase 3 -> HGSVC3 Verkko). That script and table are unchanged; new script
    `src/vntrlen/validation/simulation/get_assemblies.py`, list in `work/simulation/meta/pilot_assemblies.tsv`.
  - **The 8 pilot people** (all in the test fold, all with two public haplotype assemblies):

    | Person | Population | Sex | Real depth | Assembly set | In danbing-tk's fixed 20 |
    |---|---|---|---|---|---|
    | HG00514 | CHS (East Asian) | F | 33.3 | HGSVC3 Verkko | no (required: HiSeq 2500 rebuild later) |
    | HG00128 | GBR (European) | F | 43.0 | HPRC r2 | yes |
    | HG01167 | PUR (American) | M | 46.9 | HPRC r2 | yes |
    | HG02818 | GWD (African) | F | 35.0 | HPRC r2 | yes |
    | HG03704 | PJL (South Asian) | F | 34.3 | HPRC r2 | yes |
    | NA18940 | JPT (East Asian) | M | 34.1 | HPRC r2 | yes |
    | HG02011 | ACB (African) | M | 34.5 | HGSVC3 Verkko | yes |
    | NA19776 | MXL (American) | F | 31.6 | HPRC r2 | yes |

    Why: all five continental groups; depth from the lowest (31.6) to the highest (46.9) among danbing-tk's 20;
    3 men, 5 women; both assembly types (HPRC hifiasm and HGSVC3 Verkko). 7 of 8 are in danbing-tk's fixed 20, so
    real danbing-tk results at thinned depths exist for them (needed for the depth-curve check).
  - **Assemblies** downloading to `data/Benchmark/assemblies/<sample>/<sample>.<0|1>.fa.gz` (new folders only).
  - **New conda env `sim`** (`/data/miniconda3/envs/sim`): python 3.11, NEAT 4.8.1 (from GitHub, commit 429863a),
    vamos 2.1.7 (bioconda; the truth VCF says vamos 2.2.0, which bioconda does not have), minimap2 2.31,
    samtools 1.24, ART 2016.06.05 (backup). Existing envs untouched.
  - **Simulator choice: NEAT 4.8.1.** Speed test: 10 Mb at 17x, paired 150, 16 threads = 15 s, so a whole
    haplotype (~3.1 Gb) is about 75 min. Fast enough for whole genomes. What NEAT learns well and where it is
    weak (and what is done about it):
    - error pattern and quality scores: learned from the person's own reads (NEAT `model-seq-err`, from FASTQ
      taken out of the real CRAM). Used as is.
    - fragment length: NEAT's own model is only a bell curve (mean and spread). Real fragment lengths are
      lopsided (long right tail). vntrlen reads fragment lengths, so a small add-on model samples fragment
      lengths from the person's measured histogram instead (`simulation/empirical_models.py`; NEAT itself unchanged).
    - GC coverage: NEAT's own learner looks at only ~1000 windows per chromosome and counts all reads; it is
      too rough. Instead the GC weights are learned directly from the person's fragments (share of real fragments
      at each GC level ÷ share of the genome at that GC level, proper pairs, MAPQ >= 20, duplicates skipped) and
      written in NEAT's own GC-model format, with NEAT's window set to the person's middle fragment length so
      the window is the fragment.
    - NEAT's random variants turned off (`mutation_rate: 0`): the assemblies already carry the person's own variants.
- 2026-12-28 (phase 1, models and first run):
  - All 16 assemblies downloaded (0.72-0.91 GB each, bgzipped FASTA).
  - **Truth check started** (`simulation/truth.py`): each downloaded haplotype is aligned to GRCh38 (primary
    chromosomes; minimap2 2.31 `-ax asm20 --eqx -Y`) and vamos (2.1.7, contig mode) is run with the same motif
    file the truth came from, restricted to the 60,504 catalogue repeats. The result is compared with
    gt_long repeat by repeat. If they agree, the downloaded assemblies are the ones the truth came from.
  - **Learned models** (`simulation/learn_models.py`, per person, from their own real CRAM): fragment-length
    histogram (7 M pairs from 600 random 100 kb windows), GC weights, NEAT error/quality model (2 M pairs of chr20).
    HG00514: middle fragment 445 bp (mean 456; 10-90%: 329-600), quality levels 2/3/4/5/6/10/20/30, average
    error from qualities 0.31%, duplicates 10.3% of reads (not simulated; vntrlen skips duplicates).
  - **Problem found and fixed (GC weights):** the first GC curve had a spike at 36% GC. Cause: collapsed repeats
    (satellite arrays) where reads from many genome copies pile onto one reference copy. Fix: leave out 1 kb
    stretches with more than 3x the usual number of fragment starts (148 of ~60,000 left out). The curve is now
    smooth: weight rises from 0.68 at 30% GC to 0.80 at 60% and 0.92 at 72% GC (more reads from GC-rich DNA, as
    the training data's GC-rich ratio of ~1.25 says).
  - **Depth calibration** (`simulation/calibrate.py`): GRCh38 chr20 simulated at the real depth (33.3x) with
    HG00514's models and aligned the vntrlen way gives a measured depth of 33.1x. So NEAT's coverage setting
    gives almost exactly the depth vntrlen measures (factor k = 1.004). Decision: k = 1.0 for everyone (each
    copy at half the real depth); the measured depth of every simulated genome is checked against the real one.
    (A first formula compared with real chr20, which sits 3% above the genome average because it is GC-rich;
    that was the wrong target and was corrected before use.)
  - NEAT speed: chr20 (64 Mb) at 33x in 2 min with 20 threads.
  - **HG00514 whole-genome simulation started** (both copies, 16.6x each, 20 threads); then alignment.
- 2026-12-28 (phase 1, runs under way):
  - **Truth check, first try stopped:** minimap2 with `-Y` wrote the whole contig sequence again for every
    split alignment (~80 GB of temporary files for one haplotype after 70 min, still running). Stopped it,
    deleted the partial files, restarted without `-Y` (and without secondary alignments). Same vamos settings.
  - **HG00514 copy 1 simulated** in 61 min (20 threads, machine shared). Checks on the simulated reads: fragment
    lengths 330 / 445 / 600 bp (10% / middle / 90%) vs the real 329 / 445 / 600. Good.
  - **Difference noted (quality scores):** NEAT writes quality scores spread around 26-34, not the real data's
    8 binned levels (mostly 30, some 10, 20 and lower). vntrlen, BWA's alignment scoring, danbing-tk and
    GangSTR do not use base qualities (only duplicate marking does), so this should not matter. What does
    matter is the real error rate in the reads; that is measured on the aligned reads (real vs simulated).
  - NEAT re-reads its whole output to count reads (~15 min per copy, one core). Switched off for later runs
    (a launcher replaces only that count; NEAT unchanged).
  - **vntrlen on the real CRAMs** (default settings, isolated model store `work/simulation/home`): HG00514,
    HG00128, HG01167 done (6-19 min each on a busy machine); the rest running. HG00514 real: depth 33.3x, middle
    fragment 445, GC-rich ratio 1.23, mismatch score 0.49 (limit 1.38), no flags.
  - **Two pipelines running** (`simulation/run_pilot.py`, 16 threads each): HG00128 -> HG02818 -> NA18940 ->
    NA19776, and HG00514 -> HG01167 -> HG03704 -> HG02011. Per person: simulate, align (BWA as vntrlen does),
    vntrlen, GangSTR, danbing-tk, then the 20/15/10/5x thinning for all three tools.
    Expected time: BWA on a whole simulated genome is ~4 h on the whole machine, so roughly 1.5-2 days for all 8.
- 2026-12-28 (phase 1, truth check, first haplotype):
  - HG00514 copy 1 aligned without `-Y`: 43 min, 1.3 GB. vamos 2.1.7 called 58,745 of the 60,504 catalogue
    repeats in 5 min.
  - Compared with the truth (gt_long, same haplotype): **95.9% of repeats have exactly the same number of
    motif copies, 99.7% within one copy.** The other haplotype matches only 79.8%, so the match is
    haplotype-specific, as it should be.
  - The remaining differences are mostly one motif copy, and the bp lengths often differ by a part of a motif.
    That pattern looks like the vamos version (2.1.7 here vs 2.2.0 for the truth; 2.2.0 is not published as
    a release, so it cannot be installed) and alignment settings, not a different assembly. A different
    assembly version would not give 96% exact agreement.
  - **Decision:** score real and simulated reads against the same truth, the paper's gt_long. As a check, also
    score only the repeats where the re-run on the downloaded assemblies agrees exactly with gt_long on both
    copies ("agree" repeats): there the simulated genome certainly has the truth's lengths. The other 7 people
    are being run the same way (one after another, 8 threads) to give the agree set for everyone.
  - Model traits learned for all 8 (middle fragment 404-459 bp; duplicates 7-14% of reads; GC weight at 60% GC
    vs 30% GC: 1.12-1.26; NA18940 flatter: 1.12).
- 2026-12-28 06:45: HG00514 both copies simulated (copy 1: 67 min, copy 2: 85 min; 340 M and 336 M reads; the
  machine is shared by two simulations, vntrlen and the truth check). BWA alignment of HG00514 started (20 threads).
  vntrlen on all 8 real CRAMs is done. Check of the real baseline: vntrlen's package run on the real CRAMs gives the
  same scores as the paper's package numbers for these people (improvement 0.524 vs 0.525 over all repeats).

- 2026-12-28 13:00 (phase 1, **first result: the simulator as first built fails the bar**; attempt 1 = the
  simulator as described above):
  - HG00514 simulated, aligned (BWA 5.3 h on a shared machine; 48 GB CRAM vs 15 GB real, because NEAT's quality
    scores do not compress) and genotyped by vntrlen (10 min).
  - vntrlen, HG00514, improvement over guessing (real -> simulated): all repeats 0.54 -> **-0.02**;
    spread 0: 0.30 -> -0.11; 1-24 bp: 0.28 -> 0.12; 25-99: 0.33 -> 0.17; 100-299: 0.38 -> 0.08;
    300-999: 0.44 -> -0.01; 1000+: 0.66 -> -0.08. Mean error 17 bp real vs 36 bp simulated.
  - vntrlen's own warning fired on the simulated sample: mismatch score 1.93 (real 0.49; normal up to 1.38).
    So the existing warning correctly says "this sample does not look like the training data".
  - **Which signals are to blame** (new diagnostic `simulation/swap_features.py`: take the simulated signals,
    put back the real values for one family at a time, predict again with the shipped models):
    simulated signals with real depth AND real in-repeat read counts give 0.51-0.54 (real 0.54). Swapping in
    only one of the two is not enough (depth alone -0.22, in-repeat alone -0.66). Read-pair, clipping, motif and
    other signals hardly matter (each changes the overall score by 0.00-0.04).
  - **What differs in the reads**: inside GC-rich repeats the simulation has too many reads. Array depth,
    simulated / real: GC <= 40%: 0.96-1.07; GC 55-65%: 1.07 (short) to 1.31 (500+ bp); GC > 65%: 1.16-1.30
    (up to 1.6 at MAPQ >= 20). Reads lying fully inside the repeat: 1.5-1.7x in GC-rich repeats. Flank depth
    matches (0.98-1.04). So real Illumina data lose reads inside GC-rich tandem repeats, and the simulator
    does not.
  - **Second difference: almost no sequencing errors.** Aligned-read mismatches: real 0.28% per base (0.41% in
    the last 10 bases), simulated 0.11% (no rise at the read end), which is about the person's own variants
    alone. Cause found in NEAT 4.8.1: it rounds the expected errors per read to a whole number per chunk
    (0.46 -> 0), then adds one error to a read only with probability = the error rate (0.3%). Also soft clips
    2.3% vs 0.7% of reads, duplicates 9.5% vs 0.1% (the simulator makes none; vntrlen counts only
    non-duplicates for depth).
  - **Decision (compute):** the other people's pipelines use the untuned simulator, so they are stopped: the
    HG00514/HG01167/HG03704/HG02011 driver was stopped after HG00514 (its GangSTR step finishes on its own);
    the HG00128 driver is allowed to finish HG00128's alignment and vntrlen run (useful as a second, untouched
    person to test the tuning on) and is then stopped. The truth check and the regions-only test continue.
  - **Tuning plan** (each attempt recorded here):
    attempt 2 = lower the coverage of simulated fragments that lie in catalogue repeats, by repeat GC and
    length, to the real level (learned from HG00514's real reads; done on the existing simulated reads by
    removing read pairs by their true origin, so no re-simulation is needed). Then test the same correction,
    unchanged, on HG00128.
    attempt 3 = also fix the error count (one launcher patch: errors per read drawn at random around the
    person's real error rate) and re-simulate.
- 2026-12-28 13:45 (phase 1, **tuning attempt 2: remove fragments from GC-rich repeats. Result: barely helps**):
  - What was done (`simulation/repeat_dropout.py`): each simulated read pair carries its true origin in its
    name; the catalogue repeats were carried to HG00514's two genome copies; a pair was removed with a
    probability that grows with the number of its bases lying in a repeat, at a rate per repeat GC level
    learned so the simulated depth inside repeats matches the real depth (rates per base: 0.00014 for GC <=40%,
    0 for 40-50%, 0.0004 for 50-60%, 0.0009 for 60-70%, 0.0007 above 70%). 0.39 M of the 5.3 M pairs touching
    repeats were removed (CRAM filtered, 16 min; no re-simulation).
  - Depth inside repeats now matches within ~5% in most groups, but **pairs that cross the whole repeat fell
    to 65-80% of real** (they also contain the repeat, so they were removed too), and vntrlen did not improve:
    all repeats 0.035 (attempt 1: -0.02; real 0.54); mismatch score 2.25 (worse).
  - Conclusion: real data do not lose whole fragments; they lose the reads' quality inside the repeat.
    Read-level comparison at 3,200 repeats (`simulation/repeat_read_stats.py`; table in
    `work/simulation/scores/repeat_read_stats_HG00514_standard.tsv`): reads lying inside GC-rich repeats (500 bp+)
    have, real vs simulated, 20-26 vs 7-8 mismatches per 1000 bases, 24-33 vs 1-2 soft-clipped bases per read,
    13-32% vs 3-5% of reads clipped, and 0.5-0.6% vs ~0% of nearby reads unmapped. Clipped bases do not count
    as depth, which is why real depth is lower inside these repeats. In repeats with GC <= 40% the real-sim
    gap is small (11 vs 9 mismatches per 1000 bases).
  - Also confirmed the NEAT error problem on a 2 Mb test: NEAT as is gives 0.0000009 errors per base; with
    the per-read random error count (patch in `simulate.py --error-rate`) 0.002 gives 0.0017 per base.
- 2026-12-28 13:45 (phase 1, **tuning attempt 3 started: sequence-dependent errors**,
  `simulation/context_errors.py`): every base gets a 0.2% error chance; a base inside a catalogue repeat
  gets an extra error chance e and a chance h that the read "crashes" (after that, every base is wrong with
  probability 0.25, the way real reads degrade after difficult GC-rich sequence). e and h per repeat GC level
  were learned on 480 sampled HG00514 repeats (16 settings tried at once in one BWA run, best per GC level):
  GC <=40%: e 0.004, h 0; 40-55%: e 0.01, h 0.0015; 55-65%: e 0.004, h 0.004; >65%: e 0.01, h 0.004.
  Fit vs real (mismatches per 1000 bases / clipped bases per read / % reads clipped / % unmapped):
  GC 55-65%: 20.4/26.5/17.8/1.2 vs 21.1/26.8/19.3/0.5; GC >65%: 23.2/23.6/14.5/0.8 vs 24.8/29.0/20.3/0.6;
  GC 40-55%: 20.6/12.5/9.0/0.4 vs 17.8/16.2/13.9/0.2; GC <=40%: 14.8/2.9/4.4/0.0 vs 13.9/4.0/7.3/0.1.
  Applied to the attempt-1 HG00514 data: the 5.3 M pairs that touch a repeat get the errors and are re-aligned
  with BWA (as vntrlen does) and put back in place of the old ones (BWA aligns pairs independently, so this
  equals re-aligning everything). Running.
- 2026-12-28 14:10 (phase 1, **regions-only check, HG00514, untuned simulator: regions-only does NOT stand in
  for the whole genome**):
  - Simulated only the repeat regions (+/- 11 kb) and vntrlen's depth windows, carried to each genome copy
    (`simulation/regions_only.py`): 995 + 986 Mb of the two copies (about 64% of the genome, because the
    11 kb padding covers so much). NEAT time was not lower (76 + 69 min on a busy machine vs 67 + 85 min);
    BWA used 22% of the whole-genome CPU time (17 vs 76 CPU-hours); CRAM 15.6 GB vs 48 GB.
  - vntrlen on it vs on the whole-genome simulation of the same settings: only **81%** of repeats get the same
    whole-unit estimate (92% within one unit). The sample profile shifts: MAPQ-0 share of reads 0.8% vs 2.6%
    (the reads from similar sequences elsewhere in the genome are missing, so reads at repeats look more
    unique), GC-rich ratio 1.15 vs 1.30, depth 33.9 vs 32.3x. Improvement over guessing 0.09 vs -0.02 (both far
    from real 0.54, as expected for the untuned simulator; the point is that the two do not agree).
  - **Verdict:** phase 2 cannot use the regions-only shortcut as built; it changes the answer by itself.
    Whole-genome simulation is needed (or a much wider region set, which would lose most of the saving).
- 2026-12-28 14:10 (phase 1, compute decision): the NEAT step does not depend on the tuning still being tested
  (attempt 3 changes only reads in repeats, after alignment), so the remaining people were started with the
  attempt-3 simulator to save time (`simulation/run_pilot_tuned.py`: NEAT with uniform errors 0.2% per base,
  BWA, then the sequence-dependent errors with HG00514's learned settings, unchanged for everyone, which also
  tests whether they carry over to other people). First driver: HG01167 -> HG03704 -> HG02011 (12 threads).
- 2026-12-28 16:10 (phase 1, **tuning attempt 3 result: still fails**):
  - The 5.3 M HG00514 pairs touching repeats were given the sequence-dependent errors (plus 0.2% uniform
    errors), re-aligned (BWA as vntrlen does) and put back (split 58 min, errors 12 min, BWA 17 min, merge
    22 min on the shared machine). vntrlen: all repeats **0.03** (real 0.54); spread 0: -0.24; mismatch score
    2.24. The read-level statistics inside repeats now match (see the fit above), but the accuracy did not move.
  - Signal swap again: simulated signals with real depth -> -0.08; with real in-repeat counts -> -0.38;
    everything real except depth -> -0.42. So the depth signals are still the main problem.
  - **New finding: the problem is repeat by repeat, not group by group.** For repeats of 300 bp or more, the
    simulated array depth differs from the same person's real array depth by a typical factor of 1.43 (standard
    deviation of the log ratio 0.36), although both come from the same genome. Two *different* real people
    agree with each other more closely (correlation of their depth ratios 0.79 at 150-500 bp) than the
    simulation agrees with the person it copies (0.61).
  - Example (chr10:112,455,147, GC-rich, both copies 72 units, same as the reference length): real 126 reads,
    simulated 759. The extra simulated reads come from all over the genome: e.g. a long (TTCCCCC)n satellite
    array in HG00514's genome copy 2 (aligned to GRCh38 chr9). Such reads have no good place in GRCh38 and BWA
    puts them, poorly aligned (47 of 150 bases clipped, 14 differences) but with MAPQ >= 1, at look-alike
    catalogue repeats. In the real data these reads are mostly missing: real Illumina reads that start with very
    C-rich or G-rich sequence are under-represented (reads whose first 25 bases have >= 18 C: 0.3-0.5 of the
    simulated count in random windows) and garbled (C-runs of 8+ bases: 16-44 clipped bases per read vs < 1).
    The same happens for very AT-rich sequence: fragments under 5% GC near repeats are 8x more common in the
    simulation (11,094 vs 1,327).
  - Ruled out: the BWA version (vntrlen's own BWA re-alignment of real data gives the same calls, VALIDATION.md
    realignment check); the overall GC curve (fragment counts by GC agree within 5-10% from 10% to 85% GC);
    overall chromosome shares (within 5%, except Epstein-Barr virus and mitochondria, absent from the
    assemblies).
  - Measuring now: real vs simulated read counts by the base composition of the first 25 bases, over all reads
    (2% sample of each whole CRAM, unmapped reads included), to learn how strongly real Illumina loses
    extreme-composition reads genome-wide (attempt 4 candidate: remove simulated pairs by that table, plus the
    sequence-dependent errors applied genome-wide rather than only at catalogue repeats).
- 2026-12-28 17:00 (phase 1, attempt 4 groundwork: which reads does real Illumina lack? HG00514, real vs the
  attempt-1 simulation, same genome; all tables in `work/simulation/scores/` and `work/simulation/models/HG00514/`):
  - By the G and C content of the first 25 sequenced bases (2% of all reads, unmapped included): real has 0.7-0.9
    of the simulated count for very C- or G-rich starts; mild.
  - By tandem (low-complexity) content and GC of the first 50 bases: no loss; real data even have MORE
    low-complexity reads (poly-G: the 8-mer GGGGGGGG is 67x more common in real reads; CCCCCCCC 4.5x, AAAAAAAA
    1.4x). These are NovaSeq artefacts: when the signal fails, a 2-colour instrument calls G. So a real read
    that "crashes" turns into G's rather than random bases.
  - By 8-mer: the most under-represented 8-mers in real data are CpG-containing (0.7); (CCCCT)n 8-mers 0.8. Only
    0.7% of simulated 8-mers are below 0.8. So no short-sequence rule explains the repeat-by-repeat differences.
  - By longer sequence: reads containing 14-15-mers of the (CCCCT)n family are 2-2.5x less common in real data;
    (AT)n 1.45x; the HSat (GGAAT)n family about equal.
  - Stopped the HG00128 driver during its BWA step (attempt-1 reads; any next attempt changes the FASTQ before
    alignment, so this alignment would be thrown away). HG00128's simulated FASTQ is kept. HG01167's NEAT run
    (with the 0.2% uniform errors) continues; its BWA step is held until the tuning is settled.
- 2026-12-28 17:25 (phase 1, attempt 4 started on HG00514):
  - What predicts the missing reads best: the number of G-quadruplex-like stretches (runs of 3+ G, or of 3+ C on
    the other strand) per 100 bases in the pair. Real data has 0.95-1.02 of the simulated count up to 6 runs per
    100 bases, then 0.85 (6-8), 0.63 (8-11), 0.43 (11-15). Above 15 there are too few pairs to say, so those are
    left alone. (`scores/frag_g4_HG00514_standard.tsv`; by fragment GC alone the curve agrees within 5-10%.)
  - Attempt 4 = two changes to the simulated reads, before alignment:
    (1) drop pairs at random with these "kept" shares (`models/HG00514/g4_keep.json`);
    (2) sequencing errors: 0.2% everywhere, plus the extra errors fitted in attempt 3, now applied in every
        repeat-like stretch of a read (not only in catalogue repeats).
    Script `simulation/seq_errors.py mutate` (fast: about 40 min per person).
  - First start deadlocked (worker processes copied from a busy parent); restarted at 17:21 with a safe start
    method. Next: align, run vntrlen, score against real.
- 2026-12-28 18:10 (phase 1, attempt 4, HG00514): read changes done in 46 min (6 workers). 337,295,237 of
  338,222,997 pairs kept (0.27% dropped: very G/C-run-dense pairs are rare genome-wide but concentrated at some
  repeats). Alignment (BWA, about 5 h) started 18:07; then vntrlen and scoring. HG01167's NEAT reads (0.2%
  errors) finished 17:43 and are kept; its later steps wait for the attempt-4 verdict.
- 2026-12-28 23:10 (phase 1, attempt 4 result, HG00514: **fails; tuning stopped here**):
  - vntrlen improvement over guessing, real vs attempt 4: all repeats 0.544 vs 0.110; by spread group
    0: 0.297 vs -0.288; 1-24: 0.277 vs 0.057; 25-99: 0.326 vs 0.148; 100-299: 0.375 vs 0.156;
    300-999: 0.438 vs 0.110; >=1000: 0.656 vs 0.104.  Mismatch score 2.26 (real 0.49; warning fires above 1.4).
    Best of the four attempts overall (1: -0.02, 2: 0.04, 3: 0.03, 4: 0.11) but far from the bar (within 0.03).
  - Swap test (put real values back for one family of signals): the same picture as attempt 3. Real depth AND
    real in-repeat signals are both needed (each alone: -0.05 and -0.16; everything except clips/motif/other real:
    0.54). So the simulated reads still put a different number of reads at each repeat, and different
    in-repeat read counts, than the real reads of the same genome.
  - Repeat-by-repeat depth: the shape of depth across repeats (log depth vs the person's median) agrees between
    the simulation and the same person's real reads with correlation 0.54 (attempt 1: 0.51), while two DIFFERENT
    real people agree at 0.73. A different real person is a better stand-in for HG00514's real reads than
    HG00514's own simulation. The tuning steps (removing reads, adding errors) moved this only slightly.
  - Depth check (thinned to 20/15/10/5x, vntrlen): real 0.46 / 0.42 / 0.35 / 0.18; simulated 0.06 / 0.05 /
    0.05 / 0.05. The simulated curve does not follow the real one (it starts too low to fall).
    GangSTR: real -8.27 / -8.28 / -8.42 / -8.66; simulated -8.86 / -8.72 / -8.63 / -8.45 (both poor, as in the
    paper). `work/simulation/scores/seq4_depth_by_group.tsv`.
  - Disk: deleted the HG00514 CRAMs of attempts 2 and 3 and of the regions-only check (all scored; their vntrlen
    signal tables are kept) and the attempt-3 changed-read files (2.7 GB).
- 2026-12-29 00:30 (phase 1 wrap-up): danbing-tk and GangSTR run on the attempt-4 simulation; the three-tool table,
  pass bar, same-estimate shares and the truth check for all 8 people are in the new "Phase 1 results" subsection
  (section 0).  Truth check: 95.1-95.6% of repeats exactly the same in all 8 people.  Attempt-4 changed reads
  deleted (danbing-tk done).  Phase 1 stopped here; nothing of mine is left running.  Phase 2 not started; options
  A/B/C in "Phase 1 results".
- 2026-12-30 (phase 1b started; user asked whether a repeat-by-repeat comparison can show what differs, whether repeats
  fall into groups, and whether the method would work across platforms).  No new simulation.  Started: (1) vntrlen
  again on the 12 kept real platform read copies, only to save the per-repeat signals that the platform runs did
  not keep (`compare/platform_features.py`, 14 workers); (2) repeat traits from GRCh38 and the catalogue
  (`compare/annotate.py`, includes a bwa look-alike search of 150 bp pieces of every repeat).
- 2026-12-30 03:05 (phase 1b, **main finding so far: a bug in the simulator (NEAT 4.8.1) makes the simulated depth
  go up and down by position, not by DNA sequence**):
  - Repeat by repeat, the simulated depth differs from HG00514's real depth far more than counting chance allows,
    and the difference is shared by neighbouring repeats: two repeats less than 50 kb apart have correlated
    differences (0.73), and even the plain DNA *beside* repeats shows it (flank depth: simulated vs real pattern
    0.61, while 7 other real people match HG00514's real flank pattern at 0.93).  So the simulated reads are
    wrong over whole stretches of the genome, not only inside repeats.
  - Cause found.  NEAT splits each genome copy into 160 chunks of about 19 Mb (one per thread x 8) and, inside a
    chunk, places fragments by a running sum of GC weights kept in low-precision numbers (32-bit floats).  Past
    about 6 Mb into a chunk the running sum is too large for small weights to register, so they are rounded:
    - first ~6 Mb of each chunk: simulated / real depth 0.96-1.08 (correct);
    - 6-14 Mb: 0.73-0.82 (most weights rounded down; GC-rich spots less so);
    - 14-19 Mb: 1.35-1.42 (all weights rounded up to the same value).
    (2,500 random 2 kb windows, `work/simulation/compare/chunk_position_check.parquet`,
    script `compare/chunk_position_check.py`.)  The two genome copies have different chunk borders, so each
    repeat gets its own mix of these factors.  This is why the simulated depth pattern matched the real one so
    poorly, and why none of the four tuning attempts (which all worked on top of this) could fix it.
  - A second, smaller cause: in some stretches one genome copy has no sequence in the downloaded assembly
    (assembly gap or unplaced piece), so the simulation there has half depth (or none: e.g. chr5:0.76-0.85 Mb).
  - The fix is one line (keep that running sum in 64-bit numbers), applied by the launcher the same way as the
    attempt-3 error patch; NEAT itself unchanged.  Next here: compute, for every repeat, the exact depth factor
    this bug gives, and measure how much of the real-vs-simulated difference it explains.
- 2026-12-30 03:30 (phase 1b, part 1 done; results in "Phase 1b" above):
  - The NEAT bug's exact factor for every repeat was computed by replaying NEAT's own arithmetic on both genome
    copies (`compare/neat_bug.py`; matches the measured pattern: x1.00 in the first 6 Mb of a chunk, x1.43 at the end).
  - DNA traits + bug explain about half of the depth difference and 37-45% of the in-vs-beside differences; the
    rest is repeat-specific.  Groups explain 2-5%.  No signal-level correction raises vntrlen's score (best 0.12
    vs 0.11 uncorrected, real 0.57); vntrlen tolerates only ~5% per-repeat error.
  - Platform signal dumps still running (4 of 12 done).
- 2026-12-30 03:35 (phase 1b): scored vntrlen by NEAT chunk zone (`compare/zone_check.py`).  Where NEAT applied the
  GC curve as intended the simulation scores ~0.17-0.19 (real ~0.6); where the bug made coverage even (no GC
  curve) it scores 0.32.  So the bug explains part of the gap, not most of it.  Platform comparison: 4 of 12
  signal dumps done; first results: HiSeq 2500 (G) vs standard data is largely explained by DNA traits (67% of
  the depth difference, 40% of depth in vs beside), unlike real vs simulated.
- 2026-12-30 04:30 (phase 1b done): vntrlen signals saved for all 12 platform datasets (5-10 min each).  The
  re-run calls equal the original platform runs at every autosomal repeat; on chrX/chrY of the male HG002 the
  re-run gives about half the original estimate at ~1,900 repeats (the two runs treat the X copy number
  differently; not looked into further, since phase 1b uses autosomes only).  Platform comparison, groups across platforms, per-repeat repeatability between
  HG002 and HG005, and signal-level correction tests written up in "Phase 1b" (part 2).  HG002/HG005 assemblies
  looked up (not downloaded).  Nothing of mine left running.  Next step is your choice (options A/B in phase 1
  results; proposed extra simulation in part 2, item 6).
- 2026-12-31 01:20 (**phase 3 started**, user decision: real reads, smallest change per test, deep data where it
  helps).  Deep public data looked up (table in "Phase 3", section 0): Google NovaSeq PCR-free and PCR-plus at
  50x for HG002 and HG005 (the deepest NovaSeq sets found), NIST HiSeq 2500 2x250 for HG002, Element standard and
  long insert for HG002/HG005, NIST 300x HiSeq 2500 (not used now).  Read length test list written in section 4
  ("Phase 3 run").  New script `variables/phase3.py`.  Started: region reads + mates of N2 (HG002 50x) and N5
  (HG005 50x) by range requests (~120 MB/s).
- 2026-12-31 02:10 (phase 3, read length): fetching region reads + mates over the internet with samtools
  --fetch-pairs was far too slow (one web request per far-away mate); switched to downloading each whole file
  (HG005 63 GB in 17 min, HG002 75 GB in 35 min), taking the region reads + mates out locally (~6 min) and deleting
  the whole file.  N5 region copy: 7.6 GB CRAM, 341.8 M reads in complete pairs (0.1 M without a mate, dropped).
  Re-alignment of N5 started (BWA ~2 h per length at 12 threads); vntrlen on N5's original alignment (`orig_f49`)
  running.  Fragment length sample of N5: middle 366 bp (10-90%: 220-637); section 5's test list written.
  Note: vntrlen's chrY step changed at commit 8b2ffaa (02:08) during these runs; phase 3 never scores chrY
  (section 0 "Phase 3", rule 5), so the comparisons are unaffected.
- 2026-12-31 05:30 (phase 3): first checks.
  - Real depth of the deep data after keeping 49% of pairs: HG002 25.5x, HG005 21.7x (so the "50x" sets measure
    ~52x and ~44x).  vntrlen at these depths, original alignment, all repeats on autosomes: HG002 0.36, HG005 0.31
    (for scale: A0/C0 at ~31.6x scored 0.40 / 0.33).
  - **No-change control for re-aligning (HG005): fine.**  Re-aligned uncut reads 0.311 vs original alignment
    0.305; 93% of repeats get the same whole-unit call (98% within one unit); signals unchanged (median ratios
    0.99-1.00).  So re-aligning by itself moves little, as in the earlier re-align test.
  - The mismatch warning fires on every copy so far, including the untouched base (score ~21-24, limit 1.4), as it
    did on A0/C0 in phase 1b.  So for these Google-lab data the warning cannot single out a change; its score is
    still recorded per copy.
  - Timing: re-aligning HG005's region reads uncut took 136 min (12 threads); vntrlen ~16 min per copy (4 workers).
    The 4-thread slot for vntrlen and pair selection is shared by sections 4, 5 and 7 (one job at a time, a lock),
    so sections 5 and 7 use the time while section 4 waits for alignments.  Expected: read-length alignments done
    in ~14 h; everything in sections 4/5/7 in ~1.5 days.
- 2026-12-31 06:20 (phase 3, compute): the shared vntrlen slot was the bottleneck (~30 h of queued jobs vs ~13 h of
  alignment).  Rebalanced at an alignment boundary: BWA now 8 threads, plus two 4-thread slots (section 4 and 5 jobs
  share one, section 7 jobs use the other); still 16 threads in all.  Nothing was lost except a GC pair-selection
  copy that was 6 min in (restarted).
- 2026-12-31 08:50 (phase 3, read length, **first result, HG005 only, interim**): cutting reads from 151 to 126 bases
  at the same depth drops vntrlen from 0.31 to **0.03** (all repeats, autosomes).  The chance control (same depth,
  other reads) gives 0.315, and depth alone (151-base reads thinned to 18x) only 0.26, so the drop is from read
  length.  Calls move up by 0.24 units on average (repeats look longer).  Which signal moved: **reads lying fully
  inside the repeat x1.24-1.35** (repeats of 100 bp and longer) and **pairs crossing the repeat x1.14-1.17**; depth
  in and beside the repeat unchanged (x1.00).  So vntrlen reads "more reads fit inside" as "the repeat is longer".
  Waiting for 100 and 75 bases and for HG002.
- 2026-12-31 11:30 (phase 3, read length, **HG005 complete**; HG002 aligning, ~11 h): improvement over guessing,
  autosomes, all repeats: base (151, 21.5x) 0.31; chance control 0.31; **126 bases 0.03; 100 bases -0.58; 75 bases
  -1.50** (all at the same depth).  Same fragments but less depth (arm a) gives nearly the same (0.00 / -0.55 /
  -1.31), while 151-base reads thinned to the same lower depths give 0.26 / 0.26 / 0.26.  So depth is not the
  problem; read length is.  Calls move up by +0.24 / +0.58 / +1.40 units on average.  vntrlen's own flag
  `read_length_untested` fires on every cut copy (the mismatch warning fires on everything, as noted).
  Signal that moved: reads fully inside the repeat (x1.24 / x1.63 / x2.27 in repeats of 300 bp and longer) and
  pairs crossing the repeat (x1.17 / x1.45 / x1.9 in repeats under 300 bp), relative to depth; depth in and beside
  the repeat x0.91-1.05.  Details and tables go into section 4's "Phase 3 run" when HG002 is done.
- 2026-12-31 15:30 (phase 3, interim, HG005 only; sections 5 and 7 run in the free slot while section 4 aligns):
  - **GC (section 7):** the change worked (vntrlen's measured GC-rich ratio 1.22 -> 1.05 / 0.86 / 0.66 / 0.51; the
    Element, HiSeq 2500 and PCR-plus curves give 0.84 / 0.57 / 1.09, close to the real 0.79 / 0.51 / 1.07).  All at
    the same share of pairs (63%, ~28x).  vntrlen, all repeats: base 0.35 (chance control 0.34) -> 0.33 / 0.24 /
    0.11 / -0.03; Element curve 0.23, HiSeq 2500 curve 0.06, PCR-plus curve 0.34.  Calls move down (-0.08 to -0.36
    units: repeats look shorter).  Signal: depth in the repeat x0.97 / 0.92 / 0.86 / 0.80 (HiSeq 2500 curve x0.82),
    reads inside and pairs crossing x0.93-0.98.
  - `--gc-correct` runs first failed: the isolated model store had no `gc_curve.json` (the experimental curve of
    VALIDATION.md Test 4).  Copied that file (unchanged) from `validation/work/home` into the phase 3 store;
    the shipped bundle is untouched.  The GC jobs' slot sat idle 12:40-15:00 because of this.
  - **Fragment length (section 5, part A):** middle 366 -> 320 bp: 0.35 -> 0.14 (twin at the same depth 0.35);
    -> 280 bp: 0.27 -> -0.32 (twin at the same depth, ~15x).  Calls move up (+0.5 / +1.4 units).  Signal: pairs
    crossing the repeat x0.82 / x0.67; depth unchanged.  Longer levels (340 with more depth, 450, 520) still running.
- 2026-12-31 (sex-chromosome check; `validation/sexchrom/compare_runs.py`, outputs `work/sexchrom/run_diff.tsv`,
  `truth_check.tsv`, `platform_score_effect.tsv`): the chrX/chrY halving is not a bug in the re-run.  The original
  platform runs (`work/platform/`, 2026-12-11/12) predate vntrlen's sex-chromosome step (commit 3bec8dd,
  2026-12-14), which reads the X/Y copies from depth and halves a man's chrX (outside PAR) and chrY calls to the
  one copy.  The re-run (2026-12-30) has it.  It affects both men, HG002 and HG005 (all 1,754 chrX non-PAR + 176
  chrY repeats per dataset), and blanks chrY for the woman HG00514.  Against the one-copy long-read truth the
  re-run is right (chrX error ~1 unit, 89% within 1 unit; the original was ~2x the truth, error ~15).  Normal use
  is fine: the default `vntrlen` run infers sex correctly on all 12 datasets (one X 0.47-0.50, Y 0.36-0.50 of
  autosomal depth; HG00514 X 1.09, Y 0.0006).  Paper/VALIDATION numbers: male chrX outside PAR is never scored
  (truth needs two copies); the platform scores include ~27 (HG002) / 12 (HG005) sex-chromosome rows, so the
  stale runs move overall error by <=0.006 units.  Small package issue found (not fixed): ~25 chrY repeats
  (chrY:11.18-11.45 Mb and 56.857-56.887 Mb) carry sequence in women too (two-copy truth in nearly all 416 truth
  samples), so halving them in men and blanking them in women is wrong there; never PASS, low impact.
  Proposed fix: ship a list of such shared chrY repeats and treat them like autosomes in `genotype.sex_adjust`.
- 2027-01-01 01:20 (phase 3): **bug found and fixed in `phase3.fetch`.**  After taking the region reads out of a
  whole-file download, the clean-up step deleted every `.bai` file in the folder, including the new copy's own
  index.  This only hits sources kept as BAM (not CRAM): W2 (HiSeq 2500 2x250, fetched 2026-12-31 19:27) and the
  Element pair ES2/EL2 (fetched 2027-01-01 00:20/00:48).  The W2 chain and the Element run stopped at once
  ("FileNotFoundError"), so the 250 -> 150 arm of section 4 lost ~6 hours.  No results were affected.  Fix: keep
  files named `orig.*`; re-indexed the three BAMs; restarted W2 (align, then vntrlen) and the Element run (part B of
  section 5) at 01:15.  Also noted: the Element files are aligned to a GRCh38 without ALT contigs (218 contigs), so
  vntrlen marks those calls LOW_CONF.  Both Element copies (standard and long insert) share this, so the comparison
  between them stays fair, but their scores should not be compared directly with the Google-lab copies.
  N2 read-length runs finished (section 4 results complete except the 250 arm).  PCR HG002 runs continue.
- 2027-01-01 01:45 (phase 3): **PCR (section 6) done for both people**; results in section 6.  PCR-plus at the same
  depth: 0.36 -> 0.24 (HG002), 0.31 -> 0.19 (HG005).  Shortening the PCR-free fragments to the PCR-plus spread alone
  gives about the same drop (0.19 / 0.21), the GC curve alone almost none (0.34 / 0.31).  But real PCR-plus calls go
  down and the rebuilt ones go up: real PCR-plus also loses ~7% of reads inside repeats, which the rebuild misses.
  Removing duplicate marks costs another ~0.03.  PCR pair-selection copies deleted after scoring (104 GB).
  Section 8 step 1 (error patterns outside repeats) started at 01:19 (`phase3_errors.py`); step 2's read-editing
  tool written (`variables/fqerr.c`: wrong bases even or rising, or one-letter-run gains/losses; tested on a toy
  read).
- 2027-01-01 04:35 (phase 3): **section 5 part B (Element standard vs long insert) done**; results in section 5.
  Long insert (~1,100-1,200 bp) at the same 30x: -0.33 -> -1.17 (HG002), -0.36 -> -1.14 (HG005); calls ~1.1 units
  too short; pairs crossing the repeat x5.  Long-insert runs also have 3-4.5x more wrong bases (measured in section 8
  step 1, now including ES5/EL5).  Section 8 step 1 done (results in section 8); step 2 (error copies, N5 then N2)
  is queued behind the W2 alignments on the one BWA lane.
- 2027-01-01 07:45 (phase 3): **250 -> 150 arm of section 4 done** (W2, HG002 HiSeq 2500 2x250, same depth ~38x).
  250 bases -0.81 -> cut to 150 bases -0.61; gain is in repeats under 1,000 bp (100-299 bp: -0.61 -> -0.03); long
  repeats stay at -0.9.  Lab's own novoalign alignment -0.92.  Section 8 step 2 alignments started on the BWA lane.
- 2027-01-02 03:30: **Training lab vs Google lab, every measured difference** (your question).  New script
  `validation/variables/training_lab_errors.py` ran section 8 step 1's measures on 10 training people (one man and
  one woman per continental group, read remotely over the same 800 windows); new tables
  `work/variables/machine/phase3/errors_training_lab*.tsv`.  Depth, fragment and GC values are from vntrlen's own
  sample check (78 NYGC test and interval-group people vs the Google 30x A0/C0 files).

  | What | Training lab (NYGC, 1000 Genomes) | Google lab (A0 / C0, 30x) | Different? |
  |---|---|---|---|
  | Machine, library | NovaSeq 6000, PCR-free | NovaSeq 6000, PCR-free | same |
  | Read length | 150 | 151 | +1 base |
  | Fragment length, middle | 440 (all 212 training: 395-459) | 379 / 365 | **yes: below every training person** |
  | Fragment spread (10th-90th pct) | 326-589 (MAD 68) | 222-667 / 220-635 (MAD 112 / 103) | **yes: 1.6x wider, many more short fragments** |
  | Depth (vntrlen median) | 34 (training 30-56) | 31.7 / 31.6 | similar (phase 3 bases 25 / 21.5: below training) |
  | GC-rich ratio (55-65% vs 30-40% GC) | 1.22 (training 1.05-1.34) | 1.25 / 1.24 | same; AT-rich end slightly lower in C0 |
  | Wrong bases /1,000 | 1.6-2.3 (median 1.9) | 3.0 / 2.9 | **yes: ~1.5x** |
  | Wrong bases, first / last 10 cycles | 0.6-0.9 / 2.6-3.7 | 1.3 / 5.1 and 1.2 / 4.9 | **yes: ~2x start, ~1.5x end** |
  | Extra/missing bases in one-letter runs | 0.19-0.24 | 0.26 / 0.28 | slightly higher |
  | Extra/missing bases elsewhere | 0.02-0.03 | 0.03 / 0.03 | same |
  | Soft-clipped reads | 1.9-2.5% | 3.4% | **~1.5x** |
  | MAPQ-0 reads | 2.0-2.4% | 2.3% / 2.4% | same |
  | Duplicate flags | 7.5-11.9% | 9.4% / 10.9% | same |
  | Aligner | BWA-MEM 0.7.15 `-Y`, ALT-aware, then GATK 3.5 base-quality recalibration | BWA-MEM 0.7.17 on hs38DH, Picard MarkDuplicates | versions and options differ; the section 8 aligner check (re-aligning N2/N5 with vntrlen's BWA) moved nothing |
  | Sequencing runs per person | 2-3 flowcells, ~12 lanes | one read group | different |

  Most likely to matter, from the phase 3 results: the **fragment length** (shorter middle and a much wider spread;
  section 5 showed any move away from the trained fragment length hurts) and the extra +1 base read length is
  negligible.  The higher error rate is being tested now (section 8 step 2).
- 2027-01-02 (fragment fix, section 10a): **Your decisions:** (1) results are reported per spread group from now on
  (pooled "all" only as an extra; the 10a fix test by group: the long-insert damage and the fix both sit mainly in
  the 25-999 bp groups, the Google gain in the 0-299 bp groups, >=1000 bp barely changes); (2) go ahead: save each
  sample's fragment-length histogram in vntrlen's sample check, and retrain (experimental, new model folder, not
  shipped) with the fragment-adjusted crossing-pair count for training people too; (3) review the major
  short-read repeat genotypers for normalisations/methods like this one that vntrlen should adopt (new document
  `docs/tool_methods_review.md`).  Both run as background agents; their progress is logged in section 10a and here.
- 2027-01-02: section 8 step 2 (error copies) scored: realistic reading errors barely move vntrlen (all repeats
  0.38-0.39 vs 0.39 for the error-free twin, HG002; 95-98% same calls, vs 78% for two random halves); only the 1%
  stress level costs a little at stable repeats.  Re-aligning with vntrlen's BWA beats the lab's own alignment.
  Results in section 8; tables `variables_machine_phase3_*.tsv`.  10b-4 (error-tolerant in-repeat reads) started:
  rule built as an option, measuring on real reads (section 10b-4).
- 2027-01-02 (fragment fix, section 10a step 3): **vntrlen now saves each sample's fragment-length histogram**
  (`insert_hist` in the sample check; nothing else changes; not released).  Histograms measured for all 290 people
  and 12 platform datasets.  **Experimental retrain with the fragment-adjusted crossing-pair count** (`fragADJ2`,
  not shipped): 52 test people unchanged at full depth (0.532), the NA19776-type drop removed (worst person -0.007),
  long-insert and 450/520 bp gains kept, large gains at stable repeats on other-lab data (all 7 held-back sets
  better, e.g. C2 0.135 -> 0.222, F -0.81 -> -0.70); cost -0.009 at 5x.  One design change made on design data: a
  limit on the adjustment factor (HiSeq X A2 has no fragments above 600 bp).  Details and tables in section 10a.
- 2027-01-02 (10b-4 step 3): error-tolerant in-repeat rule (kcov 0.85) re-counted for all 212 training, 26
  interval-group and 52 test people and every platform/copy set, retrained (`irr_kcovq85`, not shipped) and scored
  against the old rule retrained the same way (`irr_kmer`).  **Not adopted:** small gains at >=1000 bp (test people
  +0.01 full, +0.04 at 5x) and on HiSeq 2500/Ultima 100-999 bp, but PCR-plus libraries get much worse at stable
  repeats (0-24 bp; error 1.5-1.9 -> 4.3-4.8 bp at 0 bp on A1, C1, P2, P5) and MGI is worse at every size.  Side
  finding: refitting the first-stage curves (which 10a's retrains skip) already helps PCR-plus at 0 bp.  Section
  10b-4; tables `irr_rule_retrain_*.tsv`.

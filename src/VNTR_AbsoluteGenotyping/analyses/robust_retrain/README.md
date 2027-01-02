# Robustness ideas 3 and 4: retraining vntrlen for other platforms and lower depth

Started 2026-12-24.  Plan and context: `src/vntrlen/docs/robustness_plan.md` (ideas 3 and 4).
Experimental only: **nothing here is shipped**; the shipped bundle, `src/vntrlen/vntrlen/data/`, existing
models, scripts and results are untouched.  The outcome is a recommendation for the user.

- Idea 4: retrain using only read signals that survive platform / library changes (drop fragile ones).
- Idea 3: retrain on varied copies of the training data (thinned to lower depth; perturbed like another library).

## Where things are

| What | Where |
|---|---|
| Scripts | this folder |
| Small result tables | `results/` |
| Experimental model sets (isolated `VNTRLEN_HOME`) | `src/vntrlen/validation/work/robust_retrain/home/models/52ec291b8f70/<arm>/` |
| Thinned read signals of 35 training people | `src/vntrlen/validation/work/robust_retrain/home/cache/features/` |
| Per-set scores, logs | `src/vntrlen/validation/work/robust_retrain/{scores,*.out}` |

Kept after clean-up (2026-12-24): model sets R0, drop_abs+frag (idea 4), aug_all_thin+short (idea 3),
aug_I4_thin+short (3+4), the thinned and short-library read signals (~1.3 GB; ~10 h of extraction), all scores and
logs.  Deleted: training caches (`cache/`, 7 GB) and the other 17 model sets; every one can be rebuilt with
`idea4_drop.py` / `idea3_augment.py` (about 15-40 min each on one GPU).  Summary tables: `results/`
(`scores_design_all_arms.tsv`: every arm on the design data; `scores_final_test_held.tsv`: final scoring).

Scripts:

- `common.py` paths; finds vntrlen's cached read signals for every evaluation condition (no re-extraction).
- `evalcore.py` genotypes cached signals with any model set exactly as `vntrlen genotype` does (curves, transfer,
  correction models, intervals, default depth-aware check, mismatch warning, cap, tiers); many people per pass.
  `python evalcore.py` checks it against vntrlen's own output (shipped models: identical estimates).
- `scoring.py` paper metrics (`src/VNTR_Benchmark/group_metrics.py`) against vamos truth.
- `retrain.py` retrains stages 1-3 with a chosen signal set and optional extra training copies; same split,
  settings and procedure as the shipped models; recalibrates the 90% intervals and the depth check's
  per-depth interval shifts on the 26 interval-group people (dials kept as shipped).
- `check_curve_parity.py` check: refitted stage-1 out-of-fold estimates equal the research pipeline's (max diff 0).
- `idea4_drop.py` drop-one-signal-group arms.  `idea3_augment.py` augmented arms.
- `extract_train_thinned.py` thinned read signals of the 35 training people with local CRAMs.
- `evaluate.py` scores model sets on: design (26 interval-group people at full/20/15/10/5x + A0-A3, G),
  test (52 test people at full/20/15/10/5x), held (C0-C3, D, E, F).  `summarize.py` builds the tables.

## Fairness

Designs were chosen on the training people, the 26 interval-group people and platform datasets A0-A3 and G only.
The 52 test people and platform datasets C0-C3, D (Ultima), E (Element), F (MGI) were scored only after the
design was fixed.  Every arm is compared with the shipped models on the same calls, with vntrlen's default
depth-aware check and mismatch warning in both.

## Running record

(dated entries below; the same entries are appended to the decisions log in robustness_plan.md)

### 2026-12-24 — set-up and checks

- Reads of the training people: only 35 of the 212 have full CRAMs on this machine (`data/Benchmark/cram`); the
  other 177 exist only as the research feature tables.  So real thinned / re-libraried copies (idea 3) are made
  for those 35; a feature-space perturbation was written for all 212 (fragment-length offset) but is moot once the
  fragment signals are dropped (see below).
- Harness checks: the batch evaluator gives vntrlen's own estimates for the shipped models (test people full depth
  and A0: identical; 10x with the depth check off: identical).  Refitted stage-1 curves reproduce the research
  pipeline's out-of-fold estimates exactly (11.37M rows, max difference 0).  A full retrain with every signal
  (arm R0) matches the shipped models within retraining noise (26 interval-group people: improvement 0.524 vs
  0.523 at full depth, 0.335 vs 0.341 at 10x).
- Found on the way (not fixed, outside this folder): the idea-2 harness (`validation/run_selfcal.py`,
  `analyses/selfcal/score_selfcal.py`) labels platform dataset E (Element) as HG002, but its reads are HG005
  (BAM header SM:HG005; run_platform.py says HG005).  So idea 2's E scores were against the wrong person's truth.
  Here E is scored against HG005.

### 2026-12-24 — idea 4, step 1: drop one signal group at a time (design data only)

Seven groups (definitions in `idea4_drop.py`); each arm retrains all three stages without the group.  Improvement
over guessing the panel average, all repeats (26 interval-group people; platforms A0-A3, G):

| arm | full | 20x | 15x | 10x | 5x | A0 | A1 | A2 | A3 | G |
|---|---|---|---|---|---|---|---|---|---|---|
| shipped | 0.523 | 0.442 | 0.403 | 0.341 | 0.203 | 0.398 | 0.261 | 0.045 | 0.129 | -0.775 |
| R0 (all signals, retrained) | 0.524 | 0.451 | 0.401 | 0.335 | 0.195 | 0.395 | 0.230 | 0.009 | 0.125 | -0.781 |
| no fragment length | 0.519 | 0.442 | 0.397 | 0.333 | 0.196 | 0.439 | 0.309 | 0.027 | 0.091 | -0.842 |
| no pair counts | 0.499 | 0.410 | 0.367 | 0.310 | 0.180 | 0.346 | 0.234 | 0.084 | 0.125 | -0.806 |
| no absolute depth/counts | 0.522 | 0.464 | 0.424 | 0.366 | 0.242 | 0.391 | 0.238 | 0.051 | 0.124 | -0.764 |
| no clipping/read length | 0.523 | 0.451 | 0.405 | 0.337 | 0.206 | 0.397 | 0.243 | 0.013 | 0.119 | -0.826 |
| no motif composition | 0.524 | 0.453 | 0.404 | 0.344 | 0.204 | 0.397 | 0.241 | 0.022 | 0.121 | -0.778 |
| no mapping quality | 0.513 | 0.432 | 0.384 | 0.309 | 0.167 | 0.387 | 0.214 | -0.066 | 0.098 | -0.940 |
| no depth shape | 0.521 | 0.435 | 0.386 | 0.331 | 0.215 | 0.386 | 0.274 | 0.091 | 0.127 | -0.774 |

- Fragile for depth: **absolute depth and raw counts** (dropping them helps at every lower depth, +0.02 to +0.05,
  costs nothing at full depth).
- Fragile for platform: **fragment length** -- at the stable repeats (spread 0 and 1-24 bp, 64% of repeats) on the
  other-lab data: A1 0-bp group -3.3 -> -0.2, A2 -5.0 -> -0.4, A0 -0.4 -> +0.1.  The harm comes through the
  curves' spanning-pair insert-size shift signal (dropping it from the curves only gives most of the A0 gain;
  dropping the fragment signals from stages 2-3 only does not).  Costs a little on long repeats on A2/A3/G.
- Useful, keep: read-pair counts, mapping quality (dropping either hurts nearly everywhere).  Neutral: clipping,
  motif composition (kept).  Depth shape: mixed (helps A1/A2 stable repeats, hurts 15-20x and within-repeat
  ranking), kept.
- Note: at stable repeats on single platform datasets the improvement number swings a lot between retrains
  (shipped vs R0 on A1 0-bp: -1.8 vs -3.3), because guessing is almost always right there (error ~0.04 units).

### 2026-12-24 — idea 4, step 2: combinations; design fixed

| arm | full | 20x | 15x | 10x | 5x | A0 | A1 | A2 | A3 | G | platforms 0 bp | platforms 1-24 bp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| shipped | 0.523 | 0.442 | 0.403 | 0.341 | 0.203 | 0.398 | 0.261 | 0.045 | 0.129 | -0.775 | -1.67 | -0.30 |
| no abs + no fragment | 0.519 | 0.460 | 0.421 | 0.363 | 0.239 | 0.450 | 0.316 | 0.038 | 0.100 | -0.810 | -0.73 | -0.05 |
| no abs + no fragment + no shape | 0.515 | 0.456 | 0.418 | 0.361 | 0.245 | 0.449 | 0.305 | 0.012 | 0.096 | -0.835 | -0.76 | -0.12 |

(platforms columns: mean over A0-A3, G.)  **Idea-4 design = drop absolute depth/counts and fragment length**
(`drop_abs+frag`; 52 of 144 correction-model inputs, 52 of 115 transfer-model inputs and 1 of 11 curve signals
removed).  Adding depth shape
lowered within-repeat ranking (repeat_r full 0.50 -> 0.47) for no gain.  Test people and C0-C3, D, E, F not yet
scored (held back until the idea-3 designs are fixed too).

### 2026-12-24 — idea 3 set-up

- Copies: (1) thinned to 10x, the 35 training people with local CRAMs (vntrlen extraction, thinning seed 2);
  (2) "short library": the same 35 people's reads, pairs kept with a probability falling with insert size
  (median insert ~440 -> ~375 bp, as in most other-lab data; depth ~13x); (3) feature-space fragment-offset copies
  of all 212 people (only meaningful when fragment signals are kept).  Planned 20x and 5x copies were dropped to
  free the machine: extraction takes ~10-15 min per copy and the machine is shared with the retraining; 20x is near
  full depth and the depth check already handles 5x.
- Bases: every signal ("all"), the idea-4 design ("I4"), and the idea-4 design keeping the sample's measured
  depth as an input ("I4d"), so the models can tell a thinned copy from a full-depth person.
- Copies train stages 2-3 only; stage-1 curves stay fitted on the original full-depth people; a copy's curve
  estimate uses the curve fitted without its person's fold (as the originals).

### 2026-12-24 — idea 3, first arms (design data)

Feature-space fragment-offset copies (one copy of every training row, each person given one random offset of
-20..+100 bp added to the spanning-pair insert-size signals and to the sample's insert-size profile; the copy's
curve estimate recomputed from the shifted signal):

| arm | full | 20x | 15x | 10x | 5x | A0 | A1 | A2 | A3 | G | platforms 0 bp | 1-24 bp | >=1000 bp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| shipped | 0.523 | 0.442 | 0.403 | 0.341 | 0.203 | 0.398 | 0.261 | 0.045 | 0.129 | -0.775 | -1.67 | -0.30 | 0.141 |
| idea 4 (no abs, no fragment) | 0.519 | 0.460 | 0.421 | 0.363 | 0.239 | 0.450 | 0.316 | 0.038 | 0.100 | -0.810 | -0.73 | -0.05 | 0.122 |
| all signals + fragment copies | 0.524 | 0.454 | 0.408 | 0.346 | 0.205 | 0.412 | 0.329 | 0.104 | 0.127 | -0.788 | -0.73 | -0.13 | 0.142 |
| no abs + fragment copies | 0.522 | 0.464 | 0.423 | 0.363 | 0.236 | 0.412 | 0.309 | 0.112 | 0.120 | -0.736 | -0.69 | -0.09 | 0.147 |

Teaching the models that the fragment signals can be off works about as well as removing them at the stable
repeats, without losing accuracy at long repeats (removing them cost ~0.02 there) and with no cost at full depth.
"No abs + fragment copies" (`aug_A_frag`) is the best all-round arm so far.

### 2026-12-24 — idea 3, thinned copies (10x) and combinations (design data)

| arm | full | 20x | 15x | 10x | 5x | A0 | A1 | A2 | A3 | G | platforms 0 bp | 1-24 bp | >=1000 bp | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| shipped | 0.523 | 0.442 | 0.403 | 0.341 | 0.203 | 0.398 | 0.261 | 0.045 | 0.129 | -0.775 | -1.67 | -0.30 | 0.141 | 0.012 |
| idea 4 (no abs, no fragment) | 0.519 | 0.460 | 0.421 | 0.363 | 0.239 | 0.450 | 0.316 | 0.038 | 0.100 | -0.810 | -0.73 | -0.05 | 0.122 | 0.019 |
| no abs (keep sample depth) + 10x copies | 0.523 | 0.465 | 0.427 | 0.375 | 0.260 | 0.399 | 0.301 | 0.090 | 0.134 | -0.733 | -0.91 | -0.15 | 0.148 | 0.038 |
| no abs (keep sample depth) + fragment + 10x copies | 0.524 | 0.466 | 0.428 | 0.374 | 0.257 | 0.417 | 0.311 | 0.092 | 0.125 | -0.762 | -0.88 | -0.12 | 0.137 | 0.037 |
| idea 3 alone: all signals + fragment + 10x copies | 0.523 | 0.459 | 0.425 | 0.373 | 0.256 | 0.416 | 0.311 | 0.098 | 0.127 | -0.732 | -0.75 | -0.11 | 0.149 | 0.044 |

- Thinned copies of only 35 people (one 10x copy each, 1.9M extra rows vs 11.4M originals) help every lower
  depth, 5x most (0.203 -> 0.26; at 5x the 1-24 bp group goes from -0.01 to +0.04), cost nothing at full depth,
  and also help the platform datasets.
- With thinned + fragment copies, dropping the absolute-depth signals is no longer needed (idea 3 alone is as good
  as the combination).  Idea 4 alone remains best at the 1-24 bp repeats on the platforms (-0.05).

### 2026-12-24 — idea 3, short-library copies; idea-3 design fixed (design data)

Short-library copies of the 35 people came out at median insert 368-399 bp (training people 395-463) and
10.7-15.6x depth.

| arm | full | 20x | 15x | 10x | 5x | A0 | A1 | A2 | A3 | G | platforms 0 bp | 1-24 bp | >=1000 bp | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| shipped | 0.523 | 0.442 | 0.403 | 0.341 | 0.203 | 0.398 | 0.261 | 0.045 | 0.129 | -0.775 | -1.67 | -0.30 | 0.141 | 0.012 |
| all signals + 10x + short-library copies | 0.523 | 0.465 | 0.428 | 0.377 | 0.263 | 0.382 | 0.296 | 0.162 | 0.130 | -0.708 | -0.69 | -0.09 | 0.163 | 0.052 |
| all signals + fragment-offset + 10x + short-library copies | 0.523 | 0.462 | 0.425 | 0.374 | 0.259 | 0.410 | 0.257 | 0.119 | 0.116 | -0.723 | -1.08 | -0.16 | 0.158 | 0.036 |
| idea-4 signals keeping sample depth + 10x + short-library copies | 0.520 | 0.227 | 0.220 | 0.372 | 0.261 | 0.456 | 0.325 | 0.063 | 0.113 | -0.791 | -0.55 | -0.01 | 0.128 | 0.033 |

- **Idea-3 design = every signal + 10x thinned + short-library copies (`aug_all_thin+short`)**: best on the
  platforms overall and at long repeats, best at every lower depth, nothing lost at full depth.  Real copies beat
  the feature-space fragment offsets (adding those on top made it worse).
- Warning seen: with the fragment signals removed but the sample's depth kept, the models learned "depth ~10-15x
  means a short library" (all short-library copies are at that depth) and broke at 15-20x (0.22 instead of 0.42).
  Short-library copies at several depths would remove this confound.

### 2026-12-24 — combination of the two designs; all designs fixed

| arm | full | 20x | 15x | 10x | 5x | A0 | A1 | A2 | A3 | G | platforms 0 bp | 1-24 bp | >=1000 bp | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| idea 4 signals + 10x + short-library copies (`aug_I4_thin+short`) | 0.516 | 0.429 | 0.354 | 0.312 | 0.223 | 0.457 | 0.305 | 0.159 | 0.129 | -0.762 | -0.49 | -0.01 | 0.149 | 0.057 |

Best on the platforms' stable repeats, but worse than the shipped models at 15x and 10x (same depth/library
confound as above).  Designs carried to the final scoring (test people, C0-C3, D, E, F), fixed before any of
those were looked at: idea 4 `drop_abs+frag`, idea 3 `aug_all_thin+short`, combination `aug_I4_thin+short`, with
R0 (retrain, all signals) for retraining noise.

### 2026-12-24 — final scoring: 52 test people and held-back platforms C0-C3, D, E, F

Scored once, after the designs above were fixed.  Improvement over guessing the panel average (rounded estimates);
`results/scores_final_test_held.tsv` has every metric (also mean bp error, repeat_r, interval coverage).

52 test people, all repeats (and the two stable groups):

| depth | shipped | idea 4 | idea 3 | 3+4 | shipped 0 / 1-24 bp | idea 3 0 / 1-24 bp |
|---|---|---|---|---|---|---|
| full | 0.531 | 0.529 | 0.531 | 0.527 | 0.242 / 0.272 | 0.258 / 0.275 |
| 20x | 0.444 | 0.464 | 0.469 | 0.435 | 0.182 / 0.199 | 0.200 / 0.222 |
| 15x | 0.403 | 0.423 | 0.431 | 0.355 | 0.210 / 0.154 | 0.220 / 0.186 |
| 10x | 0.334 | 0.358 | 0.374 | 0.308 | 0.200 / 0.076 | 0.225 / 0.128 |
| 5x | 0.194 | 0.231 | 0.257 | 0.216 | 0.166 / -0.041 | 0.216 / 0.033 |

Mean error, all repeats (bp), test people: full 18.7 / 18.8 / 18.7 / 18.9; 10x 28.0 / 26.8 / 26.1 / 29.6;
5x 34.7 / 32.8 / 31.6 / 33.9 (shipped / idea 4 / idea 3 / 3+4).  Within-repeat ranking (repeat_r, all) full
0.481 / 0.479 / 0.476 / 0.468; 5x 0.223 / 0.233 / 0.234 / 0.234.  90% intervals still cover 94.6-94.9%.

Held-back platform datasets, all repeats:

| dataset | shipped | idea 4 | idea 3 | 3+4 |
|---|---|---|---|---|
| C0 HG005 NovaSeq PCR-free (other lab) | 0.360 | 0.418 | 0.339 | 0.433 |
| C1 HG005 NovaSeq PCR-plus | 0.222 | 0.331 | 0.266 | 0.319 |
| C2 HG005 HiSeq X PCR-free | 0.135 | 0.153 | 0.136 | 0.210 |
| C3 HG005 HiSeq X PCR-plus | 0.053 | 0.018 | 0.068 | 0.086 |
| D HG002 Ultima (single-end) | -1.480 | -1.516 | -1.052 | -1.159 |
| E HG005 Element | -0.360 | -0.302 | -0.320 | -0.259 |
| F HG002 MGI | -0.810 | -0.790 | -0.837 | -0.706 |
| mean, 0 bp repeats | -4.58 | -3.10 | -2.11 | -1.99 |
| mean, 1-24 bp repeats | -0.89 | -0.70 | -0.32 | -0.46 |
| mean, >=1000 bp repeats | -0.14 | -0.12 | -0.14 | -0.07 |
| mean, all | -0.27 | -0.24 | -0.20 | -0.15 |

(idea 4 = `drop_abs+frag`; idea 3 = `aug_all_thin+short`; 3+4 = `aug_I4_thin+short`.)

Reading:
- **Lower depth: idea 3 is a clear, consistent win** on the test people, at every depth and in every spread group
  (5x: 0.194 -> 0.257, and the 1-24 bp group goes from worse than guessing to better), with nothing lost at full
  depth (0.531 = 0.531; 18.7 bp = 18.7 bp).
- **Other platforms: all three help on average, mostly at the stable repeats** (the majority), but stable repeats on
  other platforms stay worse than guessing, so the mismatch warning is still needed.  Per dataset the picture is
  mixed for idea 3 (C0 and F slightly worse), while 3+4 is better than shipped on every held-back dataset -- but
  3+4 loses at 15x and 10x on the test people (0.355 vs 0.403; 0.308 vs 0.334), the depth/library confound of the
  short-library copies (they are all at ~11-16x).
- Ultima (D) is unstable under retraining: a plain retrain with every signal (R0) scored -3.98 vs -1.48 shipped
  (single-end reads lack all read-pair signals, which no training person lacks).  D numbers say little about the
  methods.
- G (HiSeq 2500, 126 bp reads, 73x) stays very poor under every design (-0.71 to -0.84); nothing tried here
  addresses it.

Recommendation (for the user to decide; nothing shipped): adopt the idea-3 retraining for lower depth -- it is
the only change that helped everywhere on the test people without a cost at full depth.  Before a release:
(1) make short-library copies at several depths (removes the confound, which should let the idea-4 signal set
keep its platform gains without the 10-15x loss); (2) give more training people thinned copies (only 35 of 212
had reads locally); (3) retrain twice with different seeds to size the noise.  Platform robustness improves but
is not solved; keep the mismatch warning.

## Round 2 (idea 3 with many more training people)

### 2026-12-24 — idea-2 Element fix (outside this folder)

The self-calibration scripts scored dataset E against HG002's truth; its reads are HG005. Fixed in
`src/vntrlen/validation/run_selfcal.py` and `analyses/selfcal/score_selfcal.py`; E re-scored (only E's rows of
`analyses/selfcal/results/scores.tsv` changed). E, improvement over guessing, all calls, correction off -> on:
-0.360 -> -0.357 (was printed as -0.759 -> -0.763). VALIDATION.md (self-calibration table) and robustness_plan.md
carry dated correction notes. Checked for the same bug elsewhere: the benchmark robustness tables
(`src/VNTR_Benchmark/robustness/score_robustness.py`, `figures/robustness_by_group.tsv`) take E's person from
`validation/run_platform.py` (HG005) and were right; figure 2's draft (`src/paper_figures/fig2_robustness_draft.py`)
drew the right numbers but labelled the row "HG002, Element AVITI" -- label fixed to HG005 and the figure re-drawn
(only the label pixels changed). This folder already used HG005 for E.

### 2026-12-24 — round-2 set-up

Goal (coordinator, approved by the user): copies of many more training people, with depth and library no longer
tied together; retrain idea 3 (and 3+4); repeat the chosen design with other thinning seeds; re-tune the depth
check's dials for the new models; same fairness rules; score test people and held-back platforms once at the end.

- `fetch_train_regions.py` downloads 1000 Genomes NYGC 30x CRAMs of training people (public AWS mirror; the 177
  without a local CRAM, fixed random order) and cuts them to the repeat regions + depth windows, as
  `validation/fetch_pi_regions.py` did; `--local` cuts the 35 local ones.  Cut copies are BAM, not CRAM (reading many
  small regions: BAM ~20x faster in a test), and live on the fast local disk while waiting (the /data hard drive
  was the bottleneck with many streams: ~25% of time waiting on the disk); each is deleted as soon as its signals
  are extracted.
- `extract_train_copies.py` makes 7 copies per person in one pass over the reads (each repeat's reads decoded once
  and offered to every copy), by vntrlen's own signal code on a read filter:
  `t20/t10/t5` thinned usual library; `s12` short library (round 1's "shortlib", ~12x) and `s5`; `m18` a milder
  short library (pairs kept with probability min(1, exp(-0.008 (insert - 350))), ~18x) and `m10`.  So ~10-12x has
  three libraries, ~18-20x two, 5x two.  Every copy is made twice, with two sets of hash seeds (set 1: thinning 2,
  short 3, mild 4 -- set 1's t10 and s12 are exactly round 1's copies; set 2: 5, 6, 7), for the repeat-retrain
  check.  Check: t10 and s12 for HG00096 equal round 1's tables made by `vntrlen.extract` itself (every column
  identical, 60,504 repeats).
- `dials.py` re-tunes the depth check's two dials per depth for a model set by the shipped procedure
  (`analyses/depth_check/step_e_dial.py` then `step_e2_stable.py`) on the 26 interval-group people; full depth stays
  null ("nothing held at full depth").  Check: applied to the shipped models it picks exactly the shipped dials
  (5x 0.6 / 1.2, 10x 0.0 / 0.8, 15x -0.1 / 0.6, 20x off / 0.5).
- `idea3_round2.py` builds arms `r2_<base>_<copies>[_s<share%>][_g<gbm seed>][_set<seed set>]`.

### 2026-12-24 — round-2 extraction: two fixes on the way

- **Hash dependence.** vntrlen's thinning hash is crc32(seed + read name).  crc32 with two different seeds is not
  independent (crc is affine, so the two hashes differ by a fixed XOR): 30% thinning with seeds 2 and 5 kept the
  same pair 18% of the time instead of 9%; seeds 2 and 3 only 4%.  It showed up as a short-library copy thinned to
  10x coming out at 6x.  Fix: a copy's second filter and every filter of seed set 2 use blake2b keyed by the seed
  (set 1's single filters keep crc32, so they still equal round 1's copies).  The 2 people extracted before the
  fix were deleted and redone.  Round 1 was not affected (it never combined two filters, and its training copies
  used seed 2 on people the evaluation, seed 1, never uses).
- **Cost.** Each person's copies take ~4-5 CPU-hours (vntrlen's per-read signal code; the read filters were then
  vectorised with identical decisions, checked on 300 repeats x 8 copies: 0 differences).  To keep this practical
  each person gets 3 of the 7 kinds of copy (rotating, so each kind gets about the same number of people), in both
  seed sets.  Four extraction runners in parallel, ~7-8 people an hour.

### 2026-12-25 — design arms on a snapshot of 43 people (design data only)

Four arms trained on the same 43 people's copies (`RR2_PEOPLE` snapshot), each with its own re-tuned dials,
scored on the design data.  Improvement over guessing, all repeats (stable 0 bp / 1-24 bp groups for platforms):

| design data | shipped | round-1 idea 3 | r2 all signals | r2 drop abs. depth | r2 drop abs.+fragment (I4) | r2 I4 keep depth (I4d) |
|---|---|---|---|---|---|---|
| 26 people full | 0.523 | 0.523 | 0.522 | 0.521 | 0.514 | 0.519 |
| 20x | 0.442 | 0.465 | 0.467 | 0.467 | 0.436 | 0.449 |
| 15x | 0.403 | 0.428 | 0.427 | 0.430 | 0.376 | 0.302 |
| 10x | 0.341 | 0.377 | 0.370 | 0.371 | 0.323 | 0.327 |
| 5x | 0.203 | 0.263 | 0.271 | 0.272 | 0.228 | 0.227 |
| platforms A0-A3, G mean, all | 0.012 | 0.052 | 0.063 | 0.077 | 0.075 | 0.048 |
| ... 0 bp | -1.67 | -0.69 | -0.58 | -0.51 | -0.45 | -0.47 |
| ... 1-24 bp | -0.30 | -0.09 | -0.05 | -0.02 | 0.01 | 0.01 |

(round-1 idea 3 = `aug_all_thin+short` with the shipped dials; r2 arms = `r2_all_every`, `r2_A_every`,
`r2_I4_every`, `r2_I4d_every`.)

Reading: with depth and library crossed, dropping the fragment-length signals (I4, I4d) still costs 0.04-0.12 at
10-20x, so round 1's 3+4 loss was not only the confound; the fragment signals carry real information at lower
depth.  Dropping only the absolute depth/count signals (`A`) is as good as keeping everything at every depth and
a little better on every design platform.  Provisional design: copies + drop absolute depth/counts; final choice
after rebuilding with all extracted people.

### 2026-12-25 — round-2 copies done: 83 training people

48 downloaded (public 1000 Genomes NYGC 30x CRAMs; 4.2 GB repeat regions each, deleted after extraction) + the
35 local ones = 83 of the 212 training people (round 1: 35).  Stopped there for time (~7-8 people an hour; the
other 82 queued people were skipped, listed in `<WORK>/reads/capped_not_fetched.txt`).  3 kinds of copy per
person, each in two seed sets; 249 copies per set, 4.5 GB of signals per set.  Median over people (set 1; set 2
the same to 0.1x / 1 bp):

| copy | people | depth | median insert (full data: 438 bp) |
|---|---|---|---|
| t20 / t10 / t5 (usual library) | 38 / 38 / 36 | 20.0 / 10.0 / 5.0 | 437-439 |
| s12 (short library) / s5 | 32 / 35 | 12.1 (9.8-17.6) / 5.0 | 388 / 387 |
| m18 (second short library) / m10 | 35 / 35 | 18.3 (16-30) / 10.0 | 383 / 383 |

So the short libraries now exist at 5, 10, ~12 and ~18x (round 1: only ~12x).

### 2026-12-25 — round-2 arms on all 83 people; design fixed (design data only)

Same arms rebuilt on all 83 people's copies, each with re-tuned dials; the two candidates repeated with the other
seed set (`_set2`: every copy re-made with other thinning / library hashes) and one with another boosting seed
(`_g7`).  `results/scores_round2_design.tsv` has every number.  Improvement over guessing, all repeats:

| design data | shipped | round-1 idea 3 | r2 all signals (set 1 / set 2) | r2 drop abs. depth (set 1 / set 2 / g7) | r2 I4 |
|---|---|---|---|---|---|
| 26 people full | 0.523 | 0.523 | 0.521 / 0.521 | 0.519 / 0.519 / 0.519 | 0.512 |
| 20x | 0.442 | 0.465 | 0.467 / 0.467 | 0.467 / 0.467 / 0.467 | 0.428 |
| 15x | 0.403 | 0.428 | 0.429 / 0.429 | 0.431 / 0.431 / 0.431 | 0.368 |
| 10x | 0.341 | 0.377 | 0.374 / 0.375 | 0.375 / 0.375 / 0.375 | 0.314 |
| 5x | 0.203 | 0.263 | 0.275 / 0.275 | 0.275 / 0.275 / 0.275 | 0.230 |
| platforms A0-A3, G mean, all | 0.012 | 0.052 | 0.081 / 0.078 | 0.086 / 0.084 / 0.085 | 0.090 |
| ... 0 bp | -1.67 | -0.69 | -0.51 / -0.47 | -0.69 / -0.47 / -0.56 | -0.39 |
| ... 1-24 bp | -0.30 | -0.09 | -0.02 / -0.01 | -0.04 / -0.01 / -0.02 | 0.03 |

(Round-1 idea 3 with re-tuned dials, `r1dials_aug_all_thin+short`: 0.523 / 0.465 / 0.427 / 0.371 / 0.262 -- the
re-tuning rule picks the gentlest dial within 0.01 of the best, so it can cost up to 0.01.)

Reading and decision:
- Repeat retrains agree to 0.001 on the 26 people at every depth.  Single platform datasets move more between
  repeats (A0 0.409 vs 0.378 for the same design), and the stable-repeat groups on platforms most of all (A1 0 bp:
  -0.86 / -0.13 / -0.42 across the three repeats of the drop-abs. design).
- "All signals" and "drop absolute depth" are the same within that noise at every depth; drop-abs. is 0.002 lower
  at full depth and swings more at stable repeats on platforms.  I4 still loses 0.04-0.06 at 10-20x.
- **Design fixed: `r2_all_every`** (idea 3 alone: every signal, all 7 kinds of copy, re-tuned dials).  Its repeat
  with seed set 2 (`r2_all_every_set2`) and a third repeat with boosting seed 7 (`r2_all_every_g7`, built next)
  measure the noise.  Final scoring (test people, held-back platforms) also includes `r2_A_every` and
  `r2_I4_every` for the record (3+4 variants), and round-1 idea 3 and shipped as before.

### 2026-12-25 — round 2 final scoring: 52 test people and held-back platforms C0-C3, D, E, F

Scored once, after the design was fixed.  `results/scores_round2_final_test_held.tsv` has every metric.
Round 2 = `r2_all_every` (3 repeats: seed set 1, seed set 2, boosting seed 7); round-1 idea 3 =
`aug_all_thin+short`; 3+4 = `r2_I4_every`.  Improvement over guessing (rounded estimates, floored at 0):

52 test people, all repeats:

| depth | shipped | round-1 idea 3 | round 2 (3 repeats) | round-2 3+4 | shipped 0 / 1-24 bp | round 2 0 / 1-24 bp |
|---|---|---|---|---|---|---|
| full | 0.531 | 0.531 | 0.530 / 0.530 / 0.531 | 0.522 | 0.242 / 0.272 | 0.256 / 0.275 |
| 20x | 0.445 | 0.469 | 0.472 / 0.472 / 0.472 | 0.430 | 0.182 / 0.199 | 0.204 / 0.226 |
| 15x | 0.403 | 0.431 | 0.433 / 0.432 / 0.432 | 0.363 | 0.210 / 0.154 | 0.227 / 0.193 |
| 10x | 0.335 | 0.374 | 0.371 / 0.371 / 0.370 | 0.307 | 0.200 / 0.076 | 0.204 / 0.141 |
| 5x | 0.194 | 0.257 | 0.268 / 0.268 / 0.268 | 0.221 | 0.166 / -0.042 | 0.160 / 0.059 |

Mean error, all repeats (bp), shipped / round 1 / round 2: full 18.7 / 18.7 / 18.8; 10x 28.0 / 26.1 / 26.2; 5x
34.7 / 31.6 / 31.2.  Long repeats (>=1000 bp) at 5x: 0.314 / 0.388 / 0.400.  Within-repeat ranking (repeat_r, all)
full 0.481 / 0.476 / 0.469; 5x 0.223 / 0.234 / 0.238.  90% intervals cover 94.6-94.9% in every arm and depth.

Held-back platform datasets, all repeats:

| dataset | shipped | round-1 idea 3 | round 2 (3 repeats) | round-2 3+4 |
|---|---|---|---|---|
| C0 HG005 NovaSeq PCR-free (other lab) | 0.360 | 0.339 | 0.367 / 0.339 / 0.367 | 0.435 |
| C1 HG005 NovaSeq PCR-plus | 0.222 | 0.266 | 0.260 / 0.254 / 0.254 | 0.322 |
| C2 HG005 HiSeq X PCR-free | 0.135 | 0.136 | 0.223 / 0.219 / 0.218 | 0.247 |
| C3 HG005 HiSeq X PCR-plus | 0.053 | 0.068 | 0.139 / 0.138 / 0.133 | 0.132 |
| D HG002 Ultima (single-end) | -1.480 | -1.052 | -1.037 / -0.854 / -1.041 | -1.204 |
| E HG005 Element | -0.359 | -0.320 | -0.271 / -0.261 / -0.268 | -0.209 |
| F HG002 MGI | -0.810 | -0.837 | -0.745 / -0.727 / -0.728 | -0.638 |
| mean of 6 without Ultima, all | -0.067 | -0.058 | -0.004 / -0.006 / -0.004 | 0.048 |
| ... 0 bp | -2.21 | -0.54 | -0.32 / -0.30 / -0.34 | -0.05 |
| ... 1-24 bp | -0.28 | -0.03 | 0.02 / 0.04 / 0.04 | 0.08 |
| ... >=1000 bp | 0.01 | -0.01 | 0.03 / 0.02 / 0.03 | 0.09 |
| mean of all 7, all | -0.27 | -0.20 | -0.15 / -0.13 / -0.15 | -0.13 |

Reading:
- **Lower depth: round 2 keeps round 1's gain and adds a little at 5x** (0.268 vs 0.257; shipped 0.194); 20x and
  15x +0.002-0.003, 10x -0.003.  The three repeat retrains agree to 0.001 at every depth: the noise between retrains
  is far smaller than the gains.  One cost: at 5x and 10x the 0 bp group is lower than round 1's (5x 0.160 vs
  0.216) because the re-tuned dials are gentler than the shipped ones (the rule takes the gentlest dial within
  0.01 of the best on all calls); the 1-24 bp group gains (5x 0.059 vs 0.033).
- **Full depth unchanged in accuracy** (0.530 vs 0.531, 18.8 vs 18.7 bp); within-repeat ranking slightly lower
  (0.469 vs 0.481 shipped).
- **Other platforms: clearly better than round 1.**  Without Ultima, the average goes from -0.058 (round 1) and
  -0.067 (shipped) to about -0.005; HiSeq X (C2, C3) almost doubles, Element and MGI improve by ~0.05-0.09, stable
  repeats move most (0 bp -2.21 shipped, -0.54 round 1, ~-0.32 round 2).  Single datasets move by up to 0.03
  between repeats (C0), Ultima by 0.19; read single-dataset differences smaller than that as noise.
- **3+4 (also dropping fragment-length and absolute depth signals)** is best on platforms (+0.05 without Ultima)
  but loses 0.04-0.07 at 10-20x on test people, as on the design data -- with depth and library now crossed, so
  the loss is real, not the round-1 confound.
- Ultima (D) remains unstable under any retrain; HiSeq 2500 (G, design data) stays very poor.

Recommendation (for the user; nothing shipped): adopt the round-2 idea-3 models (`r2_all_every`, with its re-tuned
dials) -- same accuracy at full depth, the low-depth gains of round 1 (a bit more at 5x), clearly better on other
platforms, and stable across repeat retrains.  Open choices for the user: (1) keep the shipped, more cautious
stable-repeat dials at 5-10x instead of the re-tuned ones (would trade some 1-24 bp gain back for the 0 bp group);
(2) whether more people (83 of 212 had copies) would add more -- 43 -> 83 people changed little on the design data;
(3) platforms are better but stable repeats are still worse than guessing there: keep the mismatch warning.

### 2026-12-25 — clean-up

Kept: model sets `r2_all_every` (+ `_set2`, `_g7`), `r2_A_every`, `r2_I4_every`, and round 1's four; round-2 copies'
read signals (`home/cache/copies`, `copies_set2`, 9 GB; ~11 h of extraction on 32 cores); all scores and logs;
`reads/fetch_log.tsv` and `reads/capped_not_fetched.txt`.  Deleted: all downloaded / cut reads (each deleted as soon
as its signals were extracted), training caches (`cache/`, 4.4 GB), lock files, the parity-check tables, and the
superseded arms (`r2_I4d_every`, `r2_A_every_set2`, `r2_A_every_g7`, the round-1 re-tuned-dials copy, the shipped
dial-procedure check copy).  No processes left running.

## Fragment fix (2027-01-02; plan doc `src/vntrlen/docs/variable_decomposition_plan.md` section 10a step 3)

`fragadj.py` (fragment-adjusted crossing-pair count), `fragment_retrain.py` (arms fragR0, fragADJ, fragADJ2),
`fragment_eval.py` (scores -> `<WORK>/scores_fragment/`), `fragment_summary.py` (tables
`src/VNTR_Benchmark/figures/fragment_retrain_*.tsv`).  Histograms: `src/vntrlen/validation/fragment_features/
fraghist_all.py`.  fragR0 reproduces the shipped models (estimates within 0.00003 units).  Results in the plan doc.

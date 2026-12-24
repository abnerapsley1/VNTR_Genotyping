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
| Per-set scores, logs, caches | `src/vntrlen/validation/work/robust_retrain/{scores,cache,*.out}` |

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

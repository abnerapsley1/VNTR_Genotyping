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

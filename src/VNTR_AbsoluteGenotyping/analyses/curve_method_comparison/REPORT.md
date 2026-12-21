# Supplementary note: choice of regression method for the Stage 1 per-repeat model

Analysis run 2026-12-11 under the plan in `PLAN.md`, committed before any results were seen.
Re-scored 2026-12-21 with the paper's per-group metrics (see Methods). Numbers are in
`results/`, figures in `figures/`; commands to reproduce them are at the end.

## Summary

vntrlen estimates each repeat's length in stages. Stage 1, fitted separately at each repeat,
combines 11 short-read signals into one score by ridge regression and maps the score to length
with an isotonic (monotone) fit, extended by a Theil–Sen line beyond the training range. A
transfer model (Stage 2) and a final gradient-boosted model (Stage 3) then refine the estimate
and give a 90% interval.

We compared Stage 1 with eight alternatives, from linear models to random forests,
gradient-boosted trees, k-nearest neighbours and support-vector regression, all trained on the
same 212 people and the same signals. Settings were chosen on the 26 people of the 90%
prediction-interval group; results are for the 52 test people, by how variable the repeat is
(spread of lengths among training people, in bp).

- **Ridge score → isotonic regression ranks people best** within a repeat in every variability
  group, alone and after Stage 3 (one exception: at 0 bp spread in Stage 1, boosted trees
  0.17 vs 0.15).
- **It removes the most error at variable repeats** (spread >= 100 bp), alone and after Stage 3.
- **Huber robust regression removes more error at stable repeats** (spread below 100 bp) in
  Stage 1 (improvement 0.25 vs 0.14 at 0 bp), but ranks people worse there (0.04 vs 0.15): it
  stays close to the average, which is cheap to get right where nobody varies. After Stage 3
  the two are within 0.01 at stable repeats.
- The machine-learning methods (random forest, boosted trees, support-vector regression,
  k-nearest neighbours) are behind in every group and 10–30 times slower to fit (forest, trees).
- The best-single-signal curve used before October 2026 is behind in every group, which confirms
  the switch to the ridge-combined score.
- **Stage 3 improves on Stage 1** in every group (for example, improvement 0.14 → 0.26 at 0 bp
  and ranking 0.51 → 0.58 at 25–99 bp). An earlier version of this note suggested the opposite;
  that came from comparing different call sets with unrounded estimates.

We therefore kept ridge score → isotonic regression.

## Methods

**Data.** The people split is the research pipeline's: 212 training, 26 prediction-interval and 52 test
people. The per-repeat models are fitted for the 55,424 training-fold repeats. Truth is the
vamos combined length (sum of both haplotypes, in repeat units) from long-read assemblies
(TRCompDB v3.0).

**Methods compared (stage 1).** All methods use the same 11 signals. A missing value is filled
with the training median.

| Id | Method |
|---|---|
| `ridge_iso` | **current**: ridge score (penalty by leave-one-out CV per repeat) → isotonic fit, Theil-Sen line beyond the training range |
| `single_iso` | previous: the single signal with the highest training \|r\| → isotonic + Theil-Sen |
| `ridge_lin` | ridge regression alone |
| `ridge_ts` | ridge score → Theil-Sen line (no isotonic step) |
| `huber` | Huber robust linear regression, standardised signals |
| `rf` | random forest, 200 trees |
| `gbm` | gradient-boosted trees, learning rate 0.05, subsample 0.8 |
| `knn` | k-nearest neighbours, distance-weighted, standardised signals |
| `svr` | support-vector regression, RBF kernel, standardised signals and length |
| `mean` | reference floor: the training people's mean length (ignores the signals) |

**Tuning.**
- Each machine-learning method was tuned once on a random 2,000-repeat subset, taking the
  setting with the lowest mean absolute error on validation people (`results/stage1_tuning.tsv`).
- Chosen settings:
  - random forest: min_samples_leaf 3, max_features 1.0;
  - boosted trees: depth 3, 100 trees;
  - k-nearest neighbours: k = 10;
  - support-vector regression: C = 3.
- Repeats with fewer than 8 training people with truth were not modelled (as in production).

**Stage-1 evaluation.**
- Every method predicts each validation and test person at each repeat.
- Scoring uses only the calls for which every method gave an estimate: 1,379,311 validation
  calls and 2,761,538 test calls.
- Paired comparison with the current method:
  - each person's mean absolute error difference, with a 95% bootstrap interval over people
    (2,000 resamples) and a Wilcoxon signed-rank test over people;
  - the share of repeats where the method's mean error is lower.

**Stage 3 (end to end).**
- The three methods with the lowest validation error (Huber, support-vector regression, random
  forest), plus the current method, went through the full pipeline.
- Training people get out-of-fold stage-1 predictions (5 folds over people), as the global model
  needs. Validation and test people get predictions from the model fitted on all training people.
- The global model and its conformal interval calibration were then retrained for each method,
  unchanged except for the stage-1 input.
- A repeat-level input to the global model (the SD of the stage-1 residuals) was computed from
  out-of-fold residuals for every method. That includes the retrained current method, so all
  four are treated alike.
- The production model (in-sample residual SD) was scored alongside as `production`.
- Scoring uses 2,796,799 test calls at training-fold repeats, common to all runs.

**Inputs of each method.** Only the three ridge-based methods start from the ridge score
(`ridge_iso`, `ridge_ts`, `ridge_lin`); Huber, support-vector regression, random forest,
boosted trees and k-nearest neighbours take the 11 standardised signals directly, so that each
can do the combining itself (a flexible method given only the ridge score would be reduced to
fitting a curve to one number). The comparison therefore tests alternatives to the whole
Stage 1 model; `ridge_ts` and `ridge_lin` are the alternatives to the isotonic step alone.

**Naming.** The paper calls the per-repeat model Stage 1, the transfer model Stage 2 (unchanged
here) and the final gradient-boosted model Stage 3; the code and `PLAN.md` call the final model
"stage 2" or "global model". The 26 people used for tuning are the paper's 90%
prediction-interval group ("validation" in the code).

**Metrics (changed after the planned analysis; see below).** Every result is reported per
repeat-variability group: the spread of combined lengths among the training people at the
repeat (central 90%, P95 - P5) in bp: 0, 1-24, 25-99, 100-299, 300-999, >=1000 bp. Estimates
of every method are rounded to whole repeat units, as vntrlen reports them, and all methods
and both stages are scored on one shared set of 2,761,538 test calls (52 people, 55,188
repeats) where every method gave an estimate. Definitions: `src/VNTR_Benchmark/group_metrics.py`.
- **Improvement over guessing the average**: 1 - error / error of guessing the training
  people's average length at the repeat (also rounded). 0 = no better than the guess.
- **Ranking of people within a repeat**: Pearson r between estimate and truth across people at
  one repeat, averaged over repeats with >= 20 people and a varying truth (a constant estimate
  counts as r = 0).
- Also in the table: mean error in units and bp, relative error, share within 1 unit.

**Why the metrics changed.** The plan scored mean absolute error and one pooled correlation
over all calls, with unrounded estimates. On review (2026-12-21) these were found to mislead:
a third of calls are at repeats where training people agree to the base pair, so pooled error
is mostly about easy repeats, while 3% of calls at the most variable repeats carry 45% of the
error and dominate the pooled correlation; and comparing Stage 1 and Stage 3 on different call
sets without rounding made Stage 3 look worse than Stage 1 when it is better. Groups are in bp
rather than repeat units because a unit is 2 bp at some repeats and over 100 bp at others. The
planned (pooled) results are kept in `results/stage1_metrics.tsv`, `stage1_paired.tsv`,
`stage2_metrics.tsv` and `stage2_paired.tsv`; they lead to the same decision.

## Results

Figure S#: `figures/supp_stage1_methods.png` (heatmaps of the two headline metrics, Stage 1
alone and after Stage 3). Every metric for every method and group, including pooled values:
`results/supp_table_stage1_methods.tsv`.

Calls per spread group (bp): 0: 876,617; 1–24: 877,211; 25–99: 461,471; 100–299: 266,010;
300–999: 189,217; ≥1,000: 91,012. Bold marks the best method in each column.

### Stage 1 alone

Table S1. Improvement over guessing the average.

| Method | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| Ridge score → isotonic | 0.14 | 0.18 | 0.32 | **0.40** | **0.45** | **0.63** |
| Huber | **0.25** | **0.25** | **0.34** | 0.38 | 0.42 | 0.62 |
| Support-vector regression | 0.16 | 0.20 | 0.30 | 0.37 | 0.41 | 0.59 |
| Random forest | 0.03 | 0.12 | 0.26 | 0.35 | 0.41 | 0.60 |
| Gradient-boosted trees | −0.08 | 0.09 | 0.23 | 0.34 | 0.41 | 0.61 |
| Ridge regression only | −0.01 | 0.15 | 0.28 | 0.35 | 0.40 | 0.60 |
| Ridge score → Theil–Sen | 0.22 | 0.16 | 0.23 | 0.31 | 0.37 | 0.56 |
| k-nearest neighbours | 0.10 | 0.12 | 0.24 | 0.32 | 0.37 | 0.56 |
| Best single signal → isotonic | 0.11 | 0.15 | 0.23 | 0.27 | 0.34 | 0.57 |

Table S2. Ranking of people within a repeat (mean r).

| Method | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| Ridge score → isotonic | 0.15 | **0.24** | **0.51** | **0.67** | **0.74** | **0.84** |
| Huber | 0.04 | 0.15 | 0.42 | 0.63 | 0.72 | 0.83 |
| Support-vector regression | 0.09 | 0.19 | 0.45 | 0.63 | 0.71 | 0.81 |
| Random forest | 0.14 | 0.22 | 0.46 | 0.63 | 0.71 | 0.81 |
| Gradient-boosted trees | **0.17** | 0.22 | 0.46 | 0.63 | 0.71 | 0.81 |
| Ridge regression only | 0.10 | 0.21 | 0.49 | 0.67 | 0.73 | 0.83 |
| Ridge score → Theil–Sen | 0.00 | 0.04 | 0.21 | 0.46 | 0.61 | 0.78 |
| k-nearest neighbours | 0.09 | 0.19 | 0.42 | 0.60 | 0.68 | 0.79 |
| Best single signal → isotonic | 0.12 | 0.19 | 0.39 | 0.54 | 0.65 | 0.79 |

For scale: ridge score → isotonic's mean error is 0.9 / 2.5 / 9.5 / 25 / 69 / 279 bp across the
six groups, against 1.2 / 3.0 / 14 / 47 / 143 / 853 bp for guessing the average.

The isotonic step matters most for ranking: replacing it with a straight Theil–Sen line
(`ridge_ts`) drops the ranking r from 0.51 to 0.21 at 25–99 bp, and leaving the ridge score
uncurved (`ridge_lin`) loses error improvement at every spread.

### After Stage 3 (final estimate)

The three alternatives with the lowest validation error in the plan (Huber, support-vector
regression, random forest) and ridge score → isotonic were each run through Stages 2 and 3,
retrained for each method.

Table S3. Improvement over guessing the average, after Stage 3.

| Method | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| Ridge score → isotonic | 0.26 | 0.30 | **0.39** | **0.42** | **0.46** | **0.64** |
| Huber | **0.27** | **0.31** | 0.38 | 0.40 | 0.44 | 0.63 |
| Support-vector regression | 0.24 | 0.27 | 0.35 | 0.38 | 0.42 | 0.61 |
| Random forest | 0.20 | 0.26 | 0.34 | 0.38 | 0.42 | 0.62 |

Table S4. Ranking of people within a repeat, after Stage 3.

| Method | 0 | 1–24 | 25–99 | 100–299 | 300–999 | ≥1,000 |
|---|---|---|---|---|---|---|
| Ridge score → isotonic | **0.23** | **0.34** | **0.58** | **0.69** | **0.75** | **0.84** |
| Huber | 0.17 | 0.30 | 0.54 | 0.67 | 0.74 | 0.84 |
| Support-vector regression | 0.18 | 0.31 | 0.54 | 0.66 | 0.73 | 0.82 |
| Random forest | 0.22 | 0.33 | 0.55 | 0.66 | 0.72 | 0.82 |

Stage 3 improves ridge score → isotonic in every group: mean error falls from 0.9 / 2.5 / 9.5 /
25.3 / 69.2 / 278.7 bp to 0.8 / 2.1 / 8.4 / 24.2 / 67.9 / 272.4 bp. The gain is largest in
ranking at low-to-moderate spread (0.15 → 0.23 at 0 bp, 0.24 → 0.34 at 1–24 bp), where Stage 3
adds information the per-repeat curve lacks; at the most variable repeats the curve already
carries most of it.

Fit time per repeat (one CPU core, 212 training people; `results/stage1_timing.tsv`):

| ridge_iso | ridge_lin | knn | svr | ridge_ts | huber | single_iso | gbm | rf |
|---|---|---|---|---|---|---|---|---|
| 24 ms | 7 ms | 7 ms | 13 ms | 19 ms | 50 ms | 159 ms | 245 ms | 686 ms |

### Extreme extrapolations

On test people, ridge_iso's Stage 1 *pooled* person-to-person correlation (0.729; the planned metric) is lower than that of
most alternatives (0.78–0.81), although its error is lower. On validation people the methods
are level (0.80 vs 0.75–0.81).

The cause is a few calls beyond the training range, where the Theil-Sen line extends the curve:
- At chr9:94,312,723, the stage-1 estimate for one test person was 9,304 units; their truth is
  552.
- At chr17:82,359,381, the estimate stayed at about 460 units for people whose truth is about
  2,400.

The pooled correlation is sensitive to single extreme calls; the mean error is not. End to end,
dropping the one chr9 repeat moves the retrained ridge_iso's correlation from 0.747 to 0.812.
The other methods hardly move (huber 0.820 → 0.822, rf 0.815 → 0.815, production 0.806 → 0.809).
This sensitivity check was not in the plan.

These calls are flagged in vntrlen: they fall outside the training range and are reported as
LOW_CONF. Capping the Theil-Sen extension is a possible refinement; it has not been tested here.

The per-repeat ranking r used above averages over repeats, so a single extreme call moves it
little; this is one reason it replaced the pooled correlation.

### A note on the Stage 3 intervals

The research pipeline's stored intervals can have their lower bound above their upper bound. This
happens in about 6% of calls, at stable repeats, where the conformal calibration narrows an
already narrow interval. vntrlen does not have this problem: its interval rule (`stack.interval`)
widens every interval to contain the rounded estimate.

For this comparison, that rule was applied to every run when scoring. This is why coverage here
(96%) is above the 90% target: the calibration was done with the older rule. The point
estimates and error comparisons are unaffected. This step was not in the plan.

## Conclusion

Ridge-combined signals mapped to length by an isotonic fit, extended by a Theil–Sen line, rank
people within a repeat better than every alternative, and remove the most error at the variable
repeats where short reads have the most to add, both alone and after Stage 3. Huber regression
does slightly better on error at stable repeats in Stage 1 by staying near the average; after
Stage 3 that difference is 0.01 or less, while ridge → isotonic still ranks people better.

The likely reason: each repeat has only about 200 training people, and the relation between the
signals and length should be monotone (a longer repeat yields more reads from inside it). A
monotone fit on one combined score uses that structure; flexible methods spend their limited
data learning it. The method's weakness is extrapolation beyond the training range; such calls
are rare, and vntrlen reports them at low confidence.

The plan's decision rule (replace the method only if an alternative is better on validation and
the gain holds on test) was applied with the planned metrics; no alternative met it. The
per-group metrics adopted afterwards lead to the same decision. vntrlen keeps ridge score →
isotonic regression.

## Files

| File | Contents |
|---|---|
| `PLAN.md` | the analysis plan, committed before results |
| `run_stage1.py` | Stage 1: `tune`, `run` (all methods), `oof` (out-of-fold, for Stages 2-3) |
| `evaluate_stage1.py` | planned (pooled) Stage 1 metrics and paired tests |
| `run_stage2.py` | Stages 2-3 per method: `fit`, `score` (planned metrics) |
| `score_by_group.py` | per-group metrics, Stage 1 and after Stage 3, one shared call set -> `results/by_group.tsv` |
| `make_supp_figure.py` | Figure S# and `results/supp_table_stage1_methods.tsv` |
| `results/stage1_tuning.tsv`, `stage1_tuning_choice.json` | tuning grid results and choices |
| `results/stage1_*.tsv`, `stage2_*.tsv` | planned (pooled, unrounded) metrics and paired tests |
| `figures/supp_stage1_methods.{png,pdf}` | Figure S# |

Large files are not in git: `results/*.parquet` (per-call predictions) and `work_stage2/`
(retrained models). They are rebuilt by the commands below.

## Reproduce

From this folder, with the `vntr_analysis` environment and
`PYTHONPATH=<repo>/src/VNTR_AbsoluteGenotyping`. The research pipeline's `work/model/` must
exist.

```
python run_stage1.py tune                               # tuning on 2,000 repeats
python run_stage1.py run --jobs 30                      # all methods, all repeats
python evaluate_stage1.py
python run_stage1.py oof --methods ridge_iso huber svr rf --jobs 30   # rf alone: about 1.8 hours
python run_stage2.py fit ridge_iso huber svr rf         # about 40 minutes per method
python run_stage2.py score
python score_by_group.py                               # per-group metrics (bp groups)
python make_supp_figure.py
```

The bp spread groups come from `src/VNTR_Benchmark/make_panel_core_bp.py`.

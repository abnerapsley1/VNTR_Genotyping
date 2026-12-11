# Supplementary note: choice of regression method for the per-repeat model

Analysis run 2026-12-11 under the plan in `PLAN.md`, which was committed before any results were
seen. All numbers are in `results/` and the figures are in `figures/`. The commands to
reproduce them are at the end.

## Summary

vntrlen estimates each repeat's length in two stages:

1. A per-repeat model combines 11 short-read signals into one score by ridge regression, and
   maps the score to length with an isotonic (monotone) fit. Beyond the training range it uses
   a Theil-Sen line.
2. A global gradient-boosted model refines that estimate and gives a 90% interval.

We compared the per-repeat model with eight alternatives. They range from linear models to
random forests, gradient-boosted trees, k-nearest neighbours and support-vector regression.
Each was trained on the same 212 people and the same signals. Choices were made on 26
validation people, and results are reported on 52 held-out test people.

**The current method (ridge → isotonic + Theil-Sen) had the lowest mean absolute error of all
methods**, on validation and on test people, both alone (stage 1) and after the global model
(end to end).

- The closest alternative, Huber robust regression, had 0.014 units more error per person on
  test people in stage 1 (95% CI 0.007–0.020) and 0.021 more end to end (0.014–0.026). It was
  better than the current method for 13% and 8% of people.
- Random forest, gradient-boosted trees and support-vector regression had 8–9% more error per
  person in stage 1, and random forest and support-vector regression had 6–7% more end to end.
  Each was better than the current method for at most 2 of 52 people. Random forest and boosted
  trees were also 10–30 times slower to fit.
- The best-single-signal curve used before October 2026 had 17% more error in stage 1, which
  confirms the switch to the ridge-combined score.

We therefore kept ridge → isotonic + Theil-Sen.

## Methods

**Data.** The people split is the research pipeline's: 212 training, 26 validation and 52 test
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

**Stage 2 (end to end).**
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

**Repeat variability.** Results are broken down by the spread of lengths among training people
at each repeat: the width of the central 90% of their lengths, in units.

## Results

### Stage 1: the per-repeat model alone

Table S1. Mean absolute error (units), share within 1 unit and person-to-person correlation.
The correlation is computed after removing each repeat's mean, over repeats with at least 5
people. Rows are sorted by validation error.

| Method | Validation error | Test error | Test median error | Test within 1 unit | Validation r | Test r |
|---|---|---|---|---|---|---|
| **ridge_iso (current)** | **0.888** | **0.834** | 0.009 | **0.886** | 0.804 | 0.729* |
| huber | 0.914 | 0.848 | 0.000 | 0.871 | 0.815 | 0.812 |
| svr | 0.966 | 0.898 | 0.024 | 0.868 | 0.760 | 0.792 |
| rf | 0.968 | 0.901 | 0.019 | 0.875 | 0.778 | 0.807 |
| gbm | 0.971 | 0.905 | 0.018 | 0.872 | 0.753 | 0.788 |
| ridge_lin | 0.981 | 0.922 | 0.071 | 0.867 | 0.809 | 0.814 |
| ridge_ts | 1.013 | 0.943 | 0.000 | 0.877 | 0.786 | 0.699 |
| knn | 1.037 | 0.966 | 0.000 | 0.870 | 0.757 | 0.789 |
| single_iso (previous) | 1.044 | 0.973 | 0.026 | 0.869 | 0.765 | 0.778 |
| mean (floor) | 1.823 | 1.747 | 0.085 | 0.822 | — | — |

\* See "Extreme extrapolations" below.

Table S2. Paired comparison with ridge_iso on the 52 test people. The extra error is the
per-person mean absolute error minus ridge_iso's; positive means worse. Validation people give
the same ordering (`results/stage1_paired.tsv`).

| Method | Extra error per person (95% CI) | People better than ridge_iso | Wilcoxon p | Repeats better / worse |
|---|---|---|---|---|
| huber | +0.014 (+0.007 to +0.020) | 7 of 52 | 1e-6 | 52% / 38% |
| svr | +0.065 (+0.056 to +0.072) | 2 of 52 | <1e-9 | 40% / 50% |
| rf | +0.067 (+0.060 to +0.075) | 1 of 52 | <1e-9 | 24% / 65% |
| gbm | +0.072 (+0.064 to +0.079) | 1 of 52 | <1e-9 | 25% / 64% |
| ridge_lin | +0.089 (+0.082 to +0.095) | 1 of 52 | <1e-9 | 23% / 67% |
| ridge_ts | +0.110 (+0.100 to +0.119) | 0 of 52 | <1e-9 | 50% / 32% |
| knn | +0.133 (+0.123 to +0.142) | 0 of 52 | <1e-9 | 26% / 60% |
| single_iso | +0.140 (+0.132 to +0.146) | 0 of 52 | <1e-9 | 26% / 58% |
| mean | +0.913 (+0.892 to +0.933) | 0 of 52 | <1e-9 | 19% / 71% |

Huber and the line-only fit (ridge_ts) have lower error than ridge_iso at more repeats but
higher error on average. They do better at the many stable repeats, where errors are tiny, and
worse at the variable repeats, where errors are large (Figure S1;
`results/stage1_by_spread.tsv`).

Table S3. Stage-1 test error by repeat variability (units).

| Spread | Calls | ridge_iso | huber | svr | rf | gbm | single_iso |
|---|---|---|---|---|---|---|---|
| 0 | 1,325,785 | 0.050 | 0.033 | 0.048 | 0.058 | 0.059 | 0.054 |
| 1 | 411,265 | 0.228 | 0.186 | 0.209 | 0.249 | 0.253 | 0.247 |
| 2–4 | 602,967 | 0.495 | 0.507 | 0.523 | 0.539 | 0.553 | 0.560 |
| 5–19 | 264,677 | 1.465 | 1.533 | 1.586 | 1.595 | 1.612 | 1.769 |
| 20–99 | 125,229 | 5.400 | 5.670 | 5.901 | 5.867 | 5.860 | 6.420 |
| ≥100 | 31,615 | 24.67 | 25.26 | 27.13 | 26.17 | 26.07 | 28.60 |

![Figure S1](figures/stage1_error_by_spread.png)

**Figure S1.** Stage-1 mean absolute error of each method relative to ridge_iso, by repeat
variability, for validation (left) and test (right) people. Values above 1 mean more error than
the current method.

Fit time per repeat (one CPU core, 212 training people; `results/stage1_timing.tsv`):

| ridge_iso | ridge_lin | knn | svr | ridge_ts | huber | single_iso | gbm | rf |
|---|---|---|---|---|---|---|---|---|
| 24 ms | 7 ms | 7 ms | 13 ms | 19 ms | 50 ms | 159 ms | 245 ms | 686 ms |

### Stage 2: end to end, after the global model

Table S4. Final estimates on test people (2,796,799 calls).
- `ridge_iso` is the current method retrained the same way as the alternatives.
- `production` is the model as built for vntrlen.
- Coverage is the share of calls whose truth lies inside the 90% interval.

| Run | Mean error | Median error | Within 1 unit | r | 90% coverage | Mean interval width | PASS |
|---|---|---|---|---|---|---|---|
| production | 0.836 | 0.044 | 0.882 | 0.806 | 96.4% | 3.52 | 90.1% |
| **ridge_iso** | 0.837 | 0.045 | 0.883 | 0.747* | 96.4% | 3.56 | 90.1% |
| huber | 0.858 | 0.044 | 0.875 | 0.820 | 96.5% | 3.55 | 90.0% |
| svr | 0.891 | 0.046 | 0.873 | 0.800 | 96.5% | 3.86 | 89.9% |
| rf | 0.892 | 0.053 | 0.875 | 0.815 | 96.3% | 3.88 | 90.0% |

Table S5. Paired comparison with the retrained ridge_iso on the 52 test people
(`results/stage2_paired.tsv`).

| Run | Extra error per person (95% CI) | People better | Wilcoxon p | Repeats better / worse |
|---|---|---|---|---|
| production | −0.001 (−0.006 to +0.002) | 15 of 52 | 0.010 | 47% / 53% |
| huber | +0.021 (+0.014 to +0.026) | 4 of 52 | <1e-9 | 57% / 43% |
| svr | +0.054 (+0.047 to +0.060) | 1 of 52 | <1e-9 | 47% / 53% |
| rf | +0.055 (+0.047 to +0.061) | 1 of 52 | <1e-9 | 35% / 65% |

The global model narrows the stage-1 differences, but the ordering and conclusion are
unchanged. Production and the retrained current method are equivalent: their mean error differs
by 0.001 units, and the interval includes zero. This confirms that the retraining procedure
reproduces the production model.

![Figure S2](figures/stage2_error_by_spread.png)

**Figure S2.** End-to-end mean absolute error relative to the retrained ridge_iso, by repeat
variability, on test people (`results/stage2_by_spread.tsv`).

### Extreme extrapolations

On test people, ridge_iso's stage-1 person-to-person correlation (0.729) is lower than that of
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

### A note on the stage-2 intervals

The research pipeline's stored intervals can have their lower bound above their upper bound. This
happens in about 6% of calls, at stable repeats, where the conformal calibration narrows an
already narrow interval. vntrlen does not have this problem: its interval rule (`stack.interval`)
widens every interval to contain the rounded estimate.

For this comparison, that rule was applied to every run when scoring. This is why coverage here
(96%) is above the 90% target: the calibration was done with the older rule. The point
estimates and error comparisons are unaffected. This step was not in the plan.

### Post-hoc check: a hybrid?

Huber is better at the stable repeats (spread 0–1; 63% of calls) and worse at the variable ones.
Using Huber's final estimates at stable repeats and ridge_iso's elsewhere would lower mean error
by about 0.003 units (0.4%). That is too small to justify a second model, and the choice would
be made after seeing the test results.

## Conclusion

Ridge-combined signals mapped to length by an isotonic fit, extended by a Theil-Sen line, gave
the most accurate per-repeat estimates of the ten methods. Its advantage holds after the global
model: no alternative was better for more than 4 of 52 test people end to end. The
general-purpose machine-learning methods were less accurate here: random forests, boosted
trees, support-vector regression and nearest neighbours.

The likely reason is that each repeat has only about 200 training people, and the relation
between the signals and length should be monotone: a longer repeat yields more reads from
inside it. A monotone fit on one combined score uses that structure, while flexible methods
spend their limited data learning it. The method's weakness is extrapolation beyond the training range. Such calls
are rare, and the tool already reports them at low confidence.

Per the plan's rule, a method would replace the current one only if it were better on
validation and the gain held on test. None met it, so vntrlen keeps the current method.

## Files

| File | Contents |
|---|---|
| `PLAN.md` | the analysis plan, committed before results |
| `run_stage1.py` | stage 1: `tune`, `run` (all methods), `oof` (out-of-fold for stage 2) |
| `evaluate_stage1.py` | Tables S1–S3, Figure S1 |
| `run_stage2.py` | stage 2: `fit` (global model per method), `score` (Tables S4–S5, Figure S2) |
| `results/stage1_tuning.tsv`, `stage1_tuning_choice.json` | tuning grid results and choices |
| `results/stage1_metrics.tsv`, `stage1_by_spread.tsv`, `stage1_paired.tsv`, `stage1_timing.tsv` | stage-1 results |
| `results/stage2_metrics.tsv`, `stage2_by_spread.tsv`, `stage2_paired.tsv` | stage-2 results |
| `figures/stage1_error_by_spread.png`, `figures/stage2_error_by_spread.png` | Figures S1, S2 |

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
```

# Per-repeat model: comparison of regression methods

Analysis plan, written 2026-12-11 before any results were seen. Results go in `REPORT.md`
(supplement-ready text and tables), `results/` (all numbers) and `figures/`.

## Question

vntrlen estimates a repeat's combined length in two stages:

1. **Per-repeat model (stage 1).** For each of the 55,424 training-fold repeats, the 11
   short-read signals (depth ratios, in-repeat read counts, spanning-pair signals; the
   "shortlist") are combined by ridge regression into one score, and the score is mapped to
   length by an isotonic (monotone) fit, extended beyond the training range by a Theil-Sen line.
   Fitted on the 212 training people. Until October 2026 the curve used the single
   best-correlated signal instead of the ridge score.
2. **Global model (stage 2).** One gradient-boosted model over all repeats takes the stage-1
   estimate together with the raw signals, repeat annotation and sample covariates, and gives
   the final estimate and the 90% interval (quantile models + split-conformal calibration).

Is ridge -> isotonic + Theil-Sen the best stage-1 method, or does another regression or
machine-learning method give more accurate per-repeat estimates, and does any gain survive
stage 2?

## Methods compared (stage 1)

All use the same inputs (the 11 shortlist signals; missing values filled with the training
median, as now) and the same training people.

| Id | Method |
|---|---|
| `ridge_iso` | **current**: ridge score -> isotonic, Theil-Sen beyond the training range |
| `single_iso` | previous: best single signal (by training \|r\|) -> isotonic + Theil-Sen |
| `ridge_lin` | ridge regression alone (linear in the signals) |
| `ridge_ts` | ridge score -> Theil-Sen line (no isotonic step) |
| `huber` | Huber robust linear regression on the standardised signals |
| `rf` | random forest |
| `gbm` | gradient-boosted trees (small) |
| `knn` | k-nearest neighbours (distance-weighted, standardised signals) |
| `svr` | support-vector regression, RBF kernel |
| `mean` | reference floor: the training people's mean length (ignores the signals) |

Hyperparameters of `rf`, `gbm`, `knn`, `svr` are tuned once on a random 2,000-repeat subset,
choosing the setting with the lowest mean error on the validation people; the grid is in
`run_stage1.py`. Ridge's penalty is chosen per repeat by leave-one-out CV, as now.

## Data and splits

The research pipeline's people split, unchanged: 212 training people fit each repeat's model;
**26 validation people are used to choose** (tuning and the stage-2 shortlist); **52 test people
are only used to report**, after the choices are made. Truth: vamos combined length from
long-read assemblies (TRCompDB v3.0), as everywhere else.

## Stage 1 evaluation (all methods)

Per method, on validation and on test people, overall and by repeat variability (spread of
lengths among training people: 0, 1, 2-4, 5-19, 20-99, >=100 units):

- mean absolute error (units), median absolute error, share within 1 unit;
- person-to-person tracking: correlation of estimate and truth after removing each repeat's mean;
- paired comparison with `ridge_iso`: per-person mean-error difference (Wilcoxon signed-rank
  over people, 95% bootstrap interval over people), and the share of repeats where the method's
  error is lower;
- fit time.

## Stage 2 (end to end)

The two or three best stage-1 methods on the **validation** people (plus `ridge_iso`) go through
the full pipeline: out-of-fold stage-1 predictions for training people (5 folds over people,
as now), the global model and interval calibration retrained, and the final estimates scored on
test people: mean error, within 1 unit, tracking, 90% interval coverage and width, share PASS.
A method replaces `ridge_iso` only if it is better on validation and the gain holds on test.

## Outputs

- `results/stage1_predictions.parquet`: every stage-1 estimate (repeat x person x method)
- `results/stage1_tuning.tsv`, `results/stage1_metrics.tsv`, `results/stage1_by_spread.tsv`,
  `results/stage1_paired.tsv`, `results/stage1_timing.tsv`
- `results/stage2_metrics.tsv` (+ by spread)
- `figures/`: error by method and spread
- `REPORT.md`: methods, results and conclusion, written for a supplementary section

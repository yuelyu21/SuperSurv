# SuperSurv 0.1.11

* Squared-loss fitting now uses a centered direct simplex solver, keeping
  ensemble weights nonnegative and summing to one. Its three stages are an
  active-set solve, a restart at the best single candidate if needed, and
  pairwise weight transfers as a final fallback. Returned solutions are checked
  against the original weighted squared-loss objective; exhausted rescue
  raises an error instead of reporting false convergence.
* Candidates with exactly identical validation predictions share their combined
  weight equally. Near-duplicate candidates remain separate. This policy does
  not imply that duplicate validation columns give identical future predictions.
* Backward compatibility: squared-loss weights and predictions may change on
  flat or previously nonconverged fits. Log-loss optimization is unchanged.
  Public function signatures and exports are unchanged; no new dependencies
  or weight-stability diagnostics are added.

# SuperSurv 0.1.10

Changes since the previous CRAN release, 0.1.9.

## Backward-Compatibility Summary

* Refit models and ensembles that used `surv.xgboost` or `surv.svm` in
  either library. Older saved fits of these learners cannot be used for new
  predictions. Installing the update does not change stored predictions,
  ensemble weights or analyses based on them.
* XGBoost Cox calibration now uses log-risk margins instead of treating
  hazard ratios as log risks. Survival SVM uses the same reference for
  the Cox baseline and scores, and retains the full baseline for new times.
* `surv.rfsrc` and `surv.ranger` now return survival 1 before the first
  native time. Refit ensembles using these learners if the fitting grid
  included such times (including time zero), as weights may change.
* Saved BART models now predict on the training time grid before extracting
  survival probabilities at the requested times.

## Citation

* `citation("SuperSurv")` now includes the software DOI and reports the
  installed package version alongside the separate preprint citation.

# SuperSurv 0.1.9

Changes since the previous CRAN release, 0.1.7.

## Backward-Compatibility Summary

The default survival transformation remains exponential. The following changes
can affect existing analyses or function calls.

### Fitting and prediction

* Direct simplex optimization can change ensemble weights relative to normalized
  nonnegative least squares (NNLS).
* Corrected tied-event calibration can change calibrated survival predictions and
  ensemble weights on data with tied event times.
* Right-continuous censoring endpoint corrections can change fitted weights at
  grid points coinciding with observed censoring times.
* Models can now be fitted without supplying prediction data or prediction times.
  Existing calls that supply both arguments remain supported.
* Product-limit conversion is opt-in; exponential conversion remains the default.
* `metalearner = "entropy"` remains temporarily available with a deprecation
  warning. Use `"brier"` or `"logloss"` for new analyses.
* Single-patient and single-time forest predictions retain their documented
  matrix dimensions.

### Evaluation and interpretation

* Corrected reverse Kaplan-Meier tie handling can change evaluation metrics on
  data with tied event and censoring times.
* RMST point contrasts remain available. The standard error, confidence interval,
  and p-value are no longer returned; `inference = TRUE` now produces an error.
* The optional SHAP backend is now `kernelshap`, and `explain_kernel()` requires
  an explicit `eval_time`. Explanations target the fitted ensemble's event
  probability at that time rather than a composite of native learner scores.
  The output table structure is retained, but earlier numerical SHAP results
  are not comparable. Recompute explanations with an explicitly chosen horizon.

## Documentation

* Shortened vignette builds for routine CRAN checks. The final vignette-runtime
  changes do not alter the fitting, prediction, or evaluation code.


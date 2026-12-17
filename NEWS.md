# doobr (development version)

* `var_target = "resid"` hands the conditional-scale learner the signed
  first-step residuals as its response, for learners that choose their own
  loss; its predict function returns a conditional variance.
* `vlag_source = "res"` indexes the conditional-scale model by lags of the
  signed residuals (out-of-fold when fitting, simulated innovations when
  simulating), alongside `"y"` and `"sq_res"`.
* `garch_model_fn()` / `garch_predict_fn()`: GARCH(1,1) and GJR-GARCH(1,1)
  fitted by Gaussian quasi-maximum likelihood on the truncated
  ARCH(infinity) form, for use with the two options above.
* `print()` collapses runs of consecutive lags (`1-30`).

# doobr 0.1.0

First release.

* `doob_fit()` fits the conditional mean and scale by purged K-fold
  cross-fitting, with fold length equal to the simulation horizon, and returns
  an honest innovation bank together with out-of-sample diagnostics.
* `simulate()` generates either a flat ensemble of sample paths or a scenario
  tree, from the same fitted object.
* `md_test()` tests the martingale-difference hypothesis; `doob_fit()` applies
  it to both estimation steps.
* `calibration_tests()` assesses whether the realised path is distinguishable
  from the simulated ensemble.
* Variance targets `"squared"` and `"logabs"`; transformations `"log"` and
  `"sqrt"` handled internally, with the smearing factor reported.
* Learner adapters for linear models, random forests, SVMs and XGBoost; any
  learner can be supplied as a `model_fn` / `predict_fn` pair.
* Two vignettes: `vignette("doobr")` for the API and the two details that are
  easy to get wrong, and `vignette("electricity")` for a worked application.
* `itaload`: Italian daily electricity load with temperature and the Italian
  calendar, 2023-01-01 to 2025-09-30, as used in the applied example.
* **The step-2 martingale test is now standardised by the fitted conditional
  variance.** `doob_fit()` tests `E[eps^2/v - 1 | F] = 0` instead of
  `E[eps^2 - v | F] = 0`. The two state the same null, but the raw regressand is
  heteroskedastic in the lagged values the test regresses on and is badly
  oversized when the conditional variance varies strongly: with the true
  variance supplied it rejects 25.5% of the time at a nominal 5%, against 3.7%
  for the standardised form. `var_test = "raw"` restores the previous
  behaviour for reproducing earlier results. This changes `md$step2`; see
  `DECISIONS.md` section 13.
* `calibration_tests()` gains `rank_pool`. The rank histogram's null bin
  probabilities are now proportional to the number of integer ranks per bin
  rather than uniform, and ranks are binned by integer arithmetic so the result
  cannot depend on interval closure. `rank_pool = "cluster"` keeps every rank
  but estimates the covariance of the bin proportions between folds, which is
  correctly sized where the default pooling is liberal; `"folds"` keeps one rank
  per fold. The default remains `"steps"`, the previous behaviour. See
  `DECISIONS.md` section 14.


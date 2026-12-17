test_that("md_test does not reject white noise and does reject an AR(1)", {
  set.seed(1)
  expect_gt(md_test(stats::rnorm(500), type = "additive", test = "F"), 0.05)
  x <- as.numeric(stats::arima.sim(list(ar = 0.5), 500))
  expect_lt(md_test(x, type = "additive", test = "F"), 0.01)
})

test_that("md_test returns NA rather than failing on a degenerate input", {
  expect_true(is.na(md_test(rep(1, 5), lags = 1)))
})

test_that("fisher_combine behaves", {
  expect_equal(fisher_combine(c(0.5, 0.5))$df, 4L)
  expect_true(fisher_combine(c(1e-300, 0.5))$pval < 0.01)
  expect_true(is.na(fisher_combine(numeric(0))$pval))
})

test_that("calibration_tests runs and returns p-values in range", {
  set.seed(1)
  y <- as.numeric(stats::arima.sim(list(ar = 0.6), 400)) + 20
  f <- doob_fit(y, horizon = 10, mean_model_fn = lm_model_fn, mlags = 1,
                predict_mean_fn = lm_predict_fn, nsim_eval = 40,
                run_md_test = FALSE, seed = 2, verbose = FALSE)
  cal <- calibration_tests(f)
  expect_s3_class(cal, "doob_calibration")
  for (p in c(cal$rank$pval, cal$perm_es$fisher_pval,
              cal$perm_vs$fisher_pval, cal$band$fisher_pval)) {
    expect_gte(p, 0); expect_lte(p, 1)
  }
  expect_error(calibration_tests(
    doob_fit(y, horizon = 10, mean_model_fn = lm_model_fn, mlags = 1,
             predict_mean_fn = lm_predict_fn, eval_folds = FALSE,
             run_md_test = FALSE, seed = 2, verbose = FALSE)),
    "eval_folds")
})

test_that("scores are non-negative and vs_score is 0 at horizon 1", {
  set.seed(1)
  expect_gte(es_score(stats::rnorm(5), matrix(stats::rnorm(100), 5)), 0)
  expect_equal(vs_score(1, matrix(stats::rnorm(20), 1)), 0)
})

## ---------------------------------------------------------------------------
## The step-2 regressand is standardised by the fitted conditional variance.
##
## `eps^2 - v` has conditional variance proportional to v^2 -- a function of the
## very lagged values the test regresses on -- while `eps^2/v - 1` has constant
## conditional variance. With the true v supplied, so that the null holds
## exactly, the F test on the raw form rejects about 25% of the time at the 5%
## level against about 4% on the standardised form. See DECISIONS.md.
## ---------------------------------------------------------------------------

test_that("var_test defaults to the standardised form and is recorded", {
  set.seed(11)
  y <- as.numeric(arima.sim(list(ar = 0.5), 400)) + 5
  fit <- doob_fit(y, horizon = 10L, mean_model_fn = lm_model_fn, mlags = 1L,
                  predict_mean_fn = lm_predict_fn, eval_folds = FALSE,
                  md_type = "additive", md_stat = "F", seed = 11, verbose = FALSE)
  expect_identical(fit$md$var_test, "standardised")
  expect_error(
    doob_fit(y, horizon = 10L, mean_model_fn = lm_model_fn, mlags = 1L,
             predict_mean_fn = lm_predict_fn, var_test = "nonsense",
             eval_folds = FALSE, verbose = FALSE))
})

test_that("under a constant conditional variance both forms agree exactly", {
  ## v is then a constant, so the two regressands differ by a constant factor
  ## and a scale-invariant statistic cannot tell them apart. This pins the
  ## standardisation down as a change of scale, not a change of hypothesis.
  set.seed(12)
  y <- as.numeric(arima.sim(list(ar = 0.6), 600)) + 20
  p <- vapply(c("standardised", "raw"), function(vt)
    doob_fit(y, horizon = 10L, mean_model_fn = lm_model_fn, mlags = 1L,
             predict_mean_fn = lm_predict_fn, var_test = vt,
             md_type = "additive", md_stat = "F", eval_folds = FALSE,
             seed = 12, verbose = FALSE)$md$step2, numeric(1L))
  expect_equal(unname(p[1]), unname(p[2]), tolerance = 1e-12)
})

test_that("with a fitted scale model the standardised form is a different test", {
  set.seed(13)
  y <- as.numeric(arima.sim(list(ar = 0.6), 800)) + 20
  p <- vapply(c("standardised", "raw"), function(vt)
    doob_fit(y, horizon = 10L, mean_model_fn = lm_model_fn, mlags = 1L,
             predict_mean_fn = lm_predict_fn,
             variance_model_fn = lm_model_fn, vlags = 1L,
             predict_variance_fn = lm_predict_fn, var_target = "logabs",
             var_test = vt, md_type = "additive", md_stat = "F",
             eval_folds = FALSE, seed = 13, verbose = FALSE)$md$step2,
    numeric(1L))
  expect_false(isTRUE(all.equal(unname(p[1]), unname(p[2]))))
  expect_true(all(p >= 0 & p <= 1))
})

test_that("the standardised regressand is what md_test is actually given", {
  set.seed(14)
  y <- as.numeric(arima.sim(list(ar = 0.5), 700)) + 10
  fit <- doob_fit(y, horizon = 10L, mean_model_fn = lm_model_fn, mlags = 1L,
                  predict_mean_fn = lm_predict_fn,
                  variance_model_fn = lm_model_fn, vlags = 1L,
                  predict_variance_fn = lm_predict_fn, var_target = "logabs",
                  md_type = "additive", md_stat = "F", eval_folds = FALSE,
                  seed = 14, verbose = FALSE)
  i <- fit$bank_idx
  z2 <- fit$oof_resid[i]^2 / fit$oof_var[i] - 1
  expect_equal(fit$md$step2,
               md_test(z2, type = "additive", test = "F"),
               tolerance = 1e-12)
})

## ---------------------------------------------------------------------------
## Rank histogram: bin probabilities and the three poolings.
## With m + 1 ranks and nb equal-width bins the bins hold unequal numbers of
## integer ranks unless nb divides m + 1, so a uniform expected distribution is
## wrong. With m = 200 and nb = 10 one bin holds 21 ranks and the other nine 20.
## ---------------------------------------------------------------------------

test_that("the null bin probabilities are not uniform when nb does not divide m+1", {
  m <- 200L; nb <- 10L
  cnt <- tabulate((((seq_len(m + 1L) - 1L) * nb) %/% (m + 1L)) + 1L, nbins = nb)
  expect_identical(sum(cnt), m + 1L)
  expect_identical(sort(unique(cnt)), c(20L, 21L))
})

test_that("calibration_tests offers three rank poolings and records which", {
  set.seed(41)
  y <- as.numeric(arima.sim(list(ar = 0.5), 500)) + 10
  fit <- doob_fit(y, horizon = 10L, mean_model_fn = lm_model_fn, mlags = 1L,
                  predict_mean_fn = lm_predict_fn, nsim_eval = 60L,
                  run_md_test = FALSE, seed = 41, verbose = FALSE)
  for (pl in c("steps", "cluster", "folds")) {
    k <- calibration_tests(fit, rank_pool = pl)
    expect_identical(k$rank$pool, pl)
    expect_true(is.finite(k$rank$pval))
    expect_gte(k$rank$pval, 0); expect_lte(k$rank$pval, 1)
  }
  expect_error(calibration_tests(fit, rank_pool = "nonsense"))
  ## the default must stay the historical pooling, so published numbers do not
  ## move silently
  expect_identical(calibration_tests(fit)$rank$pool, "steps")
})

test_that("the cluster-robust rank test falls back when there are too few folds", {
  set.seed(42)
  ws <- lapply(1:3, function(i) cbind(rnorm(4), matrix(rnorm(4 * 30), 4, 30)))
  k <- calibration_tests(ws, rank_pool = "cluster")
  expect_true(grepl("too few folds", k$rank$chisq$method))
  expect_true(is.finite(k$rank$pval))
})

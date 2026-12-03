## var_target = "resid" and vlag_source = "res": the conditional-scale learner
## sees the signed first-step residuals, as GARCH-type learners need.

gjr_series <- function(n = 1000, omega = 0.1, alpha = 0.05, gamma = 0.1,
                       beta = 0.85, phi = 0.5, seed = 1) {
  set.seed(seed)
  e <- numeric(n); s2 <- numeric(n); s2[1] <- omega / (1 - alpha - gamma / 2 - beta)
  e[1] <- sqrt(s2[1]) * stats::rnorm(1)
  for (t in 2:n) {
    s2[t] <- omega + (alpha + gamma * (e[t - 1] < 0)) * e[t - 1]^2 + beta * s2[t - 1]
    e[t]  <- sqrt(s2[t]) * stats::rnorm(1)
  }
  y <- numeric(n)
  for (t in 2:n) y[t] <- phi * y[t - 1] + e[t]
  list(y = y + 5, e = e, s2 = s2)
}

fit_scale <- function(y, var_target, vlag_source, vfn, pfn, vlags,
                      eval_folds = FALSE, horizon = 10) {
  doob_fit(y, horizon = horizon, mean_model_fn = lm_model_fn, mlags = 1,
           predict_mean_fn = lm_predict_fn,
           variance_model_fn = vfn, vlags = vlags, predict_variance_fn = pfn,
           var_target = var_target, vlag_source = vlag_source,
           run_md_test = FALSE, eval_folds = eval_folds, nsim_eval = 20,
           seed = 2, verbose = FALSE)
}

expect_same_fit <- function(a, b) {
  expect_equal(a$bank, b$bank, tolerance = 1e-12)
  expect_equal(a$bank_idx, b$bank_idx)
  expect_equal(a$c_hat, b$c_hat, tolerance = 1e-12)
  expect_equal(a$oof_var, b$oof_var, tolerance = 1e-12)
  if (!is.null(a$eval))
    expect_equal(a$eval$window_es, b$eval$window_es, tolerance = 1e-10)
  expect_equal(simulate(a, nsim = 30, seed = 9)$paths,
               simulate(b, nsim = 30, seed = 9)$paths, tolerance = 1e-12)
  expect_equal(doob_tree(a, horizon = 3, branching = c(3, 2, 2))$nodes,
               doob_tree(b, horizon = 3, branching = c(3, 2, 2))$nodes,
               tolerance = 1e-12)
}

test_that("vlag_source = 'res' with a learner that squares its lags equals 'sq_res'", {
  y  <- gjr_series()$y
  sq <- fit_scale(y, "squared", "sq_res", lm_model_fn, lm_predict_fn, 1:2,
                  eval_folds = TRUE)
  rs <- fit_scale(y, "squared", "res",
                  function(y, L, x) lm_model_fn(y, L^2, x),
                  function(m, l, x) lm_predict_fn(m, l^2, x), 1:2,
                  eval_folds = TRUE)
  expect_same_fit(rs, sq)
})

test_that("var_target = 'resid' with a learner that squares its response equals 'squared'", {
  y  <- gjr_series()$y
  sq <- fit_scale(y, "squared", "y", lm_model_fn, lm_predict_fn, 1:2,
                  eval_folds = TRUE)
  rs <- fit_scale(y, "resid", "y",
                  function(y, L, x) lm_model_fn(y^2, L, x), lm_predict_fn, 1:2,
                  eval_folds = TRUE)
  expect_same_fit(rs, sq)
})

test_that("the learner sees signed residuals when fitting and when simulating", {
  seen <- new.env()
  seen$resp <- seen$fit_lags <- seen$sim_lags <- numeric(0)
  vfn <- function(y, L, x) {
    seen$resp <- c(seen$resp, y); seen$fit_lags <- c(seen$fit_lags, L)
    lm_model_fn(y^2, L^2, x)
  }
  pfn <- function(m, l, x) {
    seen$sim_lags <- c(seen$sim_lags, l)
    lm_predict_fn(m, l^2, x)
  }
  f <- fit_scale(gjr_series()$y, "resid", "res", vfn, pfn, 1:2)
  expect_true(any(seen$resp < 0))
  expect_true(any(seen$fit_lags < 0))
  ## the response is exactly the out-of-fold residual series
  expect_true(all(seen$resp %in% f$oof_resid))

  seen$sim_lags <- numeric(0)
  p <- simulate(f, nsim = 20, seed = 4)
  expect_true(any(seen$sim_lags < 0))
  ## the first simulated step is indexed by the last observed residuals
  expect_equal(unname(seen$sim_lags[1:2]),
               rev(utils::tail(f$spec$res_series, 2)))
})

test_that("the truncated GARCH variance reproduces the exact recursion", {
  g  <- gjr_series(n = 600)
  p  <- 250L
  cf <- c(omega = 0.1, alpha = 0.05, beta = 0.85, gamma = 0.1)
  model <- structure(list(coef = cf, backcast = mean(g$e^2), p = p, gjr = TRUE),
                     class = "doob_garch")
  for (t in c(300L, 450L, 600L)) {
    lv <- stats::setNames(g$e[t - seq_len(p)], paste0("lag", seq_len(p)))
    expect_equal(garch_predict_fn(model, lv), g$s2[t], tolerance = 1e-8)
  }
})

test_that("garch_model_fn recovers a GJR-GARCH and the fit keeps the invariants", {
  g <- gjr_series(n = 1500)
  f <- fit_scale(g$y, "resid", "res",
                 function(y, L, x) garch_model_fn(y, L, x, gjr = TRUE),
                 garch_predict_fn, 1:30, horizon = 20)
  cf <- f$models$scale$coef
  expect_equal(f$models$scale$convergence, 0L)
  expect_equal(unname(cf["beta"]),  0.85, tolerance = 0.1)
  expect_equal(unname(cf["alpha"] + cf["gamma"] / 2), 0.10, tolerance = 0.3)
  expect_gt(unname(cf["gamma"]), 0)
  expect_lt(abs(f$c_hat - 1), 0.1)
  expect_lt(abs(mean(f$bank)), 1e-12)
  expect_lt(abs(mean(f$bank^2) - 1), 1e-12)
  expect_true(is.na(f$kappa_hat))
  expect_output(print(f), "lags 1-30 on residuals, target = resid")

  ## tree: the children of the root reproduce the forecast mean and variance
  tr <- doob_tree(f, horizon = 2, branching = c(5, 3))
  s  <- f$spec
  mu <- lm_predict_fn(f$models$mean, c(lag1 = utils::tail(s$w, 1)), NULL)
  vl <- stats::setNames(rev(utils::tail(s$res_series, 30)), paste0("lag", 1:30))
  sd_t <- s$c_hat * min(max(sqrt(garch_predict_fn(f$models$scale, vl)), s$s_lo), s$s_hi)
  ch <- tr$nodes[tr$nodes$stage == 1, ]
  expect_equal(sum(ch$cond_prob * ch$value_model), mu, tolerance = 1e-10)
  expect_equal(sum(ch$cond_prob * (ch$value_model - mu)^2), sd_t^2, tolerance = 1e-10)
})

test_that("garch_model_fn refuses squared inputs and gapped lags", {
  set.seed(5)
  e <- stats::rnorm(200)
  L <- cbind(lag1 = c(0, e[-200]), lag2 = c(0, 0, e[-(199:200)]))
  expect_error(garch_model_fn(e^2, L), "var_target = \"resid\"")
  expect_error(garch_model_fn(e, L^2), "vlag_source = \"res\"")
  colnames(L) <- c("lag1", "lag3")
  expect_error(garch_model_fn(e, L), "vlags = 1:p")
})

test_that("format_lags collapses runs", {
  expect_equal(doobr:::format_lags(c(1, 7:10, 14, 15)), "1, 7-10, 14, 15")
  expect_equal(doobr:::format_lags(1:50), "1-50")
})

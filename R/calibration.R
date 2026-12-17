#' Calibration tests for simulated sample paths
#'
#' Three complementary tests of whether the realised path is distinguishable
#' from the simulated ensemble, applied to the per-fold evaluation windows of a
#' [doob_fit()] object and combined across folds by Fisher's method.
#'
#' @param object A `"doob_fit"` object fitted with `eval_folds = TRUE`, or a
#'   list of matrices in the layout of `object$eval$window_sims`: one matrix per
#'   fold, column 1 the realised path and the rest the simulated ones.
#' @param vs_p Order of the variogram score used by the permutation test.
#' @param alpha Significance level for the `reject` flags.
#' @param rank_pool How the rank histogram handles the dependence between ranks
#'   at adjacent steps of the same fold.
#'   \describe{
#'     \item{`"steps"`}{Default, and the historical behaviour: pool all
#'       \eqn{K h} ranks and treat them as independent. This is liberal. The
#'       measured within-fold correlation of consecutive ranks is around 0.35,
#'       so under a correctly specified model it rejects 10 to 15 per cent of
#'       the time at a nominal 5 per cent. Read it against a baseline obtained
#'       from a correctly specified model rather than against `alpha`.}
#'     \item{`"cluster"`}{Keep every rank, but estimate the covariance of the
#'       bin proportions between folds and form a Hotelling-type Wald
#'       statistic, so the dependence is absorbed rather than assumed away.
#'       Correctly sized, and more powerful than `"folds"`. Falls back to the
#'       pooled form when there are too few folds.}
#'     \item{`"folds"`}{Keep one rank per fold. Correctly sized, but discards
#'       all but one rank in every fold.}
#'   }
#'   All three use null bin probabilities proportional to the number of integer
#'   ranks falling in each bin, which are unequal unless the number of bins
#'   divides the number of paths plus one.
#'
#' @return An object of class `"doob_calibration"` with components `rank`,
#'   `perm_es`, `perm_vs` and `band`, each carrying per-fold p-values where
#'   applicable and a combined p-value.
#'
#' @details
#' **Rank histogram.** The rank of each realised value among the simulated ones
#' is uniform under calibration; a chi-squared goodness-of-fit test assesses it.
#' The shape is interpretable: U-shaped means too little simulated spread,
#' hump-shaped too much, skewed means a biased conditional mean.  The test is
#' marginal and blind to temporal dependence.  Note that it is **invariant to a
#' monotone transformation** of the series, whereas the other two are not.
#'
#' **Permutation test on proper scores.** The score of the realised path is
#' compared with the scores obtained by treating each simulated path in turn as
#' the realisation.  Exact in finite samples by exchangeability under the null.
#'
#' **Band depth.** A path-level test: the centrality of the realised path within
#' the ensemble is compared with that of the simulated paths.  A p-value near
#' one means the realised path is *more* central than the simulated ones, i.e.
#' the ensemble is too dispersed at the path level.
#'
#' The pooled rank test treats ranks at adjacent steps within a fold as
#' independent when they are positively dependent, so it is mildly liberal; read
#' its p-values against a baseline obtained under a correctly specified model
#' rather than against the nominal level.
#'
#' @seealso [doob_fit()], [fisher_combine()]
#' @export
#' @examples
#' set.seed(1)
#' y <- as.numeric(arima.sim(list(ar = 0.6), 400)) + 20
#' fit <- doob_fit(y, horizon = 10, mean_model_fn = lm_model_fn, mlags = 1,
#'                 predict_mean_fn = lm_predict_fn, nsim_eval = 50,
#'                 run_md_test = FALSE)
#' calibration_tests(fit)
calibration_tests <- function(object, vs_p = 0.5, alpha = 0.05,
                              rank_pool = c("steps", "cluster", "folds")) {
  rank_pool <- match.arg(rank_pool)
  ws <- if (inherits(object, "doob_fit")) {
    if (is.null(object$eval))
      stop("this fit has no evaluation windows; refit with eval_folds = TRUE",
           call. = FALSE)
    object$eval$window_sims
  } else object
  if (!is.list(ws) || !length(ws))
    stop("expected a doob_fit object or a list of evaluation windows", call. = FALSE)

  K <- length(ws)
  m <- ncol(ws[[1L]]) - 1L

  ## ---- rank histogram ----------------------------------------------------
  rank_list <- lapply(ws, function(W) {
    a <- W[, 1L]; S <- W[, -1L, drop = FALSE]
    vapply(seq_len(nrow(S)), function(t) sum(S[t, ] < a[t]) + 1L, integer(1L))
  })
  ranks <- unlist(rank_list)

  nb <- min(m + 1L, 10L)
  ## Bin by exact integer arithmetic rather than floating-point breaks. With
  ## `cut()` or a histogram the interval closure decides where a rank sitting
  ## exactly on a break lands, and R and NumPy close intervals on opposite
  ## sides -- which silently broke doobr/doobpy agreement. This form has no
  ## edge cases and is identical in both languages.
  ## NB the parentheses: in R `%/%` binds tighter than `*`, so omitting them
  ## evaluates `nb %/% (m + 1)` first, which is 0 whenever nb < m + 1; every
  ## rank then lands in bin 1 and the test returns NaN.
  bin_of <- function(x)
    tabulate((((as.integer(x) - 1L) * nb) %/% (m + 1L)) + 1L, nbins = nb)
  ## Null bin probabilities are proportional to the number of integer ranks in
  ## each bin. With m + 1 ranks and nb bins these are equal only when nb
  ## divides m + 1; assuming 1/nb otherwise biases the test.
  p0 <- bin_of(seq_len(m + 1L)); p0 <- p0 / sum(p0)

  chi2 <- switch(
    rank_pool,
    steps = suppressWarnings(stats::chisq.test(bin_of(ranks), p = p0)),
    folds = {
      ## the same element as doobpy's r[r.size // 2], which is 0-indexed
      one <- vapply(rank_list, function(r) r[length(r) %/% 2L + 1L], integer(1L))
      suppressWarnings(stats::chisq.test(bin_of(one), p = p0))
    },
    cluster = cluster_rank_test(rank_list, p0, bin_of))

  ## ---- permutation tests on proper scores --------------------------------
  perm <- function(score) {
    p <- vapply(ws, function(W) {
      a <- W[, 1L]; S <- W[, -1L, drop = FALSE]
      f <- if (score == "ES") function(o, d) es_score(o, d)
           else function(o, d) vs_score(o, d, p = vs_p)
      s_obs <- f(a, S)
      s_sim <- vapply(seq_len(ncol(S)), function(j)
        f(S[, j], cbind(S[, -j, drop = FALSE], a)), numeric(1L))
      (sum(s_sim >= s_obs) + 1) / (ncol(S) + 1)
    }, numeric(1L))
    fc <- fisher_combine(p)
    list(pvalues = p, fisher_stat = fc$stat, fisher_df = fc$df,
         fisher_pval = fc$pval, reject = fc$pval < alpha)
  }

  ## ---- band depth --------------------------------------------------------
  p_band <- vapply(ws, function(W) {
    a <- W[, 1L]; S <- W[, -1L, drop = FALSE]
    ctr   <- rowMeans(S)
    d_sim <- sqrt(colSums((S - ctr)^2))
    d_obs <- sqrt(sum((a - ctr)^2))
    (sum(d_sim >= d_obs) + 1) / (ncol(S) + 1)
  }, numeric(1L))
  fb <- fisher_combine(p_band)

  structure(list(
    rank = list(ranks = ranks, chisq = chi2, pool = rank_pool,
                pval = unname(chi2$p.value),
                reject = chi2$p.value < alpha),
    perm_es = perm("ES"),
    perm_vs = perm("VS"),
    band = list(pvalues = p_band, fisher_stat = fb$stat, fisher_df = fb$df,
                fisher_pval = fb$pval, reject = fb$pval < alpha),
    n_folds = K, nsim = m, alpha = alpha),
    class = "doob_calibration")
}

## Cluster-robust rank histogram: keep every rank, but estimate the covariance
## of the bin proportions BETWEEN folds. Ranks at adjacent steps of one fold are
## positively dependent (correlation around 0.35 in the Monte Carlo designs), so
## the pooled chi-square overstates the effective sample size. Treating folds as
## clusters absorbs that without discarding ranks, which keeps the power.
##
## Returns an object shaped like the htest from `chisq.test` so that callers and
## print methods need not know which pooling was used.
cluster_rank_test <- function(rank_list, p0, bin_of) {
  K  <- length(rank_list)
  nb <- length(p0)
  q  <- nb - 1L                                   # simplex: drop one bin
  P  <- t(vapply(rank_list, function(r) bin_of(r) / length(r), numeric(nb)))

  bad <- K <= q + 1L
  if (!bad) {
    d <- colMeans(P)[seq_len(q)] - p0[seq_len(q)]
    V <- stats::cov(P[, seq_len(q), drop = FALSE]) / K
    w <- tryCatch(as.numeric(crossprod(d, solve(V, d))), error = function(e) NA_real_)
    bad <- !is.finite(w) || w < 0
  }
  if (bad) {                                      # too few folds: fall back
    out <- suppressWarnings(stats::chisq.test(bin_of(unlist(rank_list)), p = p0))
    out$method <- paste0(out$method, " (pooled; too few folds for the ",
                         "cluster-robust form)")
    return(out)
  }
  ## Hotelling T^2 -> F, with K clusters and q free components
  fstat <- w * (K - q) / (q * (K - 1L))
  structure(list(statistic = c(F = fstat),
                 parameter = c(df1 = q, df2 = K - q),
                 p.value = stats::pf(fstat, q, K - q, lower.tail = FALSE),
                 method = "Cluster-robust rank histogram (folds as clusters)",
                 data.name = "rank_list"), class = "htest")
}

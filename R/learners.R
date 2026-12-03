#' Learner adapters
#'
#' Matched `model_fn` / `predict_fn` pairs for common learners, in the form
#' [doob_fit()] expects.  Any learner can be used by supplying a pair with these
#' signatures:
#'
#' \preformatted{
#' model_fn(y, y_lags, xreg) -> model
#' predict_fn(model, lags_vec, xreg_row) -> scalar
#' }
#'
#' where `y_lags` is an \eqn{m \times p} matrix with columns named `"lag1"`,
#' `"lag12"` and so on, `lags_vec` is a single named row of it, and `xreg` /
#' `xreg_row` are a matrix and a 1-row matrix or `NULL`.
#'
#' @param y Numeric response vector.
#' @param y_lags Numeric matrix of lagged predictors.
#' @param xreg Numeric matrix of regressors, or `NULL`.
#' @param model A fitted model as returned by the matching `model_fn`.
#' @param lags_vec Named numeric vector of lags for one time point.
#' @param xreg_row A 1-row matrix of regressors, or `NULL`.
#' @param seed Optional seed, for learners that are stochastic.  Supplying one
#'   makes the fit reproducible, which matters: an unseeded random forest gives
#'   different diagnostics on every run.
#' @param kernel,cost,epsilon Passed to [e1071::svm()].
#' @param nrounds,params Passed to `xgboost::xgboost()`.
#' @param ... Further arguments passed to the underlying fitting function.
#'
#' @return `*_model_fn` returns a fitted model; `*_predict_fn` returns a scalar.
#' @name learners
#' @examples
#' set.seed(1)
#' y <- rnorm(50); L <- cbind(lag1 = rnorm(50))
#' m <- lm_model_fn(y, L, NULL)
#' lm_predict_fn(m, c(lag1 = 0.3), NULL)
NULL

#' @rdname learners
#' @export
lm_model_fn <- function(y, y_lags, xreg = NULL) {
  X <- cbind(1, y_lags)
  if (!is.null(xreg)) X <- cbind(X, as.matrix(xreg))
  stats::lm.fit(X, y)
}

#' @rdname learners
#' @export
lm_predict_fn <- function(model, lags_vec, xreg_row = NULL) {
  b <- model$coefficients
  b[is.na(b)] <- 0
  x <- if (is.null(xreg_row)) c(1, lags_vec)
       else c(1, lags_vec, as.numeric(xreg_row))
  as.numeric(b %*% x)
}

#' @rdname learners
#' @export
rf_model_fn <- function(y, y_lags, xreg = NULL, seed = NULL, ...) {
  if (!requireNamespace("randomForest", quietly = TRUE))
    stop("package 'randomForest' is needed for rf_model_fn", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  df <- as.data.frame(y_lags)
  if (!is.null(xreg)) df <- cbind(df, as.data.frame(xreg))
  randomForest::randomForest(x = df, y = y, ...)
}

#' @rdname learners
#' @export
rf_predict_fn <- function(model, lags_vec, xreg_row = NULL) {
  nd <- as.data.frame(t(lags_vec))
  if (!is.null(xreg_row)) nd <- cbind(nd, as.data.frame(xreg_row))
  unname(stats::predict(model, newdata = nd))
}

#' @rdname learners
#' @export
svm_model_fn <- function(y, y_lags, xreg = NULL, kernel = "radial",
                         cost = 1, epsilon = 0.1, ...) {
  if (!requireNamespace("e1071", quietly = TRUE))
    stop("package 'e1071' is needed for svm_model_fn", call. = FALSE)
  df <- as.data.frame(y_lags)
  if (!is.null(xreg)) df <- cbind(df, as.data.frame(xreg))
  e1071::svm(x = df, y = y, kernel = kernel, cost = cost, epsilon = epsilon, ...)
}

#' @rdname learners
#' @export
svm_predict_fn <- function(model, lags_vec, xreg_row = NULL) {
  nd <- as.data.frame(t(lags_vec))
  if (!is.null(xreg_row)) nd <- cbind(nd, as.data.frame(xreg_row))
  unname(stats::predict(model, newdata = nd))
}

#' @rdname learners
#' @export
xgb_model_fn <- function(y, y_lags, xreg = NULL, nrounds = 100L,
                         params = list(), ...) {
  if (!requireNamespace("xgboost", quietly = TRUE))
    stop("package 'xgboost' is needed for xgb_model_fn", call. = FALSE)
  X <- as.matrix(y_lags)
  if (!is.null(xreg)) X <- cbind(X, as.matrix(xreg))
  xgboost::xgboost(data = X, label = y, nrounds = nrounds, params = params,
                   verbose = 0, ...)
}

#' @rdname learners
#' @export
xgb_predict_fn <- function(model, lags_vec, xreg_row = NULL) {
  x <- matrix(as.numeric(lags_vec), nrow = 1L)
  if (!is.null(xreg_row)) x <- cbind(x, as.matrix(xreg_row))
  as.numeric(stats::predict(model, newdata = x))
}

#' GARCH-type conditional-variance learner
#'
#' A conditional-variance adapter for [doob_fit()] that fits a GARCH(1,1), or
#' with `gjr = TRUE` a GJR-GARCH(1,1) with a leverage term, to the first-step
#' residuals by Gaussian quasi-maximum likelihood.  Use it with
#' `var_target = "resid"` and `vlag_source = "res"`, so that it receives the
#' signed residuals as the response and their lags as the state, and with
#' `vlags = 1:p` for a truncation lag `p`.
#'
#' @section The truncated recursion:
#' The single-row predict contract gives the learner a finite window of lagged
#' residuals and no lagged variance, so the GARCH recursion is unrolled into
#' its ARCH(\eqn{\infty}) form and truncated at `p` lags,
#' \deqn{\sigma^2_t = \omega\frac{1-\beta^p}{1-\beta}
#'   + \sum_{j=1}^{p} \beta^{j-1}\bigl(\alpha + \gamma\,
#'     1\{\varepsilon_{t-j}<0\}\bigr)\varepsilon^2_{t-j}
#'   + \beta^p \bar s^2,}
#' with the remainder \eqn{\beta^p\sigma^2_{t-p}} replaced by the sample mean
#' \eqn{\bar s^2} of the squared residuals (the usual backcast).  The
#' truncation error is \eqn{O(\beta^p)}: for a persistence near 0.9, `p = 30`
#' leaves less than 5\% of the weight to the backcast and `p = 50` less than
#' 1\%.  Because every row carries its own window, fitting needs no contiguous
#' sample and works on the cross-fitting training sets as they are.
#'
#' The parameters are constrained to \eqn{\omega > 0}, \eqn{\alpha, \beta,
#' \gamma \ge 0} and \eqn{\alpha + \beta + \gamma/2 < 1}.  `xreg` is accepted
#' for the interface and ignored.
#'
#' @param y Signed first-step residuals (`var_target = "resid"`).
#' @param y_lags Matrix of their lags, columns `lag1`, ..., `lagp`
#'   (`vlag_source = "res"`, `vlags = 1:p`).
#' @param xreg Ignored.
#' @param gjr Logical; add the leverage term \eqn{\gamma}.
#' @param control Passed to [stats::optim()].
#' @param model A fit returned by `garch_model_fn()`.
#' @param lags_vec Named numeric vector of lagged residuals for one time point.
#' @param xreg_row Ignored.
#'
#' @return `garch_model_fn()` returns an object of class `"doob_garch"` with
#'   components `coef` (`omega`, `alpha`, `beta`, `gamma`), `persistence`,
#'   `backcast`, `p`, `loglik` and `convergence`.  `garch_predict_fn()` returns
#'   the conditional variance.
#' @seealso [doob_fit()], [learners]
#' @export
#' @examples
#' set.seed(1)
#' n <- 800; e <- numeric(n); s2 <- 1
#' for (t in 2:n) {
#'   s2 <- 0.1 + 0.1 * e[t - 1]^2 + 0.85 * s2
#'   e[t] <- sqrt(s2) * rnorm(1)
#' }
#' fit <- doob_fit(e + 5, horizon = 10,
#'                 mean_model_fn = lm_model_fn, mlags = 1,
#'                 predict_mean_fn = lm_predict_fn,
#'                 variance_model_fn = garch_model_fn, vlags = 1:30,
#'                 predict_variance_fn = garch_predict_fn,
#'                 var_target = "resid", vlag_source = "res",
#'                 run_md_test = FALSE, eval_folds = FALSE)
#' fit$models$scale$coef
garch_model_fn <- function(y, y_lags, xreg = NULL, gjr = FALSE,
                           control = list()) {
  y <- as.numeric(y)
  L <- as.matrix(y_lags)
  p <- ncol(L)
  if (!any(y < 0, na.rm = TRUE))
    stop("garch_model_fn() needs the signed residuals: use var_target = \"resid\"",
         call. = FALSE)
  if (!any(L < 0, na.rm = TRUE))
    stop("garch_model_fn() needs lags of the signed residuals: use ",
         "vlag_source = \"res\"", call. = FALSE)
  if (!is.null(colnames(L)) && !identical(colnames(L), paste0("lag", seq_len(p))))
    stop("garch_model_fn() needs consecutive lags: use vlags = 1:p", call. = FALSE)

  s2  <- mean(y^2)
  y2  <- y^2
  E2  <- L^2
  E2n <- E2 * (L < 0)

  unpack <- function(th) {
    pers  <- 0.9999 * stats::plogis(th[2L])
    beta  <- pers * stats::plogis(th[3L])
    rest  <- pers - beta
    alpha <- if (gjr) rest * stats::plogis(th[4L]) else rest
    gamma <- if (gjr) 2 * (rest - alpha) else 0
    c(omega = s2 * (1 - pers) * exp(th[1L]), alpha = alpha, beta = beta,
      gamma = gamma)
  }
  nll <- function(th) {
    v <- garch_variance(unpack(th), E2, E2n, s2)
    if (any(!is.finite(v)) || any(v <= 0)) return(1e100)
    sum(log(v) + y2 / v)
  }
  th0 <- c(0, stats::qlogis(0.95 / 0.9999), stats::qlogis(0.9),
           if (gjr) 0 else NULL)
  ctrl <- utils::modifyList(list(maxit = 5000L, reltol = 1e-10), control)
  opt  <- stats::optim(th0, nll, method = "Nelder-Mead", control = ctrl)
  cf   <- unpack(opt$par)

  structure(list(coef = cf,
                 persistence = unname(cf["alpha"] + cf["beta"] + cf["gamma"] / 2),
                 backcast = s2, p = p, gjr = gjr,
                 loglik = -0.5 * (opt$value + length(y) * log(2 * pi)),
                 convergence = opt$convergence),
            class = "doob_garch")
}

#' @rdname garch_model_fn
#' @export
garch_predict_fn <- function(model, lags_vec, xreg_row = NULL) {
  L <- matrix(as.numeric(lags_vec), ncol = model$p)
  garch_variance(model$coef, L^2, L^2 * (L < 0), model$backcast)
}

## Truncated ARCH(infinity) form of the (GJR-)GARCH(1,1) variance; one value
## per row of the lag matrices.  Column j holds lag j.
garch_variance <- function(cf, E2, E2n, s2) {
  p  <- ncol(E2)
  b  <- cf[["beta"]]
  wj <- b^(seq_len(p) - 1L)
  intercept <- if (b < 1) cf[["omega"]] * (1 - b^p) / (1 - b) else cf[["omega"]] * p
  as.numeric(intercept + cf[["alpha"]] * (E2 %*% wj) +
               cf[["gamma"]] * (E2n %*% wj) + b^p * s2)
}

#' @export
print.doob_garch <- function(x, ...) {
  cat(sprintf("%s(1,1) by Gaussian QML, truncated at %d lags\n",
              if (x$gjr) "GJR-GARCH" else "GARCH", x$p))
  print(round(x$coef, 6))
  cat(sprintf("persistence %.4f, log-likelihood %.2f%s\n", x$persistence,
              x$loglik, if (x$convergence != 0) " (optim did not converge)" else ""))
  invisible(x)
}

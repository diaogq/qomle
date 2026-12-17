.r_dist <- function(n, par, family, z) {
  p <- .unpack(par, family, z)
  switch(family,
    normal = rnorm(n, p$mu, p$sigma),
    lognormal =, shifted_lognormal = exp(rnorm(n, p$mu, p$sigma)) - p$c,
    sqrtnormal =, shifted_sqrtnormal = {
      lower <- pnorm(0, p$mu, p$sigma)
      u <- runif(n, lower, 1)
      y <- qnorm(u, p$mu, p$sigma)
      y^2 - p$c
    },
    cubertnormal =, shifted_cubertnormal = rnorm(n, p$mu, p$sigma)^3 - p$c,
    exponential =, shifted_exponential = rexp(n, p$rate) - p$c,
    gamma =, shifted_gamma = rgamma(n, p$shape, scale = p$scale) - p$c,
    weibull =, shifted_weibull = rweibull(n, p$shape, scale = p$scale) - p$c,
    beta = rbeta(n, p$shape1, p$shape2),
    kumaraswamy = (1 - (1 - runif(n))^(1/p$shape2))^(1/p$shape1),
    logitnormal = plogis(rnorm(n, p$mu, p$sigma)),
    probitnormal = pnorm(rnorm(n, p$mu, p$sigma)),
    loglognormal = exp(-exp(rnorm(n, p$mu, p$sigma))),
    cloglognormal = -expm1(-exp(rnorm(n, p$mu, p$sigma))),
    unit_weibull = exp(-rweibull(n, p$shape, p$scale)),
    unit_gamma = exp(-rgamma(n, p$shape, scale = p$scale)),
    location_scale_beta = p$a + (p$b - p$a) * rbeta(n, p$shape1, p$shape2))
}

#' Parametric-bootstrap inference after quantile reconstruction
#'
#' @param object A fitted object returned by [fit_quantile_moments()].
#' @param B Number of bootstrap samples.
#' @param level Confidence level.
#' @param interval Confidence-interval type: percentile, basic, or
#'   bias-corrected (BC, without acceleration).
#' @param refit_selection If `TRUE`, refit all originally requested candidate
#'   families and repeat AIC/BIC selection in every bootstrap sample. If
#'   `FALSE`, refit only the originally selected family.
#' @param seed Optional random-number seed.
#' @param control Optimization controls passed to [fit_quantile_moments()].
#' @param min_success Minimum acceptable proportion of successful replicates.
#' @param parm Optional subset of `"mean"` and `"sd"` for the `confint()`
#'   method.
#' @return An object of class `qomle_bootstrap` containing bootstrap standard
#' errors, confidence intervals, replicates, failure counts, and selection
#' frequencies.
#' @export
bootstrap_quantile_moments <- function(object, B = 1000L, level = 0.95,
    interval = c("percentile", "basic", "bias_corrected"), refit_selection = TRUE,
    seed = NULL, control = list(), min_success = 0.8) {
  if (!inherits(object, "qomle_fit"))
    stop("`object` must be returned by fit_quantile_moments().", call. = FALSE)
  if (length(B) != 1L || !is.finite(B) || B < 2 || B != as.integer(B))
    stop("`B` must be an integer of at least 2.", call. = FALSE)
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("`level` must lie strictly between 0 and 1.", call. = FALSE)
  if (length(min_success) != 1L || min_success <= 0 || min_success > 1)
    stop("`min_success` must lie in (0, 1].", call. = FALSE)
  interval <- match.arg(interval)
  if (!is.null(seed)) set.seed(seed)

  selected_i <- match(object$selected, object$fits$distribution)
  selected_fit <- object$details[[selected_i]]
  if (is.null(selected_fit$par)) stop("Selected fitted parameters are unavailable.", call. = FALSE)
  candidates <- if (isTRUE(refit_selection)) object$fits$distribution else object$selected
  reps <- matrix(NA_real_, nrow = B, ncol = 2L,
                 dimnames = list(NULL, c("mean", "sd")))
  selected <- rep(NA_character_, B)
  messages <- rep("", B)

  for (b in seq_len(B)) {
    ans <- tryCatch({
      x <- .r_dist(object$n, selected_fit$par, object$selected, object$quantiles)
      q <- unname(quantile(x, probs = object$probs, type = 7, names = FALSE))
      fit_quantile_moments(n = object$n, quantiles = q, probs = object$probs,
        distributions = candidates, criterion = object$criterion,
        sd_iqr_bound = object$sd_iqr_bound %||% Inf,
        engine = object$engine %||% "cpp",
        allow_boundary = object$allow_boundary %||% FALSE, control = control)
    }, error = function(e) e)
    if (inherits(ans, "error")) {
      messages[b] <- conditionMessage(ans)
    } else {
      reps[b, ] <- ans$estimate
      selected[b] <- ans$selected
    }
  }

  ok <- stats::complete.cases(reps)
  success_rate <- mean(ok)
  if (success_rate < min_success)
    stop(sprintf("Only %.1f%% of bootstrap replicates succeeded; required %.1f%%.",
                 100 * success_rate, 100 * min_success), call. = FALSE)
  good <- reps[ok, , drop = FALSE]
  ci <- .bootstrap_ci(good, object$estimate, level, interval)
  se <- apply(good, 2, sd)
  bias <- colMeans(good) - object$estimate
  freq <- sort(table(selected[ok]), decreasing = TRUE)
  structure(list(estimate = object$estimate, se = se, bias = bias, ci = ci,
    level = level, interval = interval, replicates = reps,
    selected = selected, selection_frequencies = freq,
    B = B, successful = sum(ok), failed = sum(!ok), success_rate = success_rate,
    failure_messages = sort(table(messages[!ok]), decreasing = TRUE),
    sd_iqr_bound = object$sd_iqr_bound %||% Inf,
    allow_boundary = object$allow_boundary %||% FALSE,
    refit_selection = refit_selection, original_fit = object),
    class = "qomle_bootstrap")
}

.bootstrap_ci <- function(replicates, estimate, level,
    interval = c("percentile", "basic", "bias_corrected")) {
  interval <- match.arg(interval)
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("`level` must lie strictly between 0 and 1.", call. = FALSE)
  good <- as.matrix(replicates)
  good <- good[stats::complete.cases(good), , drop = FALSE]
  if (nrow(good) < 2L)
    stop("At least two successful bootstrap replicates are required.", call. = FALSE)
  if (is.null(colnames(good))) colnames(good) <- names(estimate)
  estimate <- estimate[colnames(good)]
  alpha <- 1-level
  tails <- c(alpha/2, 1-alpha/2)
  pct <- apply(good, 2L, quantile, probs=tails, names=FALSE, type=7)
  if (interval == "percentile") {
    ci <- t(pct)
  } else if (interval == "basic") {
    ci <- cbind(2*estimate-pct[2L,], 2*estimate-pct[1L,])
  } else {
    ci <- t(vapply(seq_len(ncol(good)), function(j) {
      ## Ties equal to the original estimate are not counted below it.
      prop <- mean(good[,j] < estimate[j])
      prop <- min(max(prop, .5/nrow(good)), 1-.5/nrow(good))
      z0 <- qnorm(prop)
      adjusted <- pnorm(2*z0 + qnorm(tails))
      unname(quantile(good[,j], probs=adjusted, type=7))
    }, numeric(2L)))
  }
  dimnames(ci) <- list(colnames(good), c("lower", "upper"))
  ci
}

#' @export
print.qomle_bootstrap <- function(x, ...) {
  cat("Parametric-bootstrap inference for quantile reconstruction\n")
  cat("Successful replicates:", x$successful, "of", x$B,
      sprintf("(%.1f%%)\n", 100*x$success_rate))
  out <- cbind(estimate = x$estimate, bootstrap_se = x$se,
               bias = x$bias, x$ci)
  print(out)
  invisible(x)
}

#' @export
confint.qomle_bootstrap <- function(object, parm, level = object$level,
    interval = object$interval, ...) {
  out <- .bootstrap_ci(object$replicates, object$estimate, level, interval)
  if (!missing(parm)) out <- out[parm, , drop = FALSE]
  out
}


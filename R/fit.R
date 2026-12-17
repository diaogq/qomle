.start_values <- function(family, z) {
  med <- median(z); spread <- max(IQR(z) / 1.349, diff(range(z)) / 4, .Machine$double.eps)
  positive_start <- function(transform, shift = 0) {
    y <- transform(z + shift)
    c(mean(y), log(max(sd(y), spread / max(abs(med), 1), 0.1)))
  }
  switch(family,
    normal = c(med, log(spread)),
    lognormal = positive_start(log),
    shifted_lognormal = c(positive_start(log, -min(z) + spread/2), log(spread/2)),
    sqrtnormal = positive_start(sqrt),
    shifted_sqrtnormal = c(positive_start(sqrt, -min(z) + spread/2), log(spread/2)),
    cubertnormal = positive_start(.signed_cuberoot),
    shifted_cubertnormal = c(positive_start(.signed_cuberoot), 0),
    exponential = log(1/max(med, spread, .Machine$double.eps)),
    shifted_exponential = c(log(1/spread), log(spread/2)),
    gamma = c(0, log(max(med, spread, .Machine$double.eps))),
    shifted_gamma = c(0, log(spread), log(spread/2)),
    weibull = c(0, log(max(med, spread, .Machine$double.eps))),
    shifted_weibull = c(0, log(spread), log(spread/2)),
    beta = c(0, 0),
    kumaraswamy = c(0, 0),
    logitnormal = positive_start(qlogis),
    probitnormal = positive_start(qnorm),
    loglognormal = positive_start(function(x) log(-log(x))),
    cloglognormal = positive_start(function(x) log(-log1p(-x))),
    unit_weibull = {
      y <- -log(z); c(0, log(max(median(y), .Machine$double.eps)))
    },
    unit_gamma = {
      y <- -log(z); c(0, log(max(median(y), .Machine$double.eps)))
    },
    location_scale_beta = c(0, 0, log(spread), log(spread)))
}

.fit_one <- function(family, n, probs, quantiles, control, engine) {
  k <- .npar(family)
  if (length(quantiles) < k)
    return(list(family = family, convergence = 98L,
                message = "Fewer reported quantiles than model parameters."))
  base <- .start_values(family, quantiles)
  all_offsets <- rbind(rep(0, k), rep(log(1.5), k), rep(-log(1.5), k))
  offsets <- all_offsets[seq_len(control$n_starts), , drop = FALSE]
  objective <- function(par) {
    val <- if (engine == "cpp")
      cpp_orderstat_loglik(par, family, as.integer(n), probs, quantiles) else
      .orderstat_loglik_R(par, family, n, probs, quantiles)
    if (is.finite(val)) -val else .Machine$double.xmax^(1/4)
  }
  fits <- lapply(seq_len(nrow(offsets)), function(i) tryCatch(
    optim(base + offsets[i, ], objective, method = if (k == 1L) "BFGS" else "Nelder-Mead",
          control = list(maxit = control$maxit, reltol = control$reltol)),
    error = function(e) list(value = Inf, convergence = 99L, message = conditionMessage(e))))
  values <- vapply(fits, function(x) x$value, numeric(1))
  if (!any(is.finite(values)))
    return(list(family = family, convergence = 99L, message = "All optimization starts failed."))
  fit <- fits[[which.min(values)]]
  ll <- -fit$value
  moments <- .moments(fit$par, family, quantiles)
  unpacked <- .unpack(fit$par, family, quantiles)
  data_scale <- max(diff(range(quantiles)), 1)
  boundary <- FALSE
  if (family %in% c("shifted_lognormal", "shifted_sqrtnormal",
                    "shifted_exponential", "shifted_gamma", "shifted_weibull"))
    boundary <- (unpacked$c + min(quantiles)) < control$boundary_tol * data_scale
  if (family == "shifted_cubertnormal")
    boundary <- min(abs(quantiles + unpacked$c)) < control$boundary_tol * data_scale
  if (family == "location_scale_beta")
    boundary <- min(min(quantiles) - unpacked$a, unpacked$b - max(quantiles)) <
      control$boundary_tol * data_scale
  list(family = family, par = fit$par, parameters = .unpack(fit$par, family, quantiles),
       logLik = ll, npar = k, AIC = -2*ll + 2*k, BIC = -2*ll + log(n)*k,
       mean = unname(moments["mean"]), sd = unname(moments["sd"]),
       convergence = fit$convergence, boundary = boundary,
       message = fit$message %||% "")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

.reported_iqr <- function(quantiles, probs, tolerance = 1e-8) {
  q1 <- which(abs(probs - 0.25) <= tolerance)
  q3 <- which(abs(probs - 0.75) <= tolerance)
  if (length(q1) != 1L || length(q3) != 1L) return(NA_real_)
  unname(quantiles[q3] - quantiles[q1])
}

#' Estimate a sample mean and standard deviation from reported quantiles
#'
#' @param n Sample size.
#' @param quantiles Strictly increasing reported quantiles.
#' @param probs Their probabilities. If omitted, these are inferred from
#'   `scenario`.
#' @param scenario Reporting scenario used to infer `probs`: `"quantiles"`
#'   means first quartile, median, and third quartile; `"range"` means minimum,
#'   median, and maximum; and `"five"` means minimum, first quartile, median,
#'   third quartile, and maximum. `"quartiles"` is retained as an alias for
#'   `"quantiles"`.
#' @param distributions One or more names returned by
#'   [available_distributions()].
#' @param criterion Select the best candidate by `"AIC"` or `"BIC"`.
#' @param sd_iqr_bound Optional upper bound on the fitted population standard
#'   deviation divided by the reported interquartile range. It is used as a
#'   candidate-selection admissibility constraint for all families except the
#'   normal distribution when the first and third quartiles are reported
#'   (`scenario = "quantiles"` or `"five"`). The default `Inf` imposes no
#'   constraint. Candidate estimates and information criteria are retained in
#'   the output even when a candidate exceeds the bound.
#' @param engine Computation engine. `"cpp"` uses the compiled likelihood;
#'   `"R"` retains the version 0.2.1 reference implementation.
#' @param allow_boundary If `TRUE`, converged candidate fits whose estimated
#'   support endpoint is within `boundary_tol` of a reported order statistic
#'   remain eligible for AIC/BIC selection. The boundary diagnostic is always
#'   retained in the candidate table. The default `FALSE` excludes them.
#' @param control List with optimization components `maxit`, `reltol`,
#'   `boundary_tol`, and `n_starts`. The latter is an integer from 1 to 3;
#'   the default of 3 retains the multi-start optimization.
#' @return An object of class `qomle_fit` containing all candidate fits and
#'   the selected mean and standard deviation.
#' @export
fit_quantile_moments <- function(n, quantiles, probs = NULL,
    scenario = c("quantiles", "range", "five", "quartiles"),
    distributions = c("normal", "lognormal", "sqrtnormal", "cubertnormal",
                      "exponential", "gamma", "weibull"),
    criterion = c("AIC", "BIC"), sd_iqr_bound = Inf,
    engine = c("cpp", "R"), allow_boundary = FALSE, control = list()) {
  scenario <- match.arg(scenario)
  if (scenario == "quartiles") scenario <- "quantiles"
  criterion <- match.arg(criterion)
  engine <- match.arg(engine)
  if (!is.logical(allow_boundary) || length(allow_boundary) != 1L ||
      is.na(allow_boundary))
    stop("`allow_boundary` must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(sd_iqr_bound) || length(sd_iqr_bound) != 1L ||
      is.na(sd_iqr_bound) ||
      sd_iqr_bound <= 0)
    stop("`sd_iqr_bound` must be a positive number or Inf.", call. = FALSE)
  if (is.null(probs)) probs <- .infer_probs(quantiles, scenario)
  .check_inputs(n, quantiles, probs)
  families <- .canonical_distributions(distributions)
  defaults <- list(maxit = 5000L, reltol = 1e-10, boundary_tol = 1e-7,
                   n_starts = 3L)
  control <- modifyList(defaults, control)
  if (length(control$n_starts) != 1L || !is.finite(control$n_starts) ||
      control$n_starts != as.integer(control$n_starts) ||
      control$n_starts < 1L || control$n_starts > 3L)
    stop("control$n_starts must be an integer from 1 to 3.", call. = FALSE)
  control$n_starts <- as.integer(control$n_starts)
  fit_list <- lapply(families, .fit_one, n = n, probs = probs,
                     quantiles = quantiles, control = control, engine = engine)
  fit_ok <- vapply(fit_list, function(x) !is.null(x$logLik) && is.finite(x$logLik) &&
                 is.finite(x$mean) && is.finite(x$sd) && identical(x$convergence, 0L) &&
                 (isTRUE(allow_boundary) || !isTRUE(x$boundary)), logical(1))
  if (!any(fit_ok)) stop("No candidate distribution produced a finite fit.", call. = FALSE)
  reported_iqr <- .reported_iqr(quantiles, probs)
  sd_iqr_ratio <- vapply(fit_list, function(x) {
    if (!is.finite(reported_iqr) || reported_iqr <= 0 ||
        is.null(x$sd) || !is.finite(x$sd)) return(NA_real_)
    x$sd / reported_iqr
  }, numeric(1))
  constrained <- is.finite(sd_iqr_bound) && is.finite(reported_iqr)
  sd_iqr_admissible <- rep(TRUE, length(families))
  if (constrained) {
    nonnormal <- families != "normal"
    sd_iqr_admissible[nonnormal] <- is.finite(sd_iqr_ratio[nonnormal]) &
      sd_iqr_ratio[nonnormal] <= sd_iqr_bound
  }
  ok <- fit_ok & sd_iqr_admissible
  if (!any(ok))
    stop("No candidate distribution satisfied the fit and SD/IQR constraints.",
         call. = FALSE)
  tab <- do.call(rbind, lapply(fit_list, function(x) data.frame(
    distribution = x$family, mean = x$mean %||% NA_real_, sd = x$sd %||% NA_real_,
    logLik = x$logLik %||% NA_real_, npar = x$npar %||% .npar(x$family),
    AIC = x$AIC %||% NA_real_, BIC = x$BIC %||% NA_real_,
    convergence = x$convergence %||% 99L, boundary = x$boundary %||% NA,
    message = x$message %||% "",
    stringsAsFactors = FALSE)))
  tab$reported_IQR <- reported_iqr
  tab$sd_IQR_ratio <- sd_iqr_ratio
  tab$sd_IQR_bound <- sd_iqr_bound
  tab$sd_IQR_admissible <- sd_iqr_admissible
  tab$eligible <- ok
  eligible <- which(ok)
  best_i <- eligible[which.min(tab[[criterion]][eligible])]
  structure(list(n = n, quantiles = quantiles, probs = probs,
                 criterion = criterion, fits = tab, details = fit_list,
                 reported_IQR = reported_iqr, sd_iqr_bound = sd_iqr_bound,
                 engine = engine, allow_boundary = allow_boundary,
                 selected = tab$distribution[best_i], estimate = c(mean = tab$mean[best_i],
                                                                   sd = tab$sd[best_i])),
            class = "qomle_fit")
}

#' @export
print.qomle_fit <- function(x, ...) {
  cat("Quantile-based moment reconstruction\n")
  cat("Selected distribution (", x$criterion, "): ", x$selected, "\n", sep = "")
  cat("Estimated mean:", format(x$estimate["mean"], digits = 6), "\n")
  cat("Estimated SD:  ", format(x$estimate["sd"], digits = 6), "\n")
  if (is.finite(x$sd_iqr_bound %||% Inf))
    cat("SD/IQR selection bound:", format(x$sd_iqr_bound, digits = 6), "\n")
  if (isTRUE(x$allow_boundary)) {
    cat("Boundary candidates allowed: yes\n")
    selected_i <- match(x$selected, x$fits$distribution)
    if (isTRUE(x$fits$boundary[selected_i]))
      cat("Warning: the selected candidate is a boundary fit.\n")
  }
  invisible(x)
}

#' @export
summary.qomle_fit <- function(object, ...) {
  ans <- object$fits[order(object$fits[[object$criterion]], na.last = TRUE), ]
  attr(ans, "selected") <- object$selected
  attr(ans, "criterion") <- object$criterion
  ans
}


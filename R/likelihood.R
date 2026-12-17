#' Joint working log-likelihood of reported sample quantiles
#'
#' Uses exact order-statistic contributions whenever a Type 7 quantile has an
#' integer rank. For an interpolated Type 7 quantile, it uses the rank-based
#' working likelihood described in the accompanying methodology.
#'
#' @param par Unconstrained parameter vector for the selected family.
#' @param family Canonical distribution name.
#' @param n Sample size.
#' @param probs Reported cumulative probabilities.
#' @param quantiles Reported quantile values.
#' @param engine Computation engine: `"cpp"` uses the compiled likelihood and
#'   `"R"` uses the reference implementation from version 0.2.1.
#' @return The log-likelihood, excluding its parameter-free combinatorial term.
#' @export
orderstat_loglik <- function(par, family, n, probs, quantiles,
                             engine = c("cpp", "R")) {
  .check_inputs(n, quantiles, probs)
  family <- .canonical_distributions(family)
  if (length(family) != 1L) stop("`family` must identify one distribution.", call. = FALSE)
  if (length(par) != .npar(family)) return(-Inf)
  engine <- match.arg(engine)
  if (engine == "cpp")
    return(cpp_orderstat_loglik(par, family, as.integer(n), probs, quantiles))
  .orderstat_loglik_R(par, family, n, probs, quantiles)
}

.orderstat_loglik_R <- function(par, family, n, probs, quantiles) {
  h <- 1 + (n - 1) * probs
  r <- floor(h + 1e-12)
  exact <- abs(h - round(h)) < 1e-10
  r[exact] <- round(h[exact])
  logF <- .dist_eval(quantiles, par, family, quantiles, "cdf", TRUE)
  logS <- .dist_eval(quantiles, par, family, quantiles, "survival", TRUE)
  logf <- .dist_eval(quantiles, par, family, quantiles, "density", TRUE)
  if (any(is.nan(c(logF, logS, logf)))) return(-Inf)
  ll <- (r[1] - as.integer(exact[1])) * logF[1]
  if (exact[1]) ll <- ll + logf[1]
  if (length(r) > 1L) for (j in 2:length(r)) {
    count <- r[j] - r[j - 1] - as.integer(exact[j])
    if (count < 0) return(-Inf)
    loggap <- .logspace_sub(logF[j], logF[j - 1])
    if (count > 0) ll <- ll + count * loggap
    if (exact[j]) ll <- ll + logf[j]
  }
  ll <- ll + (n - r[length(r)]) * logS[length(r)]
  if (!is.finite(ll)) -Inf else ll
}


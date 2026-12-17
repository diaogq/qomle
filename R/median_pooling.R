.weighted_median <- function(x, w) {
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= 0.5)[1L]]
}

.weighted_quantile_step <- function(x, w, p) {
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= p)[1L]]
}

#' Direct median-based pooling across studies
#'
#' @param medians Study-specific medians for a one-group analysis, or
#' study-specific differences of medians for a two-group analysis.
#' @param weights Optional positive study weights, commonly sample sizes. If
#' omitted, the median-of-medians method is used; otherwise, the weighted
#' median-of-medians method is used.
#' @param level Confidence level.
#' @param exact If `TRUE`, use an exact binomial sign-test interval for the
#' unweighted method. If `FALSE`, use the normal approximation. Weighted
#' analyses use the corresponding weighted-sign normal approximation.
#' @param estimand Label for the target: `"median"` or
#' `"difference_of_medians"`.
#' @return A list containing the pooled estimate, confidence interval, method
#' name, and study count.
#' @export
pool_medians <- function(medians, weights = NULL, level = 0.95,
    exact = FALSE, estimand = c("median", "difference_of_medians")) {
  estimand <- match.arg(estimand)
  if (!is.numeric(medians) || length(medians) < 2L || any(!is.finite(medians)))
    stop("`medians` must contain at least two finite values.", call. = FALSE)
  if (length(level) != 1L || level <= 0 || level >= 1)
    stop("`level` must lie strictly between 0 and 1.", call. = FALSE)
  k <- length(medians); alpha <- 1-level
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != k ||
        any(!is.finite(weights)) || any(weights <= 0))
      stop("`weights` must be positive finite values matching `medians`.", call. = FALSE)
  }
  if (!isTRUE(exact)) {
    delta <- min(0.5, qnorm(0.5*level+0.5)/(2*sqrt(k)))
    p <- c(0.5-delta,0.5,0.5+delta)
    vals <- if (is.null(weights)) unname(quantile(medians,p,type=7)) else
      vapply(p,function(pp).weighted_quantile_step(medians,weights,pp),numeric(1))
    cov <- level
  } else {
    Tvals <- 0:floor(k/2)
    coverages <- 1-2*stats::pbinom(Tvals,k,.5)
    eligible <- coverages[coverages>=level]
    if (!length(eligible))
      stop(sprintf("Not enough studies: maximum exact coverage is %.4f.",coverages[1]),call.=FALSE)
    cov <- min(eligible); ind <- which(coverages==cov)[1L]
    if (is.null(weights)) {
      xs <- sort(medians)
      vals <- c(xs[ind],unname(quantile(medians,.5,type=7)),xs[k-ind])
    } else {
      p <- c(ind/k,.5,(k-ind+1)/k)
      vals <- vapply(p,function(pp).weighted_quantile_step(medians,weights,pp),numeric(1))
    }
  }
  est <- vals[2]; ci <- c(lower=vals[1],upper=vals[3])
  method <- if (is.null(weights)) {
    if (estimand=="median") "McGrath2019_MM" else "McGrath2020_MDM"
  } else {
    if (estimand=="median") "McGrath2019_WM" else "McGrath2020_WMDM"
  }
  structure(list(estimate=unname(est),ci=ci,level=level,coverage=cov,
    method=method,estimand=estimand,k=k,weights=weights),class="qomle_median_pool")
}


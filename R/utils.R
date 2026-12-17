.signed_cuberoot <- function(x) sign(x) * abs(x)^(1 / 3)

.logspace_sub <- function(logx, logy) {
  logy <- rep_len(logy, length(logx))
  out <- rep(-Inf, length(logx))
  ok <- is.finite(logx) & (logy < logx)
  out[ok] <- logx[ok] + log1p(-exp(logy[ok] - logx[ok]))
  out[is.finite(logx) & is.infinite(logy) & logy < 0] <-
    logx[is.finite(logx) & is.infinite(logy) & logy < 0]
  out
}

.check_inputs <- function(n, quantiles, probs) {
  if (length(n) != 1L || !is.finite(n) || n < 2 || n != as.integer(n))
    stop("`n` must be one integer of at least 2.", call. = FALSE)
  if (!is.numeric(quantiles) || length(quantiles) < 2L || any(!is.finite(quantiles)))
    stop("`quantiles` must contain at least two finite numeric values.", call. = FALSE)
  if (!is.numeric(probs) || length(probs) != length(quantiles) ||
      any(!is.finite(probs)) || any(probs < 0 | probs > 1))
    stop("`probs` must have the same length as `quantiles` and lie in [0, 1].", call. = FALSE)
  if (is.unsorted(probs, strictly = TRUE) || is.unsorted(quantiles, strictly = TRUE))
    stop("`probs` and `quantiles` must both be strictly increasing.", call. = FALSE)
  invisible(TRUE)
}

.infer_probs <- function(quantiles, scenario) {
  scenario <- match.arg(scenario, c("quantiles", "range", "five", "quartiles"))
  if (scenario == "quartiles") scenario <- "quantiles"
  if (scenario == "quantiles" && length(quantiles) == 3L)
    return(c(0.25, 0.5, 0.75))
  if (scenario == "range" && length(quantiles) == 3L)
    return(c(0, 0.5, 1))
  if (scenario == "five" && length(quantiles) == 5L)
    return(c(0, 0.25, 0.5, 0.75, 1))
  stop("The number of quantiles does not match `scenario`.", call. = FALSE)
}


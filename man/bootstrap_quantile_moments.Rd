\name{bootstrap_quantile_moments}
\alias{bootstrap_quantile_moments}
\alias{print.qomle_bootstrap}
\alias{confint.qomle_bootstrap}
\title{Parametric-bootstrap inference after quantile reconstruction}
\usage{
bootstrap_quantile_moments(object, B = 1000L, level = 0.95,
  interval = c("percentile", "basic", "bias_corrected"),
  refit_selection = TRUE,
  seed = NULL, control = list(), min_success = 0.8)

\method{print}{qomle_bootstrap}(x, ...)

\method{confint}{qomle_bootstrap}(object, parm, level = object$level,
  interval = object$interval, ...)
}
\arguments{
  \item{object}{A fitted object returned by \code{fit_quantile_moments()}, or
  a bootstrap object for the \code{confint} method.}
  \item{B}{Number of bootstrap samples.}
  \item{level}{Confidence level. For \code{confint()}, the requested level is
  recalculated from the stored successful bootstrap replicates without
  rerunning the bootstrap.}
  \item{interval}{\code{"percentile"}, \code{"basic"}, or
  \code{"bias_corrected"}. The last option is the bias-corrected (BC)
  interval without an acceleration correction. For \code{confint()}, this may
  differ from the interval stored in the original bootstrap object; endpoints
  are recalculated from the same stored replicates.}
  \item{refit_selection}{If true, refit all originally requested families and
  repeat AIC/BIC selection in every bootstrap sample. If false, refit only the
  originally selected family.}
  \item{seed}{Optional random-number seed.}
  \item{control}{Optimization controls passed to
  \code{fit_quantile_moments()}.}
  \item{min_success}{Minimum acceptable proportion of successful replicates.}
  \item{x}{A bootstrap object.}
  \item{parm}{Optional subset of \code{"mean"} and \code{"sd"}.}
  \item{...}{Additional arguments, currently unused.}
}
\value{An object of class \code{qomle_bootstrap} containing bootstrap
standard errors, bias estimates, confidence intervals, replicate estimates,
failure diagnostics, and model-selection frequencies.}
\description{Generates samples from the originally selected fitted family,
reconstructs the same reported summary, and repeats parameter estimation. By
default, candidate-family selection is repeated within every bootstrap sample.
The SD/IQR bound stored in the original fitted object is applied to every
bootstrap refit. Because replicate estimates are retained, \code{confint()}
can subsequently calculate percentile, basic, or bias-corrected percentile
intervals at another confidence level without generating new samples.}
\examples{
fit <- fit_quantile_moments(101, c(1.1, 1.95, 3.42),
  distributions = c("lognormal", "sqrtnormal"))
boot <- bootstrap_quantile_moments(fit, B = 20, seed = 1)
boot
confint(boot)
confint(boot, level = 0.90, interval = "basic")
}


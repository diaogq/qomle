\name{fit_quantile_moments}
\alias{fit_quantile_moments}
\alias{print.qomle_fit}
\alias{summary.qomle_fit}
\title{Estimate sample moments from reported quantiles}
\usage{
fit_quantile_moments(n, quantiles, probs = NULL,
  scenario = c("quantiles", "range", "five", "quartiles"),
  distributions = c("normal", "lognormal", "sqrtnormal", "cubertnormal",
    "exponential", "gamma", "weibull"),
  criterion = c("AIC", "BIC"), sd_iqr_bound = Inf,
  engine = c("cpp", "R"), allow_boundary = FALSE, control = list())

\method{print}{qomle_fit}(x, ...)

\method{summary}{qomle_fit}(object, ...)
}
\arguments{
  \item{n}{Sample size.}
  \item{quantiles}{Strictly increasing reported quantile values.}
  \item{probs}{Probabilities corresponding to \code{quantiles}. If omitted,
  they are inferred from \code{scenario}.}
  \item{scenario}{Reporting scenario used when \code{probs} is omitted:
  \code{"quantiles"} represents
  \eqn{\{Q_1, Q_2, Q_3\}} with probabilities
  \eqn{\{0.25,0.50,0.75\}}; \code{"range"} represents
  \eqn{\{X_{(1)},Q_2,X_{(n)}\}} with probabilities
  \eqn{\{0,0.50,1\}}; and \code{"five"} represents
  \eqn{\{X_{(1)},Q_1,Q_2,Q_3,X_{(n)}\}} with probabilities
  \eqn{\{0,0.25,0.50,0.75,1\}}. Values must be passed in this increasing
  order. \code{"quartiles"} is a backward-compatible alias for
  \code{"quantiles"}.}
  \item{distributions}{One or more implemented candidate distribution names.}
  \item{criterion}{Select the best candidate by AIC or BIC.}
  \item{sd_iqr_bound}{Optional positive upper bound on the fitted population
  SD divided by the reported IQR. For quartile and five-element summaries,
  nonnormal candidates exceeding the bound remain in the candidate table but
  are ineligible for selection. The normal candidate is exempt. The default
  \code{Inf} imposes no bound. The bound is not applied to the range scenario,
  for which the IQR is unavailable.}
  \item{engine}{Computation engine. \code{"cpp"} uses the compiled likelihood;
  \code{"R"} retains the version 0.2.1 reference implementation.}
  \item{allow_boundary}{Logical. If \code{TRUE}, converged fits whose estimated
  support endpoint is within \code{boundary_tol} of a reported order statistic
  remain eligible for AIC/BIC selection. Their boundary diagnostic is retained.
  The default \code{FALSE} excludes such candidates.}
  \item{control}{Optimization controls \code{maxit}, \code{reltol},
  \code{boundary_tol}, and \code{n_starts}. The latter is an integer from
  1 to 3 and defaults to 3.}
  \item{x,object}{A fitted \code{qomle_fit} object.}
  \item{...}{Additional arguments, currently unused.}
}
\value{A \code{qomle_fit} object containing the selected estimates, a table
of all candidate fits, and detailed fitted parameters.}
\description{Fits each requested family by maximizing the joint
order-statistic likelihood and reconstructs the arithmetic mean and standard
deviation. The best admissible family is selected using AIC or BIC. The
candidate table includes the fitted mean, SD, AIC, SD/IQR ratio, and indicators
showing whether each candidate satisfies the optional SD/IQR bound and is
eligible for selection.}
\examples{
fit <- fit_quantile_moments(101, c(1.1, 1.95, 3.42), scenario = "quantiles",
  distributions = c("lognormal", "sqrtnormal"), criterion = "BIC")
fit
summary(fit)

bounded <- fit_quantile_moments(101, c(1.1, 1.95, 3.42),
  distributions = c("normal", "lognormal", "gamma", "weibull"),
  sd_iqr_bound = 5)
summary(bounded)
}


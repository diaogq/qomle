\name{estimate_published_methods}
\alias{estimate_published_methods}
\title{Apply published estimators of the mean and standard deviation}
\usage{
estimate_published_methods(n, quantiles,
  scenario = c("quantiles", "range", "five", "quartiles"),
  methods = available_methods(),
  qe_distributions = c("normal", "lognormal", "gamma", "weibull", "beta"),
  tang_selection = c("sse", "sae"),
  n_mc = NULL, seed = NULL)
}
\arguments{
  \item{n}{Sample size.}
  \item{quantiles}{Reported values in the order required by \code{scenario}.}
  \item{scenario}{\code{"quantiles"} for \code{c(q1, median, q3)},
  \code{"range"} for \code{c(minimum, median, maximum)}, or \code{"five"}
  for \code{c(minimum, q1, median, q3, maximum)}.}
  \item{methods}{One or more identifiers returned by
  \code{available_methods()}.}
  \item{qe_distributions}{Candidate families for \code{"McGrath2020_QE"},
  \code{"Tang2026_wQE"}, and \code{"Tang2026_MDE"}.}
  \item{tang_selection}{Candidate-family selection criterion for the Tang et
  al. methods: unweighted residual sum of squares (\code{"sse"}, default) or
  sum of absolute errors (\code{"sae"}).}
  \item{n_mc}{Optional Monte Carlo sample size for inverse Box--Cox moments.
  If \code{NULL}, the reference-software defaults are used: \code{n + 1000}
  for BC and 10,000 for MLN.}
  \item{seed}{Optional random-number seed for reproducible BC and MLN results.}
}
\value{A data frame containing the estimated mean, standard deviation, and
status for every requested method. Method-specific fitting information is in
the \code{details} attribute.}
\description{Provides a common interface to the methods discussed in the
manuscript introduction. Method identifiers use the first author's surname and
publication year. The two Shi et al. publications from 2020 are distinguished
by the suffixes \code{normal} and \code{lognormal}.}
\details{
The available identifiers are \code{"Hozo2005"}, \code{"Wan2014"},
\code{"Luo2018"}, \code{"Shi2020_normal"},
\code{"Shi2020_lognormal"}, \code{"McGrath2020_QE"},
\code{"McGrath2020_BC"}, \code{"Cai2021_MLN"},
\code{"Tang2026_wQE"}, and \code{"Tang2026_MDE"}.

\code{Hozo2005} is restricted to the range scenario. The log-normal, BC, and
MLN methods require positive reported values. A method that is inapplicable or
fails numerically is retained in the output with \code{status = "error"}.

The Tang et al. methods reproduce the authors' standalone R implementation,
including its moment-based starting values, bounded \code{L-BFGS-B}
optimization, parameter bounds, and post-fit SSE/SAE family selection for the
original candidate families. The optional \code{loglognormal} and
\code{cloglognormal} candidates extend the same QE and Tang criteria using the
corresponding transformed-normal quantiles, densities, moments, and analogous
transformed-scale bounds.
}
\references{
Hozo SP, Djulbegovic B, Hozo I (2005). BMC Medical Research Methodology 5:13.

Wan X, Wang W, Liu J, Tong T (2014). BMC Medical Research Methodology 14:135.

Luo D, Wan X, Liu J, Tong T (2018). Statistical Methods in Medical Research
27:1785--1805.

Shi J, Luo D, Weng H, et al. (2020). Research Synthesis Methods 11:641--654.

Shi J, Tong T, Wang Y, Genton MG (2020). Statistics and Its Interface
13:519--531.

McGrath S, Zhao X, Steele R, et al. (2020). Statistical Methods in Medical
Research 29:2520--2537.

Cai S, Zhou J, Pan J (2021). Statistical Methods in Medical Research
30:2701--2719.

Tang X, Tong T, Zhang X, Chu H (2026). Research Synthesis Methods
17:958--975. \doi{10.1017/rsm.2026.10090}.
}
\examples{
estimate_published_methods(101, c(1.1, 1.95, 3.42),
  scenario = "quantiles",
  methods = c("Wan2014", "Luo2018", "McGrath2020_QE"),
  qe_distributions = c("normal", "lognormal"))
}


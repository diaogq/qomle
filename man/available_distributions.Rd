\name{available_distributions}
\alias{available_distributions}
\title{List implemented candidate distributions}
\usage{available_distributions()}
\value{A character vector of canonical distribution names.}
\description{Lists distribution families that may be supplied to
\code{fit_quantile_moments()}. Unit-interval families include beta,
Kumaraswamy, logit-normal, probit-normal, log-log transformed normal,
complementary-log-log transformed normal, unit-Weibull, and unit-Gamma.
Unit-Weibull and unit-Gamma are defined by \eqn{X=\exp(-Y)}, where \eqn{Y}
has the named positive-support distribution. These continuous families require
reported quantiles strictly between zero and one.}


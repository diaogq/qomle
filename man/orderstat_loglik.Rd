\name{orderstat_loglik}
\alias{orderstat_loglik}
\title{Joint working log-likelihood of reported quantiles}
\usage{orderstat_loglik(par, family, n, probs, quantiles,
  engine = c("cpp", "R"))}
\arguments{
  \item{par}{Unconstrained parameter vector.}
  \item{family}{One canonical distribution name.}
  \item{n}{Sample size.}
  \item{probs}{Reported cumulative probabilities.}
  \item{quantiles}{Reported quantile values.}
  \item{engine}{Computation engine: \code{"cpp"} uses the compiled likelihood
  and \code{"R"} uses the reference implementation from version 0.2.1.}
}
\value{The log-likelihood excluding the parameter-free combinatorial term.}
\description{Uses exact order-statistic contributions at integer Type 7 ranks
and the rank-based working likelihood at interpolated ranks.}


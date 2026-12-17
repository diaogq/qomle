\name{pool_medians}
\alias{pool_medians}
\title{Direct median-based pooling across studies}
\usage{
pool_medians(medians, weights = NULL, level = 0.95, exact = FALSE,
  estimand = c("median", "difference_of_medians"))
}
\arguments{
  \item{medians}{Study-specific medians for a one-group analysis, or
  study-specific differences of medians for a two-group analysis.}
  \item{weights}{Optional positive study weights, commonly sample sizes.}
  \item{level}{Confidence level.}
  \item{exact}{Use the exact binomial sign-test construction; otherwise use
  its normal approximation, which is the default.}
  \item{estimand}{\code{"median"} or \code{"difference_of_medians"}.}
}
\value{A list containing the pooled estimate, confidence interval, method
identifier, theoretical coverage, and study count.}
\description{Pools medians directly without converting them to means. The
unweighted and weighted procedures implement the median-of-medians methods of
McGrath et al. (2019), with the analogous difference-of-medians methods of
McGrath et al. (2020). Confidence intervals invert a sign test or its weighted
analogue. Weighted quantiles are evaluated through the inverse weighted
empirical distribution function, avoiding an external package dependency.}
\references{
McGrath S, Zhao X, Qin ZZ, Steele R, Benedetti A (2019). One-sample aggregate
data meta-analysis of medians. \emph{Statistics in Medicine}, 38:969--984.

McGrath S, Sohn H, Steele R, Benedetti A (2020). Meta-analysis of the
difference of medians. \emph{Biometrical Journal}, 62:69--98.
}
\examples{
med <- c(5.2, 4.8, 6.1, 5.5, 4.9)
pool_medians(med)
pool_medians(med, weights = c(40, 80, 55, 120, 60))
}


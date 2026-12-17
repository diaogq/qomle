# qomle

**Authors:** Guoqing Diao (`gdiao@gwu.edu`) and Margaret Gamalo (`Margaret.Gamalo@pfizer.com`)  
**Maintainer:** Guoqing Diao (`gdiao@gwu.edu`)

Version 0.5.3 uses a compiled C++ order-statistic likelihood by default. The
version 0.2.1 reference implementation remains available with `engine = "R"`
in `fit_quantile_moments()` and `orderstat_loglik()` for validation and
reproducibility.

`qomle` reconstructs a sample mean and standard deviation from reported
sample quantiles using a joint order-statistic likelihood. Candidate
distributions can be restricted by the user and compared by AIC or BIC.

## Candidate distributions

Use `available_distributions()` to list the implemented families. Along with
the real-line and positive-support families, version 0.4.0 supports the
following distributions for continuous proportions strictly inside `(0, 1)`:

| Name | Definition |
|---|---|
| `beta` | Standard two-shape beta distribution |
| `kumaraswamy` | CDF `1 - (1 - x^a)^b` |
| `logitnormal` | `logit(X)` is normal |
| `probitnormal` | `qnorm(X)` is normal |
| `loglognormal` | `log(-log(X))` is normal |
| `cloglognormal` | `log(-log(1-X))` is normal |
| `unit_weibull` | `X = exp(-Y)`, with Weibull `Y` |
| `unit_gamma` | `X = exp(-Y)`, with Gamma `Y` |

The four-parameter `location_scale_beta` family instead estimates finite lower
and upper support endpoints. The unit-interval families are continuous and do
not model point masses at exactly zero or one.

```r
fit_p <- fit_quantile_moments(
  n = 500,
  quantiles = c(0.12, 0.34, 0.67),
  scenario = "quantiles",
  distributions = c("beta", "kumaraswamy", "logitnormal", "unit_gamma"),
  criterion = "BIC"
)
```

## Installation

Install the released version directly from GitHub:

```r
install.packages("remotes")
remotes::install_github(
  "diaogq/qomle@v0.5.3",
  upgrade = "never",
  build_vignettes = FALSE
)
```

Then verify the installation:

```r
library(qomle)
packageVersion("qomle")
```

To install a downloaded source tarball instead, replace the example path with
the location of the downloaded file:

```r
install.packages(
  "path/to/qomle_0.5.3.tar.gz",
  repos = NULL,
  type = "source"
)
```

Because `qomle` contains C++ code, installation from source requires a working
C++ toolchain (Rtools on Windows, Xcode Command Line Tools on macOS, or the
appropriate compiler and R development packages on Linux).

## Example

```r
library(qomle)

# Only compare log-normal and square-root-normal models.
fit <- fit_quantile_moments(
  n = 101,
  quantiles = c(1.10, 1.95, 3.42),
  scenario = "quantiles",
  distributions = c("lognormal", "sqrtnormal"),
  criterion = "BIC"
)

fit
summary(fit)
```

## Reporting scenarios

The `scenario` argument identifies the reported statistics and supplies their
cumulative probabilities when `probs` is omitted. Values must be entered in
increasing order.

| `scenario` | Values supplied in `quantiles` | Implied `probs` | Elements |
|---|---|---|---:|
| `"quantiles"` | `c(q1, median, q3)` | `c(0.25, 0.50, 0.75)` | 3 |
| `"range"` | `c(minimum, median, maximum)` | `c(0, 0.50, 1)` | 3 |
| `"five"` | `c(minimum, q1, median, q3, maximum)` | `c(0, 0.25, 0.50, 0.75, 1)` | 5 |

These are, respectively, the three-element interquartile summary, the
three-element range summary, and the full five-number summary. The former name
`"quartiles"` remains available as an alias for `"quantiles"`.

```r
# First quartile, median, and third quartile
fit_q <- fit_quantile_moments(
  n = 101,
  quantiles = c(1.10, 1.95, 3.42),
  scenario = "quantiles",
  distributions = c("lognormal", "sqrtnormal")
)

# Minimum, median, and maximum
fit_r <- fit_quantile_moments(
  n = 101,
  quantiles = c(0.35, 1.95, 11.8),
  scenario = "range",
  distributions = c("lognormal", "gamma", "weibull")
)

# Minimum, first quartile, median, third quartile, and maximum
fit_f <- fit_quantile_moments(
  n = 101,
  quantiles = c(0.35, 1.10, 1.95, 3.42, 11.8),
  scenario = "five",
  distributions = c("lognormal", "gamma", "weibull")
)
```

Five-number summaries are accepted directly:

```r
fit5 <- fit_quantile_moments(
  n = 101,
  quantiles = c(0.35, 1.10, 1.95, 3.42, 11.8),
  scenario = "five",
  distributions = c("lognormal", "shifted_lognormal", "gamma", "weibull"),
  criterion = "AIC"
)
```

When `probs` is supplied explicitly, `scenario` is ignored for probability
construction. Type 7 quantiles at integer ranks use the exact joint
order-statistic likelihood; interpolated ranks use the documented rank-based
working likelihood.

Candidate fits with optimizer failure or an estimated support boundary within
`boundary_tol` of a reported quantile remain visible in `summary(fit)` but are
not eligible for automatic AIC/BIC selection. This is especially important for
free location parameters in transformed families, whose likelihood can be
nearly singular at a reported order statistic.

Boundary candidates may be retained as a sensitivity analysis with
`allow_boundary = TRUE`. Their `boundary` flag remains visible, and the print
method warns when the selected candidate is a boundary fit. The default is
`FALSE` because standard likelihood and BIC regularity conditions may fail at
an estimated support boundary. Bootstrap refits inherit this option.

## Optional SD/IQR stability bound

For quartile and five-element summaries, users may impose an upper bound on
the fitted population SD divided by the reported IQR. The default is unbounded.

```r
fit_bounded <- fit_quantile_moments(
  n = 200,
  quantiles = c(0.256, 2.551, 11.569),
  scenario = "quantiles",
  distributions = c("normal", "lognormal", "gamma", "weibull"),
  sd_iqr_bound = 5
)

summary(fit_bounded)[, c(
  "distribution", "mean", "sd", "AIC", "sd_IQR_ratio",
  "sd_IQR_admissible", "eligible"
)]
```

The normal candidate is exempt from the bound. A nonnormal candidate exceeding
the bound retains its unconstrained mean, SD, likelihood, AIC, BIC, and
SD/IQR ratio in the candidate table, but is ineligible for automatic selection.
This preserves the candidate-level results for diagnostics. The bound is not
applied to the range scenario because its reported summary does not contain an
IQR. Bootstrap refits automatically reuse the bound from the original fit.

## Parametric-bootstrap inference

Bootstrap standard errors and confidence intervals can be obtained from a
fitted proposed model. By default, the package refits every originally
requested family and repeats AIC or BIC selection in each bootstrap sample:

```r
boot <- bootstrap_quantile_moments(
  fit,
  B = 1000,
  level = 0.95,
  interval = "percentile",
  refit_selection = TRUE,
  seed = 2026
)

boot
confint(boot)
boot$selection_frequencies
```

The bootstrap replicates are stored in the returned object. Alternative
confidence levels and interval constructions can therefore be obtained without
rerunning the bootstrap:

```r
confint(boot, level = 0.90, interval = "basic")
confint(boot, level = 0.95, interval = "bias_corrected")
```

The returned object records the bootstrap standard errors and bias estimates,
confidence intervals, all replicate estimates, model-selection frequencies,
and optimization failures. Setting `refit_selection = FALSE` gives inference
conditional on the originally selected family.

Available intervals are `"percentile"`, `"basic"`, and
`"bias_corrected"`; the last is the bias-corrected (BC) interval without the
jackknife acceleration used in BCa intervals.

## Direct median-based procedures

Study medians can also be pooled directly, without conversion to means. The
unweighted implementation is the median-of-medians method; providing sample
sizes or other positive weights gives the weighted-median-of-medians method.
The same function handles study-specific differences of medians.

```r
study_medians <- c(5.2, 4.8, 6.1, 5.5, 4.9)
sample_sizes <- c(40, 80, 55, 120, 60)

pool_medians(study_medians)
pool_medians(study_medians, weights = sample_sizes)

median_differences <- c(1.2, 0.7, 1.5, 0.4, 1.0)
pool_medians(
  median_differences,
  estimand = "difference_of_medians"
)
```

Confidence intervals invert the sign test, using its normal approximation by
default. Set `exact = TRUE` for the exact binomial construction. Weighted
quantiles are evaluated using the inverse weighted empirical distribution.

## Published comparison methods

The package also provides a common interface to the existing methods discussed
in the manuscript Introduction:

```r
available_methods()

comparisons <- estimate_published_methods(
  n = 101,
  quantiles = c(1.10, 1.95, 3.42),
  scenario = "quantiles",
  methods = c(
    "Wan2014", "Luo2018", "Shi2020_normal", "Shi2020_lognormal",
    "McGrath2020_QE", "McGrath2020_BC", "Cai2021_MLN",
    "Tang2026_wQE", "Tang2026_MDE"
  ),
  qe_distributions = c("normal", "lognormal"),
  seed = 2026
)
```

The implemented names are:

| Name | Published approach |
|---|---|
| `Hozo2005` | Hozo et al. range-based formulas; range scenario only |
| `Wan2014` | Wan et al. normal-theory mean and SD formulas |
| `Luo2018` | Luo et al. mean estimator paired with the Wan SD estimator |
| `Shi2020_normal` | Luo mean paired with the Shi normal-theory SD improvement for the five-number scenario |
| `Shi2020_lognormal` | Shi et al. bias-corrected log-normal mean and SD estimators |
| `McGrath2020_QE` | Quantile-estimation method with user-selectable candidate families |
| `McGrath2020_BC` | Box--Cox method |
| `Cai2021_MLN` | Method for unknown non-normal distributions |
| `Tang2026_wQE` | Weighted quantile estimation using inverse marginal quantile variances |
| `Tang2026_MDE` | Minimum-distance estimation using the full asymptotic quantile covariance matrix |

The two Shi papers published in 2020 are given suffixes because surname and
year alone would be ambiguous. The BC and MLN estimates use Monte Carlo inverse
transformation; set `seed` for reproducibility and specify `n_mc` to override
the corresponding reference-software default for final
analyses.

For the Tang methods, `qe_distributions` selects among normal, log-normal,
gamma, Weibull, and beta candidates. Each candidate is fitted with the wQE or
MDE criterion and is then selected by its unweighted residual SSE. Set
`tang_selection = "sae"` to use the paper's alternative absolute-error
criterion. Candidate-specific fitted moments, residuals, weights, covariance
matrices, and selection scores are retained in the result's `details`
attribute.

The implementations are explicitly attributed to their original publications.
Full citations, DOI links, reference-package versions, and validation provenance
are provided in [`inst/REFERENCES.md`](inst/REFERENCES.md). When reporting an
analysis, cite both this software and the publication corresponding to every
selected reconstruction method.



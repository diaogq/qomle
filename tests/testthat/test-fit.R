test_that("user can restrict and select candidate distributions", {
  set.seed(1204)
  x <- rlnorm(101, 0.4, 0.7)
  qs <- unname(quantile(x, c(.25, .5, .75), type = 7))
  fit <- fit_quantile_moments(101, qs,
    scenario = "quantiles",
    distributions = c("lognormal", "sqrtnormal"), criterion = "BIC")
  expect_s3_class(fit, "qomle_fit")
  expect_setequal(fit$fits$distribution, c("lognormal", "sqrtnormal"))
  expect_true(fit$selected %in% c("lognormal", "sqrtnormal"))
  expect_true(all(is.finite(fit$estimate)))
})

test_that("unit-interval candidate distributions fit proportion summaries", {
  candidates <- c("beta", "kumaraswamy", "logitnormal", "probitnormal",
                  "loglognormal", "cloglognormal", "unit_weibull",
                  "unit_gamma")
  fit <- fit_quantile_moments(501, c(.12, .34, .67),
    scenario = "quantiles", distributions = candidates, engine = "cpp")
  expect_setequal(fit$fits$distribution, candidates)
  expect_true(all(is.finite(fit$fits$mean)))
  expect_true(all(is.finite(fit$fits$sd)))
  expect_true(all(fit$fits$mean > 0 & fit$fits$mean < 1))
  expect_true(all(fit$fits$sd > 0))
})

test_that("bootstrap supports the new unit-interval distributions", {
  fit <- fit_quantile_moments(101, c(.15, .35, .7),
    distributions = "kumaraswamy", engine = "cpp")
  boot <- bootstrap_quantile_moments(fit, B = 10, seed = 1206,
    refit_selection = FALSE, min_success = .5)
  expect_true(boot$success_rate >= .5)
  expect_true(all(is.finite(boot$se)))
})

test_that("the three reporting scenarios imply the documented probabilities", {
  fq <- fit_quantile_moments(101, c(1, 2, 3), scenario = "quantiles",
    distributions = "normal")
  fr <- fit_quantile_moments(101, c(0, 2, 8), scenario = "range",
    distributions = "normal")
  ff <- fit_quantile_moments(101, c(0, 1, 2, 3, 8), scenario = "five",
    distributions = "normal")
  expect_equal(fq$probs, c(.25, .5, .75))
  expect_equal(fr$probs, c(0, .5, 1))
  expect_equal(ff$probs, c(0, .25, .5, .75, 1))
})

test_that("quartiles remains an alias for quantiles", {
  f1 <- fit_quantile_moments(101, c(1, 2, 3), scenario = "quantiles",
    distributions = "normal")
  f2 <- fit_quantile_moments(101, c(1, 2, 3), scenario = "quartiles",
    distributions = "normal")
  expect_equal(f1$probs, f2$probs)
  expect_equal(f1$estimate, f2$estimate, tolerance = 1e-7)
})

test_that("AIC and BIC columns are internally consistent", {
  fit <- fit_quantile_moments(101, c(-1, 0, 1),
    distributions = "normal", criterion = "AIC")
  expect_equal(fit$fits$AIC, -2 * fit$fits$logLik + 2 * fit$fits$npar)
  expect_equal(fit$fits$BIC, -2 * fit$fits$logLik + log(101) * fit$fits$npar)
})

test_that("optimization start count is configurable and validated", {
  fit <- fit_quantile_moments(101, c(-1, 0, 1), distributions = "normal",
    control = list(n_starts = 1L))
  expect_s3_class(fit, "qomle_fit")
  expect_error(fit_quantile_moments(101, c(-1, 0, 1),
    distributions = "normal", control = list(n_starts = 0L)),
    "integer from 1 to 3")
})

test_that("shifted positive-support families accept negative quantiles", {
  fit <- fit_quantile_moments(101, c(-1.4, -0.8, 0.2),
    distributions = c("shifted_lognormal", "shifted_gamma", "shifted_weibull"))
  expect_true(all(is.finite(fit$fits$mean)))
  expect_true(all(is.finite(fit$fits$sd)))
})

test_that("five-number summary is supported", {
  fit <- fit_quantile_moments(101, c(-2.1, -0.8, 0, 0.7, 2.3),
    scenario = "five", distributions = c("normal", "cubertnormal"))
  expect_equal(nrow(fit$fits), 2)
  expect_true(all(is.finite(fit$fits$logLik)))
})

test_that("optional SD/IQR bound filters nonnormal candidates", {
  q <- c(0.25, 1, 4)
  unbounded <- fit_quantile_moments(200, q, scenario = "quantiles",
    distributions = c("normal", "lognormal", "gamma", "weibull"))
  expect_true(is.infinite(unbounded$sd_iqr_bound))
  expect_true(all(unbounded$fits$sd_IQR_admissible))
  expect_equal(unbounded$fits$sd_IQR_ratio,
    unbounded$fits$sd / diff(q[c(1, 3)]))
  expect_true(all(c("mean", "sd", "AIC", "sd_IQR_ratio",
    "sd_IQR_admissible", "eligible") %in% names(unbounded$fits)))

  bounded <- fit_quantile_moments(200, q, scenario = "quantiles",
    distributions = c("normal", "lognormal", "gamma", "weibull"),
    sd_iqr_bound = 0.1)
  normal_i <- match("normal", bounded$fits$distribution)
  expect_true(bounded$fits$sd_IQR_admissible[normal_i])
  expect_true(all(!bounded$fits$sd_IQR_admissible[-normal_i]))
  expect_equal(bounded$selected, "normal")
})

test_that("SD/IQR bound applies to five elements but not range summaries", {
  five <- fit_quantile_moments(200, c(0.05, 0.25, 1, 4, 20),
    scenario = "five", distributions = c("normal", "gamma"),
    sd_iqr_bound = 0.1)
  expect_equal(five$reported_IQR, 3.75)
  expect_false(five$fits$sd_IQR_admissible[five$fits$distribution == "gamma"])

  range <- fit_quantile_moments(200, c(0.05, 1, 20),
    scenario = "range", distributions = c("normal", "gamma"),
    sd_iqr_bound = 0.1)
  expect_true(is.na(range$reported_IQR))
  expect_true(all(range$fits$sd_IQR_admissible))
  expect_true(all(is.na(range$fits$sd_IQR_ratio)))
})

test_that("SD/IQR bound is validated and inherited by bootstrap refits", {
  expect_error(fit_quantile_moments(100, c(1, 2, 3), sd_iqr_bound = 0),
    "positive number")
  expect_error(fit_quantile_moments(100, c(1, 2, 3), sd_iqr_bound = NA_real_),
    "positive number")
  fit <- fit_quantile_moments(100, c(1, 2, 4),
    distributions = c("normal", "lognormal"), sd_iqr_bound = 5)
  boot <- bootstrap_quantile_moments(fit, B = 10, seed = 811,
    min_success = 0.5)
  expect_equal(boot$sd_iqr_bound, 5)
  expect_equal(boot$original_fit$sd_iqr_bound, 5)
})

test_that("boundary candidates can be retained explicitly", {
  q <- c(-4.99, -2.2, 3.7, 15.6, 60)
  excluded <- fit_quantile_moments(500, q, scenario = "five",
    distributions = c("normal", "shifted_gamma"), allow_boundary = FALSE)
  allowed <- fit_quantile_moments(500, q, scenario = "five",
    distributions = c("normal", "shifted_gamma"), allow_boundary = TRUE)
  expect_false(excluded$allow_boundary)
  expect_true(allowed$allow_boundary)
  expect_true(allowed$fits$eligible[allowed$fits$distribution == "shifted_gamma"])
  expect_error(fit_quantile_moments(500, q, distributions = "normal",
    allow_boundary = NA), "TRUE or FALSE")
})

test_that("invalid inputs fail clearly", {
  expect_error(fit_quantile_moments(100, c(1, 1, 2)), "strictly increasing")
  expect_error(fit_quantile_moments(100, c(1, 2, 3),
    distributions = "not_a_distribution"), "Unknown distribution")
})

test_that("published method identifiers are stable", {
  expect_setequal(available_methods(), c(
    "Hozo2005", "Wan2014", "Luo2018", "Shi2020_normal",
    "Shi2020_lognormal", "McGrath2020_QE", "McGrath2020_BC", "Cai2021_MLN",
    "Tang2026_wQE", "Tang2026_MDE"))
})

test_that("Tang probabilities and covariance weights follow the paper", {
  expect_equal(.tang_probs(50, "S1"), c(0.625 / 50, 0.5, 1 - 0.625 / 50))
  fit <- .tang_fit_one("normal", c(8, 10, 12), c(.25, .5, .75), "MDE")
  p <- c(.25, .5, .75)
  f <- fit$density
  expected <- outer(seq_along(p), seq_along(p), Vectorize(function(i, j) {
    if (i <= j) p[i] * (1 - p[j]) / (f[i] * f[j]) else
      p[j] * (1 - p[i]) / (f[j] * f[i])
  }))
  expect_equal(fit$covariance, expected, tolerance = 1e-8)
  expect_equal(fit$weights, solve(expected), tolerance = 1e-8)
})

test_that("Tang wQE and MDE support candidate selection and diagnostics", {
  out <- estimate_published_methods(101, c(8, 10, 12), "quantiles",
    methods = c("Tang2026_wQE", "Tang2026_MDE"),
    qe_distributions = c("normal", "lognormal"))
  expect_true(all(out$status == "ok"))
  expect_equal(out$mean, c(10, 10), tolerance = .05)
  details <- attr(out, "details")
  expect_true(all(vapply(details, function(x) x$selected %in%
    c("normal", "lognormal"), logical(1))))
  expect_true(all(vapply(details, function(x)
    all(c("normal", "lognormal") %in% names(x$fits)), logical(1))))

  sae <- estimate_published_methods(101, c(8, 10, 12), "quantiles",
    methods = "Tang2026_wQE", tang_selection = "sae")
  expect_equal(attr(sae, "details")[[1]]$selection, "sae")
})

test_that("Tang estimates reproduce the authors' standalone examples", {
  cases <- list(
    range=list(q=c(.2,4,14),wqe=c(4.628680,3.270871),
      mde=c(4.641019,3.270652)),
    quantiles=list(q=c(2.2,4,6.2),wqe=c(4.531813,3.031452),
      mde=c(4.526853,3.026046)),
    five=list(q=c(.2,2.2,4,6.2,14),wqe=c(4.582096,3.186264),
      mde=c(4.574304,3.163592)))
  for (scenario in names(cases)) {
    z <- cases[[scenario]]
    out <- estimate_published_methods(50,z$q,scenario,
      methods=c("Tang2026_wQE","Tang2026_MDE"))
    expect_true(all(out$status == "ok"))
    expect_equal(unname(as.matrix(out[,c("mean","sd")])),
      rbind(z$wqe,z$mde),tolerance=1e-5)
  }
})

test_that("formula methods work in all supported scenarios", {
  q <- estimate_published_methods(101, c(1,2,3), "quantiles",
    methods=c("Wan2014","Luo2018","Shi2020_normal","Shi2020_lognormal"))
  expect_true(all(q$status == "ok"))
  f <- estimate_published_methods(101, c(.2,1,2,3,8), "five",
    methods=c("Wan2014","Luo2018","Shi2020_normal","Shi2020_lognormal"))
  expect_true(all(f$status == "ok"))
})

test_that("Hozo is explicitly restricted to the range scenario", {
  bad <- estimate_published_methods(30,c(1,2,3),"quantiles",methods="Hozo2005")
  expect_equal(bad$status,"error")
  good <- estimate_published_methods(30,c(1,2,8),"range",methods="Hozo2005")
  expect_equal(good$status,"ok")
})

test_that("QE supports a user-selected candidate set", {
  out <- estimate_published_methods(101,c(1,2,4),"quantiles",
    methods="McGrath2020_QE",qe_distributions=c("normal","lognormal"))
  expect_equal(out$status,"ok")
  det <- attr(out,"details")[[1]]
  expect_true(det$selected %in% c("normal","lognormal"))
  expect_setequal(names(det$objectives),c("normal","lognormal"))
})

test_that("QE and Tang methods support the bounded Study 3 candidate set", {
  families <- c("beta", "loglognormal", "cloglognormal")
  out <- estimate_published_methods(501, c(.45, .78, .91), "quantiles",
    methods = c("McGrath2020_QE", "Tang2026_wQE", "Tang2026_MDE"),
    qe_distributions = families)
  expect_true(all(out$status == "ok"))
  details <- attr(out, "details")
  expect_true(all(vapply(details, function(x) x$selected %in% families,
    logical(1))))
  expect_true(all(vapply(details, function(x)
    length(if (is.null(x$fits)) x$objectives else x$fits) >= 1L,
    logical(1))))
})

test_that("BC and MLN are reproducible with a seed", {
  a <- estimate_published_methods(101,c(1,2,4),"quantiles",
    methods=c("McGrath2020_BC","Cai2021_MLN"),n_mc=5000,seed=42)
  b <- estimate_published_methods(101,c(1,2,4),"quantiles",
    methods=c("McGrath2020_BC","Cai2021_MLN"),n_mc=5000,seed=42)
  expect_true(all(a$status=="ok"))
  expect_equal(a[,c("mean","sd")],b[,c("mean","sd")])
})

test_that("parametric bootstrap repeats selection and returns inference", {
  fit <- fit_quantile_moments(51, c(1,2,4), scenario="quantiles",
    distributions=c("lognormal","sqrtnormal"), criterion="AIC")
  boot <- bootstrap_quantile_moments(fit, B=30, seed=123,
    refit_selection=TRUE, min_success=.5)
  expect_s3_class(boot,"qomle_bootstrap")
  expect_equal(dim(boot$replicates),c(30,2))
  expect_true(all(is.finite(boot$se)))
  expect_true(all(boot$ci[,1] <= boot$ci[,2]))
  expect_equal(confint(boot),boot$ci)
  expect_equal(sum(boot$selection_frequencies),boot$successful)
  basic90 <- confint(boot, level=.90, interval="basic")
  pct90 <- confint(boot, level=.90, interval="percentile")
  expect_equal(dim(basic90),c(2L,2L))
  expect_true(all(is.finite(basic90)))
  expect_false(isTRUE(all.equal(basic90,pct90)))
  expect_equal(confint(boot,parm="mean",interval="basic"),
    confint(boot,interval="basic")["mean",,drop=FALSE])
  expect_error(confint(boot,level=1),"strictly between 0 and 1")
  bc <- bootstrap_quantile_moments(fit, B=20, seed=124,
    interval="bias_corrected", min_success=.5)
  expect_true(all(is.finite(bc$ci)))
  expect_equal(confint(bc),bc$ci)
})

test_that("bootstrap can condition on the selected family", {
  fit <- fit_quantile_moments(51,c(-1,0,1),scenario="quantiles",
    distributions="normal")
  boot <- bootstrap_quantile_moments(fit,B=20,seed=9,
    refit_selection=FALSE,min_success=.5)
  expect_equal(names(boot$selection_frequencies),"normal")
})

test_that("direct median pooling implements unweighted and weighted methods", {
  y <- c(1,2,3,4,5,6,7,8,9)
  mm <- pool_medians(y)
  wm <- pool_medians(y,weights=c(1,1,1,1,10,1,1,1,1))
  expect_equal(mm$estimate,5)
  expect_equal(mm$method,"McGrath2019_MM")
  expect_equal(wm$estimate,5)
  expect_equal(wm$method,"McGrath2019_WM")
  expect_true(mm$ci[1] <= mm$estimate && mm$estimate <= mm$ci[2])
})

test_that("difference-of-medians labels are explicit", {
  out <- pool_medians(c(-1,0,.5,1,2),estimand="difference_of_medians")
  expect_equal(out$method,"McGrath2020_MDM")
})


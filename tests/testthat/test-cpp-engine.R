test_that("compiled likelihood agrees with the reference likelihood", {
  cases <- list(
    normal = list(c(.2, log(.9)), c(-.4, .7, 2)),
    lognormal = list(c(.1, log(.7)), c(.3, 1, 2)),
    shifted_lognormal = list(c(.1, log(.7), log(.5)), c(-.4, .7, 2)),
    sqrtnormal = list(c(1.2, log(.5)), c(.3, 1, 2)),
    shifted_sqrtnormal = list(c(1.2, log(.5), log(.5)), c(-.4, .7, 2)),
    cubertnormal = list(c(.5, log(.8)), c(-.4, .7, 2)),
    shifted_cubertnormal = list(c(.5, log(.8), .3), c(-.4, .7, 2)),
    exponential = list(log(.8), c(.3, 1, 2)),
    shifted_exponential = list(c(log(.8), log(.5)), c(-.4, .7, 2)),
    gamma = list(c(log(1.5), log(1.2)), c(.3, 1, 2)),
    shifted_gamma = list(c(log(1.5), log(1.2), log(.5)), c(-.4, .7, 2)),
    weibull = list(c(log(1.3), log(1.8)), c(.3, 1, 2)),
    shifted_weibull = list(c(log(1.3), log(1.8), log(.5)), c(-.4, .7, 2)),
    beta = list(c(log(2), log(3)), c(.2, .5, .8)),
    location_scale_beta = list(c(log(2), log(3), log(.2), log(.2)),
                               c(-.2, .5, 1.4)),
    kumaraswamy = list(c(log(2), log(3)), c(.2, .5, .8)),
    logitnormal = list(c(.2, log(.9)), c(.2, .5, .8)),
    probitnormal = list(c(.2, log(.9)), c(.2, .5, .8)),
    loglognormal = list(c(.2, log(.9)), c(.2, .5, .8)),
    cloglognormal = list(c(.2, log(.9)), c(.2, .5, .8)),
    unit_weibull = list(c(log(1.5), log(.8)), c(.2, .5, .8)),
    unit_gamma = list(c(log(1.5), log(.8)), c(.2, .5, .8))
  )
  for (family in names(cases)) {
    par <- cases[[family]][[1]]
    q <- cases[[family]][[2]]
    r <- orderstat_loglik(par, family, 101, c(.25, .5, .75), q, engine = "R")
    cpp <- orderstat_loglik(par, family, 101, c(.25, .5, .75), q,
                            engine = "cpp")
    expect_equal(cpp, r, tolerance = 1e-11, info = family)
  }
})

test_that("compiled and reference fitting engines return the same result", {
  q <- c(.15, .8, 2.1, 5.4, 18)
  candidates <- c("lognormal", "weibull", "gamma", "shifted_lognormal",
                  "shifted_weibull", "shifted_gamma")
  r <- fit_quantile_moments(500, q, scenario = "five",
    distributions = candidates, sd_iqr_bound = 3, engine = "R")
  cpp <- fit_quantile_moments(500, q, scenario = "five",
    distributions = candidates, sd_iqr_bound = 3, engine = "cpp")
  expect_identical(cpp$selected, r$selected)
  expect_equal(cpp$estimate, r$estimate, tolerance = 1e-7)
  expect_equal(cpp$fits[, c("mean", "sd", "logLik", "AIC", "BIC")],
               r$fits[, c("mean", "sd", "logLik", "AIC", "BIC")],
               tolerance = 1e-7)
})

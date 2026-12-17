test_that("Wan and Luo reproduce metaBLUE", {
  skip_if_not_installed("metaBLUE")
  cases <- list(
    range = list(n = 50, x = c(1.2, 3, 12), type = "S1"),
    quantiles = list(n = 100, x = c(2.2, 4, 7.5), type = "S2"),
    five = list(n = 200, x = c(.5, 2.2, 4, 7.5, 25), type = "S3"))
  for (scenario in names(cases)) {
    z <- cases[[scenario]]
    got <- estimate_published_methods(z$n, z$x, scenario,
      c("Luo2018", "Wan2014"))
    expect_equal(got$mean[1], metaBLUE::Luo.mean(z$x, z$n, z$type)$muhat,
      tolerance = 1e-12)
    expect_equal(got$sd[2], metaBLUE::Wan.std(z$x, z$n, z$type)$sigmahat,
      tolerance = 1e-12)
  }
})

test_that("QE, BC, and MLN reproduce estmeansd", {
  skip_if_not_installed("estmeansd")
  cases <- list(
    range = list(n = 50, x = c(1.2, 3, 12),
      args = list(min.val = 1.2, med.val = 3, max.val = 12, n = 50)),
    quantiles = list(n = 100, x = c(2.2, 4, 7.5),
      args = list(q1.val = 2.2, med.val = 4, q3.val = 7.5, n = 100)),
    five = list(n = 200, x = c(.5, 2.2, 4, 7.5, 25),
      args = list(min.val = .5, q1.val = 2.2, med.val = 4,
        q3.val = 7.5, max.val = 25, n = 200)))
  for (scenario in names(cases)) {
    z <- cases[[scenario]]
    ref <- do.call(estmeansd::qe.mean.sd, z$args)
    got <- estimate_published_methods(z$n, z$x, scenario, "McGrath2020_QE")
    expect_equal(c(got$mean, got$sd), c(ref$est.mean, ref$est.sd),
      tolerance = 1e-10)

    set.seed(1357)
    ref <- do.call(estmeansd::bc.mean.sd, z$args)
    set.seed(1357)
    got <- estimate_published_methods(z$n, z$x, scenario, "McGrath2020_BC")
    expect_equal(c(got$mean, got$sd), c(ref$est.mean, ref$est.sd),
      tolerance = 1e-12)

    set.seed(2468)
    ref <- do.call(estmeansd::mln.mean.sd, z$args)
    set.seed(2468)
    got <- estimate_published_methods(z$n, z$x, scenario, "Cai2021_MLN")
    expect_equal(c(got$mean, got$sd), c(ref$est.mean, ref$est.sd),
      tolerance = 1e-12)
  }
})

test_that("Tang methods reproduce companion-code examples", {
  cases <- list(
    range = list(x = c(.2, 4, 14),
      wQE = c(4.6286799337308748, 3.2708705916927938),
      MDE = c(4.6410189851013497, 3.2706519520099211)),
    quantiles = list(x = c(2.2, 4, 6.2),
      wQE = c(4.5318129642302232, 3.0314520147955739),
      MDE = c(4.5268534517181767, 3.0260457624625960)),
    five = list(x = c(.2, 2.2, 4, 6.2, 14),
      wQE = c(4.5820962357060058, 3.1862642392035698),
      MDE = c(4.5743042200582265, 3.1635922681636113)))
  for (scenario in names(cases)) for (method in c("wQE", "MDE")) {
    z <- cases[[scenario]]
    got <- estimate_published_methods(50, z$x, scenario,
      paste0("Tang2026_", method))
    expect_equal(c(got$mean, got$sd), unname(z[[method]]), tolerance = 1e-10)
    expect_equal(attr(got, "details")[[1]]$selected, "weibull")
  }
})

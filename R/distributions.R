# Internal distribution registry. Parameters are unconstrained optimization
# parameters and are translated within each family.

.distribution_aliases <- c(
  normal = "normal", lognormal = "lognormal", "log-normal" = "lognormal",
  shifted_lognormal = "shifted_lognormal", "shifted-lognormal" = "shifted_lognormal",
  sqrtnormal = "sqrtnormal", "square-root-normal" = "sqrtnormal",
  shifted_sqrtnormal = "shifted_sqrtnormal",
  cubertnormal = "cubertnormal", "cubic-root-normal" = "cubertnormal",
  shifted_cubertnormal = "shifted_cubertnormal",
  exponential = "exponential", exp = "exponential",
  shifted_exponential = "shifted_exponential",
  gamma = "gamma", shifted_gamma = "shifted_gamma",
  weibull = "weibull", shifted_weibull = "shifted_weibull",
  beta = "beta", location_scale_beta = "location_scale_beta", lsbeta = "location_scale_beta",
  kumaraswamy = "kumaraswamy", kumar = "kumaraswamy",
  logitnormal = "logitnormal", "logit-normal" = "logitnormal",
  probitnormal = "probitnormal", "probit-normal" = "probitnormal",
  loglognormal = "loglognormal", "log-log-normal" = "loglognormal",
  cloglognormal = "cloglognormal",
  "complementary-log-log-normal" = "cloglognormal",
  unit_weibull = "unit_weibull", "unit-weibull" = "unit_weibull",
  unit_gamma = "unit_gamma", "unit-gamma" = "unit_gamma"
)

#' List implemented candidate distributions
#'
#' The unit-interval families include beta, Kumaraswamy, logit-normal,
#' probit-normal, log-log transformed normal, complementary-log-log
#' transformed normal, unit-Weibull, and unit-Gamma distributions. Unit-Weibull
#' and unit-Gamma use the definition `X = exp(-Y)`, where `Y` has the named
#' positive-support distribution. These continuous families require reported
#' quantiles strictly between zero and one.
#'
#' @return A character vector of canonical distribution names.
#' @export
available_distributions <- function() unique(unname(.distribution_aliases))

.canonical_distributions <- function(x) {
  if (!is.character(x) || !length(x))
    stop("`distributions` must be a non-empty character vector.", call. = FALSE)
  bad <- setdiff(x, names(.distribution_aliases))
  if (length(bad))
    stop("Unknown distribution(s): ", paste(bad, collapse = ", "),
         ". See available_distributions().", call. = FALSE)
  unique(unname(.distribution_aliases[x]))
}

.unpack <- function(par, family, z) {
  zmin <- min(z); zmax <- max(z)
  switch(family,
    normal = list(mu = par[1], sigma = exp(par[2])),
    lognormal = list(mu = par[1], sigma = exp(par[2]), c = 0),
    shifted_lognormal = list(mu = par[1], sigma = exp(par[2]), c = -zmin + exp(par[3])),
    sqrtnormal = list(mu = par[1], sigma = exp(par[2]), c = 0),
    shifted_sqrtnormal = list(mu = par[1], sigma = exp(par[2]), c = -zmin + exp(par[3])),
    cubertnormal = list(mu = par[1], sigma = exp(par[2]), c = 0),
    shifted_cubertnormal = list(mu = par[1], sigma = exp(par[2]), c = par[3]),
    exponential = list(rate = exp(par[1]), c = 0),
    shifted_exponential = list(rate = exp(par[1]), c = -zmin + exp(par[2])),
    gamma = list(shape = exp(par[1]), scale = exp(par[2]), c = 0),
    shifted_gamma = list(shape = exp(par[1]), scale = exp(par[2]), c = -zmin + exp(par[3])),
    weibull = list(shape = exp(par[1]), scale = exp(par[2]), c = 0),
    shifted_weibull = list(shape = exp(par[1]), scale = exp(par[2]), c = -zmin + exp(par[3])),
    beta = list(shape1 = exp(par[1]), shape2 = exp(par[2])),
    kumaraswamy = list(shape1 = exp(par[1]), shape2 = exp(par[2])),
    logitnormal =, probitnormal =, loglognormal =, cloglognormal =
      list(mu = par[1], sigma = exp(par[2])),
    unit_weibull = list(shape = exp(par[1]), scale = exp(par[2])),
    unit_gamma = list(shape = exp(par[1]), scale = exp(par[2])),
    location_scale_beta = list(shape1 = exp(par[1]), shape2 = exp(par[2]),
                               a = zmin - exp(par[3]), b = zmax + exp(par[4]))
  )
}

.npar <- function(family) switch(family,
  normal = 2L, lognormal = 2L, shifted_lognormal = 3L,
  sqrtnormal = 2L, shifted_sqrtnormal = 3L,
  cubertnormal = 2L, shifted_cubertnormal = 3L,
  exponential = 1L, shifted_exponential = 2L,
  gamma = 2L, shifted_gamma = 3L,
  weibull = 2L, shifted_weibull = 3L,
  beta = 2L, location_scale_beta = 4L,
  kumaraswamy = 2L, logitnormal = 2L, probitnormal = 2L,
  loglognormal = 2L, cloglognormal = 2L,
  unit_weibull = 2L, unit_gamma = 2L)

.dist_eval <- function(x, par, family, z, what = c("density", "cdf", "survival"), log = TRUE) {
  what <- match.arg(what); p <- .unpack(par, family, z)
  dens <- what == "density"
  lower <- what == "cdf"
  if (family == "normal")
    return(if (dens) dnorm(x, p$mu, p$sigma, log = log) else
      pnorm(x, p$mu, p$sigma, lower.tail = lower, log.p = log))
  if (family %in% c("lognormal", "shifted_lognormal")) {
    y <- x + p$c
    return(if (dens) dlnorm(y, p$mu, p$sigma, log = log) else
      plnorm(y, p$mu, p$sigma, lower.tail = lower, log.p = log))
  }
  if (family %in% c("sqrtnormal", "shifted_sqrtnormal")) {
    y <- x + p$c; root <- sqrt(pmax(y, 0)); lognorm <- pnorm(0, p$mu, p$sigma,
                                                             lower.tail = FALSE, log.p = TRUE)
    if (dens) {
      ans <- dnorm(root, p$mu, p$sigma, log = TRUE) - log(2) - log(root) - lognorm
      ans[y <= 0] <- -Inf
    } else if (lower) {
      ans <- .logspace_sub(pnorm(root, p$mu, p$sigma, log.p = TRUE),
                           pnorm(0, p$mu, p$sigma, log.p = TRUE)) - lognorm
      ans[y <= 0] <- -Inf
    } else {
      ans <- pnorm(root, p$mu, p$sigma, lower.tail = FALSE, log.p = TRUE) - lognorm
      ans[y <= 0] <- 0
    }
    return(if (log) ans else exp(ans))
  }
  if (family %in% c("cubertnormal", "shifted_cubertnormal")) {
    root <- .signed_cuberoot(x + p$c)
    if (dens) {
      ans <- dnorm(root, p$mu, p$sigma, log = TRUE) - log(3) - 2 * log(abs(root))
      return(if (log) ans else exp(ans))
    }
    return(pnorm(root, p$mu, p$sigma, lower.tail = lower, log.p = log))
  }
  if (family %in% c("logitnormal", "probitnormal", "loglognormal",
                    "cloglognormal")) {
    inside <- x > 0 & x < 1
    ans <- rep(if (dens || lower) -Inf else 0, length(x))
    if (any(inside)) {
      xx <- x[inside]
      z <- switch(family, logitnormal = qlogis(xx), probitnormal = qnorm(xx),
        loglognormal = log(-log(xx)),
        cloglognormal = log(-log1p(-xx)))
      increasing <- family != "loglognormal"
      if (dens) {
        jac <- switch(family,
          logitnormal = -log(xx) - log1p(-xx),
          probitnormal = -dnorm(z, log = TRUE),
          loglognormal = -log(xx) - log(-log(xx)),
          cloglognormal = -log1p(-xx) - log(-log1p(-xx)))
        ans[inside] <- dnorm(z, p$mu, p$sigma, log = TRUE) + jac
      } else {
        use_lower <- if (increasing) lower else !lower
        ans[inside] <- pnorm(z, p$mu, p$sigma,
                             lower.tail = use_lower, log.p = TRUE)
      }
    }
    ans[x >= 1] <- if (dens || !lower) -Inf else 0
    ans[x <= 0] <- if (dens || lower) -Inf else 0
    return(if (log) ans else exp(ans))
  }
  if (family == "kumaraswamy") {
    inside <- x > 0 & x < 1
    ans <- rep(if (dens || lower) -Inf else 0, length(x))
    if (any(inside)) {
      xx <- x[inside]; a <- p$shape1; b <- p$shape2
      log_surv <- b * log1p(-xx^a)
      if (dens)
        ans[inside] <- log(a) + log(b) + (a - 1) * log(xx) +
          (b - 1) * log1p(-xx^a)
      else if (lower) ans[inside] <- log1p(-exp(log_surv))
      else ans[inside] <- log_surv
    }
    ans[x >= 1] <- if (dens || !lower) -Inf else 0
    ans[x <= 0] <- if (dens || lower) -Inf else 0
    return(if (log) ans else exp(ans))
  }
  if (family %in% c("unit_weibull", "unit_gamma")) {
    inside <- x > 0 & x < 1
    ans <- rep(if (dens || lower) -Inf else 0, length(x))
    if (any(inside)) {
      xx <- x[inside]; yy <- -log(xx)
      dfun <- if (family == "unit_weibull") dweibull else dgamma
      pfun <- if (family == "unit_weibull") pweibull else pgamma
      args <- if (family == "unit_weibull")
        list(shape = p$shape, scale = p$scale) else
        list(shape = p$shape, scale = p$scale)
      if (dens) ans[inside] <- do.call(dfun, c(list(x = yy, log = TRUE), args)) - log(xx)
      else ans[inside] <- do.call(pfun, c(list(q = yy, lower.tail = !lower,
                                               log.p = TRUE), args))
    }
    ans[x >= 1] <- if (dens || !lower) -Inf else 0
    ans[x <= 0] <- if (dens || lower) -Inf else 0
    return(if (log) ans else exp(ans))
  }
  y <- if (!is.null(p$c)) x + p$c else x
  fun <- switch(family,
    exponential = dexp, shifted_exponential = dexp,
    gamma = dgamma, shifted_gamma = dgamma,
    weibull = dweibull, shifted_weibull = dweibull,
    beta = dbeta, location_scale_beta = dbeta)
  if (family == "location_scale_beta") y <- (x - p$a) / (p$b - p$a)
  args <- switch(family,
    exponential = list(rate = p$rate), shifted_exponential = list(rate = p$rate),
    gamma = list(shape = p$shape, scale = p$scale),
    shifted_gamma = list(shape = p$shape, scale = p$scale),
    weibull = list(shape = p$shape, scale = p$scale),
    shifted_weibull = list(shape = p$shape, scale = p$scale),
    beta = list(shape1 = p$shape1, shape2 = p$shape2),
    location_scale_beta = list(shape1 = p$shape1, shape2 = p$shape2))
  if (dens) {
    ans <- do.call(fun, c(list(x = y, log = log), args))
    if (family == "location_scale_beta") ans <- ans - if (log) log(p$b - p$a) else 0
    return(ans)
  }
  pfun <- switch(family,
    exponential = pexp, shifted_exponential = pexp,
    gamma = pgamma, shifted_gamma = pgamma,
    weibull = pweibull, shifted_weibull = pweibull,
    beta = pbeta, location_scale_beta = pbeta)
  do.call(pfun, c(list(q = y, lower.tail = lower, log.p = log), args))
}

.moments <- function(par, family, z) {
  p <- .unpack(par, family, z)
  out <- switch(family,
    normal = c(mean = p$mu, sd = p$sigma),
    lognormal =, shifted_lognormal = {
      mn <- exp(p$mu + p$sigma^2 / 2) - p$c
      vr <- exp(2 * p$mu + p$sigma^2) * (exp(p$sigma^2) - 1)
      c(mean = mn, sd = sqrt(vr))
    },
    sqrtnormal =, shifted_sqrtnormal = {
      alpha <- (0 - p$mu) / p$sigma
      lambda <- dnorm(alpha) / pnorm(alpha, lower.tail = FALSE)
      ey <- p$mu + p$sigma * lambda
      ey2 <- p$mu^2 + p$sigma^2 + p$mu * p$sigma * lambda
      ez2 <- 1 + alpha * lambda
      ez3 <- (alpha^2 + 2) * lambda
      ez4 <- 3 + (alpha^3 + 3*alpha) * lambda
      ey4 <- p$mu^4 + 4*p$mu^3*p$sigma*lambda +
        6*p$mu^2*p$sigma^2*ez2 + 4*p$mu*p$sigma^3*ez3 +
        p$sigma^4*ez4
      c(mean = ey2 - p$c, sd = sqrt(pmax(ey4 - ey2^2, 0)))
    },
    cubertnormal =, shifted_cubertnormal = {
      mn <- p$mu^3 + 3*p$mu*p$sigma^2 - p$c
      vr <- 9*p$mu^4*p$sigma^2 + 36*p$mu^2*p$sigma^4 + 15*p$sigma^6
      c(mean = mn, sd = sqrt(vr))
    },
    exponential =, shifted_exponential = c(mean = 1/p$rate - p$c, sd = 1/p$rate),
    gamma =, shifted_gamma = c(mean = p$shape*p$scale - p$c,
                                sd = sqrt(p$shape)*p$scale),
    weibull =, shifted_weibull = {
      g1 <- gamma(1 + 1/p$shape); g2 <- gamma(1 + 2/p$shape)
      c(mean = p$scale*g1 - p$c, sd = p$scale*sqrt(g2 - g1^2))
    },
    beta = c(mean = p$shape1/(p$shape1+p$shape2),
             sd = sqrt(p$shape1*p$shape2/((p$shape1+p$shape2)^2*(p$shape1+p$shape2+1)))),
    kumaraswamy = {
      m1 <- p$shape2 * beta(1 + 1/p$shape1, p$shape2)
      m2 <- p$shape2 * beta(1 + 2/p$shape1, p$shape2)
      c(mean = m1, sd = sqrt(pmax(m2 - m1^2, 0)))
    },
    logitnormal = .normal_transform_moments(p$mu, p$sigma, plogis),
    probitnormal = .normal_transform_moments(p$mu, p$sigma, pnorm),
    loglognormal = .normal_transform_moments(
      p$mu, p$sigma, function(x) exp(-exp(x))),
    cloglognormal = .normal_transform_moments(
      p$mu, p$sigma, function(x) -expm1(-exp(x))),
    unit_gamma = {
      m1 <- (1 + p$scale)^(-p$shape)
      m2 <- (1 + 2*p$scale)^(-p$shape)
      c(mean = m1, sd = sqrt(pmax(m2 - m1^2, 0)))
    },
    unit_weibull = {
      laplace <- function(t) integrate(function(y)
        exp(-t*y) * dweibull(y, p$shape, p$scale), 0, Inf,
        rel.tol = 1e-9, subdivisions = 200L)$value
      m1 <- laplace(1); m2 <- laplace(2)
      c(mean = m1, sd = sqrt(pmax(m2 - m1^2, 0)))
    },
    location_scale_beta = {
      m <- p$shape1/(p$shape1+p$shape2)
      s <- sqrt(p$shape1*p$shape2/((p$shape1+p$shape2)^2*(p$shape1+p$shape2+1)))
      c(mean = p$a + (p$b-p$a)*m, sd = (p$b-p$a)*s)
    })
  out
}

.normal_transform_moments <- function(mu, sigma, transform) {
  moment <- function(power) integrate(function(z)
    transform(mu + sigma*z)^power * dnorm(z), -8, 8,
    rel.tol = 1e-9, subdivisions = 200L)$value
  m1 <- moment(1); m2 <- moment(2)
  c(mean = m1, sd = sqrt(pmax(m2 - m1^2, 0)))
}


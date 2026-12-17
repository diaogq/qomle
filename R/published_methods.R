.published_methods <- c(
  "Hozo2005", "Wan2014", "Luo2018", "Shi2020_normal",
  "Shi2020_lognormal", "McGrath2020_QE", "McGrath2020_BC", "Cai2021_MLN",
  "Tang2026_wQE", "Tang2026_MDE"
)

# Implementation and attribution notes
# ------------------------------------
# The formula-based estimators below were reimplemented from the cited papers,
# with the Luo and Wan formulas cross-checked against metaBLUE 1.0.0:
#   Hozo et al. (2005), BMC Medical Research Methodology 5:13.
#   Wan et al. (2014), BMC Medical Research Methodology 14:135.
#   Luo et al. (2018), Statistical Methods in Medical Research 27:1785-1805.
#   Shi et al. (2020a), Research Synthesis Methods 11:641-654.
#   Shi et al. (2020b), Statistics and Its Interface 13:519-531.
#
# The QE and BC algorithms were reimplemented from McGrath et al. (2020), and
# the MLN algorithm from Cai et al. (2021). Their behavior was cross-checked
# against estmeansd 1.0.1. See inst/REFERENCES.md for full citations, DOI links,
# package versions, and the distinction between paper formulas and reference
# software. No code is imported at run time from metaBLUE or estmeansd.
#
# Tang et al. (2026) wQE and MDE are independently reimplemented from
# equations (8)--(10) and the authors' companion implementation. In
# particular, extrema are assigned probabilities 0.625/n and 1-0.625/n, and
# candidate-family selection uses the unweighted residual criterion after the
# weighted fit. No code is imported at run time from the companion repository.

#' List implemented published reconstruction methods
#'
#' @return Character vector of method identifiers.
#' @export
available_methods <- function() .published_methods

.scenario_type <- function(scenario) switch(scenario,
  range = "S1", quantiles = "S2", five = "S3")

.luo_mean <- function(x, n, type) switch(type,
  S1 = (4/(4+n^0.75)) * (x[1]+x[3])/2 + (n^0.75/(4+n^0.75))*x[2],
  S2 = (0.7+0.39/n) * (x[1]+x[3])/2 + (0.3-0.39/n)*x[2],
  S3 = (2.2/(2.2+n^0.75))*(x[1]+x[5])/2 +
    (0.7-0.72/n^0.55)*(x[2]+x[4])/2 +
    (0.3+0.72/n^0.55-2.2/(2.2+n^0.75))*x[3])

.wan_sd <- function(x, n, type) {
  tau <- 2*qnorm((n-0.375)/(n+0.25))
  eta <- 2*qnorm((0.75*n-0.125)/(n+0.25))
  switch(type, S1=(x[3]-x[1])/tau, S2=(x[3]-x[1])/eta,
         S3=0.5*(x[5]-x[1])/tau + 0.5*(x[4]-x[2])/eta)
}

.shi_normal_sd <- function(x, n, type) {
  if (type != "S3") return(.wan_sd(x, n, type))
  theta1 <- (2 + 0.14*n^0.6) * qnorm((n-0.375)/(n+0.25))
  theta2 <- (2 + 2/(0.07*n^0.6)) * qnorm((0.75*n-0.125)/(n+0.25))
  (x[5]-x[1])/theta1 + (x[4]-x[2])/theta2
}

.hozo <- function(x, n, type) {
  # Hozo et al. (2005), equations for the S1/range scenario.
  if (type != "S1") stop("Hozo2005 is defined only for the range scenario.")
  mn <- if (n <= 25) (x[1]+2*x[2]+x[3])/4 else if (n <= 70)
    (x[1]+x[2]+x[3])/3 else x[2]
  vr <- if (n <= 15) ((x[1]-2*x[2]+x[3])^2/4 + (x[3]-x[1])^2)/12 else
    if (n <= 70) (x[3]-x[1])^2/16 else (x[3]-x[1])^2/36
  c(mean=mn, sd=sqrt(vr))
}

.wan <- function(x, n, type) {
  # Wan et al. (2014), scenarios S1-S3; SD formulas cross-checked with
  # metaBLUE::Wan.std() version 1.0.0.
  mn <- switch(type, S1=(x[1]+2*x[2]+x[3])/4,
               S2=mean(x), S3=(x[1]+2*x[2]+2*x[3]+2*x[4]+x[5])/8)
  c(mean=mn, sd=.wan_sd(x,n,type))
}

.shi_lognormal <- function(x, n, type) {
  # Shi et al. (2020b), bias-corrected log-normal estimators.
  if (any(x <= 0)) stop("Shi2020_lognormal requires positive reported values.")
  lx <- log(x); mu <- .luo_mean(lx,n,type)
  xi <- 2*qnorm((n-0.375)/(n+0.25)); eta <- 2*qnorm((0.75*n-0.125)/(n+0.25))
  if (type == "S1") {
    s2 <- ((lx[3]-lx[1])/xi)^2/(1.01+0.25/log(n)^2)
    s4 <- ((lx[3]-lx[1])/xi)^4/(1+2.23*log(n)^(-2))
    mn <- exp(mu+s2/2)/(1+0.565*s2/n+0.37*s4/n)
    vr <- exp(2*mu+2*s2)/(1+2.26*s2/n+5.92*s4/n) -
      exp(2*mu+s2)/(1+2.26*s2/n+1.48*s4/n)
  } else if (type == "S2") {
    s2 <- ((lx[3]-lx[1])/eta)^2/(1+1.58/n)
    s4 <- ((lx[3]-lx[1])/eta)^4/(1+19.2/n^1.2)
    mn <- exp(mu+s2/2)/(1+0.57*s2/n+0.75*s4/n)
    vr <- exp(2*mu+2*s2)/(1+2.28*s2/n+12*s4/n) -
      exp(2*mu+s2)/(1+2.28*s2/n+3*s4/n)
  } else {
    w <- 1/(1+0.07*n^0.6)
    a <- w*(lx[5]-lx[1])/xi + (1-w)*(lx[4]-lx[2])/eta
    s2 <- a^2/(1+0.28/log(n)^2); s4 <- a^4/(1+3.93/n)
    mn <- exp(mu+s2/2)/(1+0.405*s2/n+0.315*s4/n)
    vr <- exp(2*mu+2*s2)/(1+1.62*s2/n+5.04*s4/n) -
      exp(2*mu+s2)/(1+1.62*s2/n+1.26*s4/n)
  }
  c(mean=mn, sd=sqrt(max(vr,0)))
}

.qe_probs <- function(n,type) switch(type, S1=c(1/n,.5,1-1/n),
                                     S2=c(.25,.5,.75),
                                     S3=c(1/n,.25,.5,.75,1-1/n))

.qe_fit_one <- function(family, x, probs) {
  positive <- all(x > 0); unit <- all(x > 0 & x < 1)
  unit_family <- family %in% c("beta", "loglognormal", "cloglognormal")
  if (family != "normal" && !positive) return(NULL)
  if (unit_family && !unit) return(NULL)
  spread <- max(IQR(x)/1.349, diff(range(x))/4, 1e-3)
  if (family == "normal") {start <- c(median(x),log(spread)); qfun <- function(p,z) qnorm(p,z[1],exp(z[2]))}
  if (family == "lognormal") {start <- c(log(median(x)),0); qfun <- function(p,z) qlnorm(p,z[1],exp(z[2]))}
  if (family == "gamma") {start <- c(0,log(max(median(x),1e-3))); qfun <- function(p,z) qgamma(p,exp(z[1]),scale=exp(z[2]))}
  if (family == "weibull") {start <- c(0,log(max(median(x),1e-3))); qfun <- function(p,z) qweibull(p,exp(z[1]),exp(z[2]))}
  if (family == "beta") {start <- c(0,0); qfun <- function(p,z) qbeta(p,exp(z[1]),exp(z[2]))}
  if (family == "loglognormal") {
    tx <- log(-log(x)); start <- c(median(tx), log(max(IQR(tx)/1.349, 1e-3)))
    qfun <- function(p,z) exp(-exp(qnorm(1-p,z[1],exp(z[2]))))
  }
  if (family == "cloglognormal") {
    tx <- log(-log1p(-x)); start <- c(median(tx), log(max(IQR(tx)/1.349, 1e-3)))
    qfun <- function(p,z) -expm1(-exp(qnorm(p,z[1],exp(z[2]))))
  }
  obj <- function(z) sum((qfun(probs,z)-x)^2)
  fit <- optim(start,obj,method="Nelder-Mead",control=list(maxit=5000,reltol=1e-10))
  if (fit$convergence != 0 || !is.finite(fit$value)) return(NULL)
  z <- fit$par
  est <- switch(family,
    normal=c(mean=z[1],sd=exp(z[2])),
    lognormal={s<-exp(z[2]); c(mean=exp(z[1]+s^2/2),sd=sqrt((exp(s^2)-1)*exp(2*z[1]+s^2)))},
    gamma={a<-exp(z[1]); b<-exp(z[2]); c(mean=a*b,sd=sqrt(a)*b)},
    weibull={a<-exp(z[1]); b<-exp(z[2]); c(mean=b*gamma(1+1/a),sd=b*sqrt(gamma(1+2/a)-gamma(1+1/a)^2))},
    beta={a<-exp(z[1]); b<-exp(z[2]); c(mean=a/(a+b),sd=sqrt(a*b/((a+b)^2*(a+b+1))))},
    loglognormal=.normal_transform_moments(z[1],exp(z[2]),function(y) exp(-exp(y))),
    cloglognormal=.normal_transform_moments(z[1],exp(z[2]),function(y) -expm1(-exp(y))))
  list(family=family,objective=fit$value,estimate=est,par=z)
}

.qe_reference_control <- function(x, n, type) {
  central <- if (type == "S3") c(x[2], x[4]) else c(x[1], x[3])
  mean.hat <- .luo_mean(x, n, type)
  sd.hat <- .wan_sd(x, n, type)
  weibull.start <- (mean.hat / sd.hat)^1.086
  objective <- function(k) {
    cv <- sqrt(gamma(1 + 2/k) / gamma(1 + 1/k)^2 - 1)
    (sd.hat / mean.hat - cv)^2
  }
  weibull.shape <- tryCatch(
    stats::nlminb(weibull.start, objective, lower = 1e-3)$par,
    error = function(e) weibull.start, warning = function(w) weibull.start)
  list(
    normal = list(start = c(mean.hat, sd.hat),
      lower = c(central[1], 1e-3), upper = c(central[2], 50)),
    lognormal = list(
      start = c(log(mean.hat / sqrt(1 + (sd.hat/mean.hat)^2)),
        sqrt(log(1 + (sd.hat/mean.hat)^2))),
      lower = c(log(central[1]), 1e-3), upper = c(log(central[2]), 10)),
    gamma = list(start = c(mean.hat^2/sd.hat^2, mean.hat/sd.hat^2),
      lower = c(1e-3, 1e-3), upper = c(100, 100)),
    weibull = list(start = c(weibull.shape,
      mean.hat/gamma(1 + 1/weibull.shape)),
      lower = c(1e-3, 1e-3), upper = c(100, 100)),
    beta = list(start = {
      a <- mean.hat * (mean.hat * (1 - mean.hat)/sd.hat^2 - 1)
      c(a, a * (1 - mean.hat)/mean.hat)
    }, lower = c(1e-3, 1e-3), upper = c(40, 40)))
}

.qe_fit_one_reference <- function(family, x, probs, n, type) {
  if (family != "normal" && any(x < 0)) return(NULL)
  ctl <- .qe_reference_control(x, n, type)[[family]]
  if (is.null(ctl) || any(!is.finite(unlist(ctl)))) return(NULL)
  qfun <- switch(family,
    normal = function(p, z) qnorm(p, z[1], z[2]),
    lognormal = function(p, z) qlnorm(p, z[1], z[2]),
    gamma = function(p, z) qgamma(p, z[1], rate = z[2]),
    weibull = function(p, z) qweibull(p, z[1], z[2]),
    beta = function(p, z) qbeta(p, z[1], z[2]))
  objective <- function(z) sum((qfun(probs, z) - x)^2)
  fit <- tryCatch(stats::optim(ctl$start, objective, method = "L-BFGS-B",
    lower = ctl$lower, upper = ctl$upper), error = function(e) NULL,
    warning = if (family == "beta") function(w) NULL else NULL)
  if (is.null(fit) || length(fit$par) != 2L || !is.finite(fit$value)) return(NULL)
  z <- fit$par
  est <- switch(family,
    normal = c(mean = z[1], sd = z[2]),
    lognormal = c(mean = exp(z[1] + z[2]^2/2),
      sd = sqrt((exp(z[2]^2) - 1) * exp(2*z[1] + z[2]^2))),
    gamma = c(mean = z[1]/z[2], sd = sqrt(z[1]/z[2]^2)),
    weibull = {g1 <- gamma(1 + 1/z[1]);
      c(mean = z[2]*g1, sd = z[2]*sqrt(gamma(1 + 2/z[1]) - g1^2))},
    beta = c(mean = z[1]/sum(z),
      sd = sqrt(prod(z)/(sum(z)^2*(sum(z) + 1)))))
  list(family = family, objective = fit$value, estimate = est, par = z,
       convergence = fit$convergence)
}

.mcgrath_qe <- function(x,n,type,families) {
  # McGrath et al. (2020), quantile estimation algorithm; cross-checked with
  # estmeansd::qe.mean.sd() version 1.0.1.
  allowed <- c("normal","lognormal","gamma","weibull","beta",
               "loglognormal","cloglognormal")
  bad <- setdiff(families,allowed)
  if (length(bad)) stop("Unknown QE family: ",paste(bad,collapse=", "))
  original <- c("normal", "lognormal", "gamma", "weibull", "beta")
  fits <- lapply(families, function(family) {
    if (family %in% original)
      .qe_fit_one_reference(family, x, .qe_probs(n, type), n, type)
    else .qe_fit_one(family, x, .qe_probs(n, type))
  }); names(fits)<-families
  ok <- !vapply(fits,is.null,logical(1)); if (!any(ok)) stop("No QE family could be fitted.")
  fits <- fits[ok]; best <- fits[[which.min(vapply(fits,`[[`,numeric(1),"objective"))]]
  list(estimate=best$estimate, selected=best$family,
       objectives=vapply(fits,`[[`,numeric(1),"objective"))
}

.tang_probs <- function(n,type) switch(type,
  S1=c(0.625/n,.5,1-0.625/n), S2=c(.25,.5,.75),
  S3=c(0.625/n,.25,.5,.75,1-0.625/n))

.tang_family_functions <- function(family) {
  switch(family,
    normal=list(
      q=function(p,z) qnorm(p,z[1],z[2]),
      d=function(x,z) dnorm(x,z[1],z[2]),
      moments=function(z) c(mean=z[1],sd=z[2])),
    lognormal=list(
      q=function(p,z) qlnorm(p,z[1],z[2]),
      d=function(x,z) dlnorm(x,z[1],z[2]),
      moments=function(z) c(mean=exp(z[1]+z[2]^2/2),
        sd=sqrt((exp(z[2]^2)-1)*exp(2*z[1]+z[2]^2)))),
    gamma=list(
      q=function(p,z) qgamma(p,z[1],rate=z[2]),
      d=function(x,z) dgamma(x,z[1],rate=z[2]),
      moments=function(z) c(mean=z[1]/z[2],sd=sqrt(z[1]/z[2]^2))),
    weibull=list(
      q=function(p,z) qweibull(p,z[1],z[2]),
      d=function(x,z) dweibull(x,z[1],z[2]),
      moments=function(z) {g1<-gamma(1+1/z[1]);
        c(mean=z[2]*g1,sd=z[2]*sqrt(gamma(1+2/z[1])-g1^2))}),
    beta=list(
      q=function(p,z) qbeta(p,z[1],z[2]),
      d=function(x,z) dbeta(x,z[1],z[2]),
      moments=function(z) c(mean=z[1]/sum(z),
        sd=sqrt(prod(z)/(sum(z)^2*(sum(z)+1))))),
    loglognormal=list(
      q=function(p,z) exp(-exp(qnorm(1-p,z[1],z[2]))),
      d=function(x,z) dnorm(log(-log(x)),z[1],z[2]) / (-x*log(x)),
      moments=function(z) .normal_transform_moments(z[1],z[2],
        function(y) exp(-exp(y)))),
    cloglognormal=list(
      q=function(p,z) -expm1(-exp(qnorm(p,z[1],z[2]))),
      d=function(x,z) dnorm(log(-log1p(-x)),z[1],z[2]) /
        ((1-x)*(-log1p(-x))),
      moments=function(z) .normal_transform_moments(z[1],z[2],
        function(y) -expm1(-exp(y))))
  )
}

.tang_control <- function(x,n,type,family) {
  central <- if (type == "S3") c(x[2],x[4]) else c(x[1],x[3])
  mean.hat <- .luo_mean(x,n,type)
  sd.hat <- .wan_sd(x,n,type)
  weibull.start <- (mean.hat/sd.hat)^1.086
  objective <- function(k) {
    cv <- sqrt(gamma(1+2/k)/gamma(1+1/k)^2-1)
    (sd.hat/mean.hat-cv)^2
  }
  weibull.shape <- tryCatch(stats::nlminb(weibull.start,objective,lower=1e-3)$par,
    error=function(e) weibull.start,warning=function(w) weibull.start)
  switch(family,
    normal=list(start=c(mean.hat,sd.hat),lower=c(central[1],1e-3),
      upper=c(central[2],50)),
    lognormal=list(start=c(log(mean.hat/sqrt(1+(sd.hat/mean.hat)^2)),
      sqrt(log(1+(sd.hat/mean.hat)^2))),lower=c(log(central[1]),1e-3),
      upper=c(log(central[2]),50)),
    gamma=list(start=c(mean.hat^2/sd.hat^2,mean.hat/sd.hat^2),
      lower=c(1e-3,1e-3),upper=c(100,100)),
    weibull=list(start=c(weibull.shape,
      mean.hat/gamma(1+1/weibull.shape)),lower=c(1e-3,1e-3),
      upper=c(100,100)),
    beta=list(start={a<-mean.hat*((mean.hat*(1-mean.hat)/sd.hat^2)-1);
      c(a,a*(1-mean.hat)/mean.hat)},lower=c(1e-3,1e-3),upper=c(40,40)),
    loglognormal={tx<-log(-log(x)); ctr<-range(log(-log(central)));
      list(start=c(median(tx),max(IQR(tx)/1.349,1e-3)),lower=c(ctr[1],1e-3),
        upper=c(ctr[2],50))},
    cloglognormal={tx<-log(-log1p(-x)); ctr<-range(log(-log1p(-central)));
      list(start=c(median(tx),max(IQR(tx)/1.349,1e-3)),lower=c(ctr[1],1e-3),
        upper=c(ctr[2],50))})
}

.tang_fit_one <- function(family,x,probs,method=c("wQE","MDE"),
                          selection=c("sse","sae"),n=NULL,type=NULL) {
  method <- match.arg(method); selection <- match.arg(selection)
  # The authors' implementation permits a reported zero for gamma and
  # Weibull fitting; negative summaries remain outside their support.
  if (family != "normal" && any(x < 0)) return(NULL)
  if (family %in% c("beta","loglognormal","cloglognormal") && any(x >= 1)) return(NULL)
  if (is.null(type)) type <- if(length(x)==5) "S3" else "S2"
  if (is.null(n)) n <- 100L
  fun <- .tang_family_functions(family)
  components <- function(z) {
    predicted <- fun$q(probs,z)
    density <- fun$d(predicted,z)
    if (any(!is.finite(predicted)) || any(!is.finite(density)) ||
        any(density <= 0)) return(NULL)
    residual <- x-predicted
    if (method == "wQE") {
      weights <- density^2/(probs*(1-probs))
      if (any(!is.finite(weights)) || any(weights <= 0)) return(NULL)
      value <- sum(weights*residual^2)
      covariance <- diag(1/weights,nrow=length(weights))
    } else {
      k <- length(probs); covariance <- matrix(NA_real_,k,k)
      for (i in seq_len(k)) for (j in i:k) {
        covariance[i,j] <- probs[i]*(1-probs[j])/(density[i]*density[j])
        covariance[j,i] <- covariance[i,j]
      }
      inverse <- tryCatch(qr.solve(covariance),error=function(e) NULL)
      if (is.null(inverse) || any(!is.finite(inverse))) return(NULL)
      weights <- inverse
      value <- drop(crossprod(residual,inverse%*%residual))
    }
    if (!is.finite(value)) return(NULL)
    list(value=value,predicted=predicted,density=density,residual=residual,
         weights=weights,covariance=covariance)
  }
  # Keep the optimization objective algebraically identical to the authors'
  # standalone code.  In particular, non-finite trial values are allowed to
  # make L-BFGS-B fail and the candidate is then marked as unavailable.
  objective <- function(z) {
    predicted <- fun$q(probs,z)
    density <- fun$d(predicted,z)
    residual <- x-predicted
    if (method == "wQE") {
      weights <- density^2/(probs*(1-probs))
      return(sum(weights*residual^2))
    }
    k <- length(probs); covariance <- matrix(NA_real_,k,k)
    for (i in seq_len(k)) for (j in i:k) {
      covariance[i,j] <- probs[i]*(1-probs[j])/(density[i]*density[j])
      covariance[j,i] <- covariance[i,j]
    }
    drop(crossprod(residual,qr.solve(covariance)%*%residual))
  }
  # LLN and CLLN are extensions of the authors' original candidate library.
  # Their transformed-normal tails can yield singular trial covariance
  # matrices far from the optimum; use the same objective with a finite
  # penalty for such trial points so bounded L-BFGS-B can continue.
  if (family %in% c("loglognormal","cloglognormal")) {
    objective <- function(z) {
      comp <- tryCatch(components(z), error=function(e) NULL)
      if (is.null(comp)) 1e100 else comp$value
    }
  }
  control <- .tang_control(x,n,type,family)
  if (any(!is.finite(control$start)) || any(!is.finite(control$lower)) ||
      any(!is.finite(control$upper))) return(NULL)
  fit <- tryCatch(optim(control$start,objective,method="L-BFGS-B",
    lower=control$lower,upper=control$upper),error=function(e) NULL)
  if (is.null(fit)) return(NULL)
  comp <- components(fit$par)
  # The companion code retains a finite fitted parameter vector even when
  # L-BFGS-B reports a nonzero convergence code.
  if (is.null(comp)) return(NULL)
  selection_value <- if (selection == "sse") sum(comp$residual^2) else
    sum(abs(comp$residual))
  list(family=family,method=method,objective=comp$value,
       selection_objective=selection_value,estimate=fun$moments(fit$par),
       par=fit$par,predicted=comp$predicted,residuals=comp$residual,
       density=comp$density,weights=comp$weights,covariance=comp$covariance,
       convergence=fit$convergence)
}

.tang_estimator <- function(x,n,type,families,method,selection) {
  allowed <- c("normal","lognormal","gamma","weibull","beta",
               "loglognormal","cloglognormal")
  bad <- setdiff(families,allowed)
  if (length(bad)) stop("Unknown Tang et al. family: ",paste(bad,collapse=", "))
  probs <- .tang_probs(n,type)
  fits <- lapply(families,.tang_fit_one,x=x,probs=probs,method=method,
                 selection=selection,n=n,type=type)
  names(fits) <- families
  ok <- !vapply(fits,is.null,logical(1))
  if (!any(ok)) stop("No Tang et al. candidate family could be fitted.")
  fits <- fits[ok]
  scores <- vapply(fits,`[[`,numeric(1),"selection_objective")
  best <- fits[[which.min(scores)]]
  list(estimate=best$estimate,selected=best$family,
       selection=selection,selection_objectives=scores,fits=fits,
       probabilities=probs)
}

.bc_transform <- function(x,lambda) if (abs(lambda)<1e-8) log(x) else (x^lambda-1)/lambda
.bc_inverse <- function(y,lambda) if (abs(lambda)<1e-8) exp(y) else
  sign(lambda*y+1)*abs(lambda*y+1)^(1/lambda)

.inverse_mc <- function(mu,sigma,lambda,n_mc) {
  y <- rnorm(n_mc,mu,sigma)
  if (abs(lambda)>=1e-8) {
    lo <- min(-1/lambda,2*mu+1/lambda); hi <- max(-1/lambda,2*mu+1/lambda)
    y <- y[y>=lo & y<=hi]
  }
  z <- .bc_inverse(y,lambda)
  c(mean=mean(z),sd=sd(z))
}

.mcgrath_bc <- function(x,n,type,n_mc) {
  # McGrath et al. (2020), Box-Cox algorithm; cross-checked with
  # estmeansd::bc.mean.sd() version 1.0.1.
  if (any(x<=0)) stop("McGrath2020_BC requires positive reported values.")
  obj <- function(lambda) {
    z <- .bc_transform(x,lambda)
    if(type=="S1") ((z[3]-z[2])/(z[2]-z[1])-1)^2 else if(type=="S2")
      ((z[3]-z[2])/(z[2]-z[1])-1)^2 else
      ((z[4]-z[3])/(z[3]-z[2])-1)^2+((z[5]-z[3])/(z[3]-z[1])-1)^2
  }
  lambda <- max(0,optimize(obj,c(-2,3))$minimum)
  z <- .bc_transform(x,lambda); mu <- .luo_mean(z,n,type); sigma <- .wan_sd(z,n,type)
  list(estimate=.inverse_mc(mu,sigma,lambda,n_mc),lambda=lambda,location=mu,scale=sigma)
}

.cai_mln <- function(x,n,type,n_mc) {
  # Cai et al. (2021), MLN algorithm; cross-checked with
  # estmeansd::mln.mean.sd() version 1.0.1.
  if (any(x<=0)) stop("Cai2021_MLN requires positive reported values.")
  h <- floor(.25*n + 1); j <- floor(.5*n + 1); k <- floor(.75*n + 1)
  loglik <- function(z, mu, sigma) {
    if (!is.finite(sigma) || sigma <= 0) return(-Inf)
    F <- pnorm(z, mu, sigma)
    ld <- sum(dnorm(z, mu, sigma, log = TRUE))
    gap <- function(a, b) log(F[b] - F[a])
    if (type == "S1")
      return(ld + (j - 2)*gap(1, 2) + (n - j - 1)*gap(2, 3))
    if (type == "S2")
      return(ld + (h - 1)*pnorm(z[1], mu, sigma, log.p = TRUE) +
        (j - h - 1)*gap(1, 2) + (k - j - 1)*gap(2, 3) +
        (n - k)*pnorm(z[3], mu, sigma, lower.tail = FALSE, log.p = TRUE))
    ld + (h - 2)*gap(1, 2) + (j - h - 1)*gap(2, 3) +
      (k - j - 1)*gap(3, 4) + (n - k - 1)*gap(4, 5)
  }
  profile <- function(lambda) {
    z <- .bc_transform(x, lambda)
    loglik(z, .luo_mean(z, n, type), .wan_sd(z, n, type))
  }
  lambda <- optimize(profile, c(0, 10), tol = 0.001, maximum = TRUE)$maximum
  if (abs(lambda) < 1e-8) lambda <- 0
  z <- .bc_transform(x,lambda); start <- c(.luo_mean(z,n,type),.wan_sd(z,n,type))
  objective <- function(p) -loglik(z, p[1], p[2])
  fit <- optim(start, objective)
  mu<-fit$par[1]; sigma<-fit$par[2]
  list(estimate=.inverse_mc(mu,sigma,lambda,n_mc),lambda=lambda,location=mu,scale=sigma)
}

#' Apply published estimators of the mean and standard deviation
#'
#' @param n Sample size.
#' @param quantiles Reported values in the order required by `scenario`.
#' @param scenario One of `"quantiles"`, `"range"`, or `"five"`.
#' @param methods One or more identifiers returned by [available_methods()].
#' @param qe_distributions Candidate families for `McGrath2020_QE`.
#'   The same candidates are used for `Tang2026_wQE` and `Tang2026_MDE`.
#' @param tang_selection Candidate-family selection criterion for the Tang et
#'   al. methods: unweighted sum of squared errors (`"sse"`, the default) or
#'   unweighted sum of absolute errors (`"sae"`).
#' @details The Tang et al. methods reproduce the authors' standalone R
#'   implementation, including its moment-based starting values, bounded
#'   `L-BFGS-B` optimization, parameter bounds, and post-fit SSE/SAE family
#'   selection for the original candidate families. The optional
#'   `loglognormal` and `cloglognormal` candidates extend the same QE and Tang
#'   criteria using the corresponding transformed-normal quantiles, densities,
#'   moments, and analogous transformed-scale bounds.
#' @param n_mc Optional Monte Carlo size for inverse Box--Cox moments. If
#'   `NULL`, the reference-software defaults are used: `n + 1000` for BC and
#'   10,000 for MLN.
#' @param seed Optional seed for reproducible BC and MLN estimates.
#' @return A data frame with one row per requested method. Additional fitting
#' details are stored in the `details` attribute.
#' @export
estimate_published_methods <- function(n,quantiles,
    scenario=c("quantiles","range","five","quartiles"),
    methods=available_methods(),
    qe_distributions=c("normal","lognormal","gamma","weibull","beta"),
    tang_selection=c("sse","sae"),
    n_mc=NULL,seed=NULL) {
  scenario<-match.arg(scenario); if(scenario=="quartiles") scenario<-"quantiles"
  tang_selection<-match.arg(tang_selection)
  probs<-.infer_probs(quantiles,scenario); .check_inputs(n,quantiles,probs)
  bad<-setdiff(methods,.published_methods); if(length(bad)) stop("Unknown method(s): ",paste(bad,collapse=", "))
  if(!is.null(seed)) set.seed(seed); type<-.scenario_type(scenario)
  details<-vector("list",length(methods)); names(details)<-methods
  rows<-lapply(seq_along(methods),function(i){
    method<-methods[i]
    ans<-tryCatch({
      if(method=="Hozo2005") est<-.hozo(quantiles,n,type)
      if(method=="Wan2014") est<-.wan(quantiles,n,type)
      if(method=="Luo2018") est<-c(mean=.luo_mean(quantiles,n,type),sd=.wan_sd(quantiles,n,type))
      if(method=="Shi2020_normal") est<-c(mean=.luo_mean(quantiles,n,type),sd=.shi_normal_sd(quantiles,n,type))
      if(method=="Shi2020_lognormal") est<-.shi_lognormal(quantiles,n,type)
      if(method=="McGrath2020_QE") {a<-.mcgrath_qe(quantiles,n,type,qe_distributions);details[[i]]<<-a;est<-a$estimate}
      if(method=="McGrath2020_BC") {a<-.mcgrath_bc(quantiles,n,type,
        if (is.null(n_mc)) n + 1000L else n_mc);details[[i]]<<-a;est<-a$estimate}
      if(method=="Cai2021_MLN") {a<-.cai_mln(quantiles,n,type,
        if (is.null(n_mc)) 10000L else n_mc);details[[i]]<<-a;est<-a$estimate}
      if(method=="Tang2026_wQE") {a<-.tang_estimator(quantiles,n,type,
        qe_distributions,"wQE",tang_selection);details[[i]]<<-a;est<-a$estimate}
      if(method=="Tang2026_MDE") {a<-.tang_estimator(quantiles,n,type,
        qe_distributions,"MDE",tang_selection);details[[i]]<<-a;est<-a$estimate}
      data.frame(method=method,mean=unname(est["mean"]),sd=unname(est["sd"]),status="ok",message="")
    },error=function(e)data.frame(method=method,mean=NA_real_,sd=NA_real_,status="error",message=conditionMessage(e)))
    ans
  })
  out<-do.call(rbind,rows); rownames(out)<-NULL; attr(out,"details")<-details; out
}

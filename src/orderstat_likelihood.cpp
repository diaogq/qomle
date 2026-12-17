#include <Rcpp.h>
#include <cmath>
#include <string>

using Rcpp::NumericVector;

namespace {

inline double logspace_sub(const double logx, const double logy) {
  if (R_FINITE(logx) && !R_FINITE(logy) && logy < 0.0) return logx;
  if (!R_FINITE(logx) || !(logy < logx)) return R_NegInf;
  return logx + std::log1p(-std::exp(logy - logx));
}

struct Eval {
  double logcdf;
  double logsurv;
  double logdens;
};

inline double signed_cuberoot(const double x) {
  if (x == 0.0) return 0.0;
  return std::copysign(std::pow(std::abs(x), 1.0 / 3.0), x);
}

Eval evaluate_one(const double x, const NumericVector& par,
                  const std::string& family, const double zmin,
                  const double zmax) {
  Eval out{R_NaN, R_NaN, R_NaN};

  if (family == "normal") {
    const double sigma = std::exp(par[1]);
    out.logcdf = R::pnorm(x, par[0], sigma, true, true);
    out.logsurv = R::pnorm(x, par[0], sigma, false, true);
    out.logdens = R::dnorm(x, par[0], sigma, true);
    return out;
  }

  if (family == "lognormal" || family == "shifted_lognormal") {
    const double sigma = std::exp(par[1]);
    const double shift = family == "shifted_lognormal" ?
      -zmin + std::exp(par[2]) : 0.0;
    const double y = x + shift;
    out.logcdf = R::plnorm(y, par[0], sigma, true, true);
    out.logsurv = R::plnorm(y, par[0], sigma, false, true);
    out.logdens = R::dlnorm(y, par[0], sigma, true);
    return out;
  }

  if (family == "sqrtnormal" || family == "shifted_sqrtnormal") {
    const double sigma = std::exp(par[1]);
    const double shift = family == "shifted_sqrtnormal" ?
      -zmin + std::exp(par[2]) : 0.0;
    const double y = x + shift;
    const double lognorm = R::pnorm(0.0, par[0], sigma, false, true);
    if (y <= 0.0) {
      out.logcdf = R_NegInf;
      out.logsurv = 0.0;
      out.logdens = R_NegInf;
      return out;
    }
    const double root = std::sqrt(y);
    const double logrootcdf = R::pnorm(root, par[0], sigma, true, true);
    const double logzerocdf = R::pnorm(0.0, par[0], sigma, true, true);
    out.logcdf = logspace_sub(logrootcdf, logzerocdf) - lognorm;
    out.logsurv = R::pnorm(root, par[0], sigma, false, true) - lognorm;
    out.logdens = R::dnorm(root, par[0], sigma, true) -
      std::log(2.0) - std::log(root) - lognorm;
    return out;
  }

  if (family == "cubertnormal" || family == "shifted_cubertnormal") {
    const double sigma = std::exp(par[1]);
    const double shift = family == "shifted_cubertnormal" ? par[2] : 0.0;
    const double root = signed_cuberoot(x + shift);
    out.logcdf = R::pnorm(root, par[0], sigma, true, true);
    out.logsurv = R::pnorm(root, par[0], sigma, false, true);
    out.logdens = R::dnorm(root, par[0], sigma, true) -
      std::log(3.0) - 2.0 * std::log(std::abs(root));
    return out;
  }

  if (family == "logitnormal" || family == "probitnormal" ||
      family == "loglognormal" || family == "cloglognormal") {
    if (x <= 0.0) return Eval{R_NegInf, 0.0, R_NegInf};
    if (x >= 1.0) return Eval{0.0, R_NegInf, R_NegInf};
    const double sigma = std::exp(par[1]);
    double link = R_NaN, logjac = R_NaN;
    bool increasing = true;
    if (family == "logitnormal") {
      link = std::log(x) - std::log1p(-x);
      logjac = -std::log(x) - std::log1p(-x);
    } else if (family == "probitnormal") {
      link = R::qnorm(x, 0.0, 1.0, true, false);
      logjac = -R::dnorm(link, 0.0, 1.0, true);
    } else if (family == "loglognormal") {
      link = std::log(-std::log(x));
      logjac = -std::log(x) - std::log(-std::log(x));
      increasing = false;
    } else {
      link = std::log(-std::log1p(-x));
      logjac = -std::log1p(-x) - std::log(-std::log1p(-x));
    }
    out.logcdf = R::pnorm(link, par[0], sigma, increasing, true);
    out.logsurv = R::pnorm(link, par[0], sigma, !increasing, true);
    out.logdens = R::dnorm(link, par[0], sigma, true) + logjac;
    return out;
  }

  if (family == "kumaraswamy") {
    if (x <= 0.0) return Eval{R_NegInf, 0.0, R_NegInf};
    if (x >= 1.0) return Eval{0.0, R_NegInf, R_NegInf};
    const double a = std::exp(par[0]);
    const double b = std::exp(par[1]);
    const double logsurv = b * std::log1p(-std::pow(x, a));
    out.logcdf = logspace_sub(0.0, logsurv);
    out.logsurv = logsurv;
    out.logdens = std::log(a) + std::log(b) + (a - 1.0)*std::log(x) +
      (b - 1.0)*std::log1p(-std::pow(x, a));
    return out;
  }

  if (family == "unit_gamma" || family == "unit_weibull") {
    if (x <= 0.0) return Eval{R_NegInf, 0.0, R_NegInf};
    if (x >= 1.0) return Eval{0.0, R_NegInf, R_NegInf};
    const double shape = std::exp(par[0]);
    const double scale = std::exp(par[1]);
    const double latent = -std::log(x);
    if (family == "unit_gamma") {
      out.logcdf = R::pgamma(latent, shape, scale, false, true);
      out.logsurv = R::pgamma(latent, shape, scale, true, true);
      out.logdens = R::dgamma(latent, shape, scale, true) - std::log(x);
    } else {
      out.logcdf = R::pweibull(latent, shape, scale, false, true);
      out.logsurv = R::pweibull(latent, shape, scale, true, true);
      out.logdens = R::dweibull(latent, shape, scale, true) - std::log(x);
    }
    return out;
  }

  double y = x;
  if (family == "shifted_exponential" || family == "shifted_gamma" ||
      family == "shifted_weibull") {
    const int shift_index = family == "shifted_exponential" ? 1 : 2;
    y += -zmin + std::exp(par[shift_index]);
  }

  if (family == "exponential" || family == "shifted_exponential") {
    const double scale = std::exp(-par[0]);
    out.logcdf = R::pexp(y, scale, true, true);
    out.logsurv = R::pexp(y, scale, false, true);
    out.logdens = R::dexp(y, scale, true);
    return out;
  }

  if (family == "gamma" || family == "shifted_gamma") {
    const double shape = std::exp(par[0]);
    const double scale = std::exp(par[1]);
    out.logcdf = R::pgamma(y, shape, scale, true, true);
    out.logsurv = R::pgamma(y, shape, scale, false, true);
    out.logdens = R::dgamma(y, shape, scale, true);
    return out;
  }

  if (family == "weibull" || family == "shifted_weibull") {
    const double shape = std::exp(par[0]);
    const double scale = std::exp(par[1]);
    out.logcdf = R::pweibull(y, shape, scale, true, true);
    out.logsurv = R::pweibull(y, shape, scale, false, true);
    out.logdens = R::dweibull(y, shape, scale, true);
    return out;
  }

  if (family == "beta" || family == "location_scale_beta") {
    const double shape1 = std::exp(par[0]);
    const double shape2 = std::exp(par[1]);
    double scale = 1.0;
    if (family == "location_scale_beta") {
      const double a = zmin - std::exp(par[2]);
      const double b = zmax + std::exp(par[3]);
      scale = b - a;
      y = (x - a) / scale;
    }
    out.logcdf = R::pbeta(y, shape1, shape2, true, true);
    out.logsurv = R::pbeta(y, shape1, shape2, false, true);
    out.logdens = R::dbeta(y, shape1, shape2, true) - std::log(scale);
    return out;
  }

  Rcpp::stop("Unsupported distribution family in compiled likelihood.");
}

} // namespace

// [[Rcpp::export(rng = false)]]
double cpp_orderstat_loglik(const NumericVector& par, const std::string& family,
                            const int n, const NumericVector& probs,
                            const NumericVector& quantiles) {
  const int k = quantiles.size();
  if (k < 2 || probs.size() != k) return R_NegInf;
  const double zmin = quantiles[0];
  const double zmax = quantiles[k - 1];

  NumericVector logcdf(k), logsurv(k), logdens(k), ranks(k);
  Rcpp::LogicalVector exact(k);
  for (int j = 0; j < k; ++j) {
    const double h = 1.0 + (n - 1.0) * probs[j];
    const bool is_exact = std::abs(h - std::round(h)) < 1e-10;
    ranks[j] = is_exact ? std::round(h) : std::floor(h + 1e-12);
    exact[j] = is_exact;
    const Eval value = evaluate_one(quantiles[j], par, family, zmin, zmax);
    if (R_IsNaN(value.logcdf) || R_IsNaN(value.logsurv) ||
        R_IsNaN(value.logdens)) return R_NegInf;
    logcdf[j] = value.logcdf;
    logsurv[j] = value.logsurv;
    logdens[j] = value.logdens;
  }

  double ll = (ranks[0] - static_cast<int>(exact[0])) * logcdf[0];
  if (exact[0]) ll += logdens[0];
  for (int j = 1; j < k; ++j) {
    const double count = ranks[j] - ranks[j - 1] - static_cast<int>(exact[j]);
    if (count < 0.0) return R_NegInf;
    const double loggap = logspace_sub(logcdf[j], logcdf[j - 1]);
    if (count > 0.0) ll += count * loggap;
    if (exact[j]) ll += logdens[j];
  }
  ll += (n - ranks[k - 1]) * logsurv[k - 1];
  return R_FINITE(ll) ? ll : R_NegInf;
}

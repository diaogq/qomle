# qomle 0.5.3

* Audited all published comparison estimators against their source formulas
  and available reference software. QE now uses the `estmeansd` starting
  values, bounds, and L-BFGS-B fitting convention; MLN now uses the integer-rank
  likelihood and Monte Carlo defaults of `estmeansd` 1.0.1. Added automated
  equivalence tests for `metaBLUE`, `estmeansd`, and the Tang et al. companion
  examples.

* `confint.qomle_bootstrap()` can now recalculate percentile, basic, and
  bias-corrected percentile intervals at any valid confidence level directly
  from the stored bootstrap replicates. Changing the interval method or level
  no longer requires rerunning the bootstrap.
* Package and application startup checks now distinguish the current published-
  method interface, including the `tang_selection` argument, from earlier
  development builds.
* Package documentation and the bundled Shiny application now report the
  package version consistently.

# qomle 0.5.1

* Tang et al. (2026) wQE and MDE now reproduce the authors' standalone R
  implementation, including its bounded L-BFGS-B optimization, moment-based
  starting values, parameter bounds, covariance inversion, and SSE/SAE family
  selection.

# Published-method reference-equivalence audit

Audit date: 2026-12-13

The comparison estimators in `qomle` 0.5.3 were checked against the source
articles and, when available, authoritative software:

- `Luo2018` and `Wan2014`: `metaBLUE` 1.0.0.
- `McGrath2020_QE`, `McGrath2020_BC`, and `Cai2021_MLN`: `estmeansd` 1.0.1.
- `Tang2026_wQE` and `Tang2026_MDE`: the authors' companion repository
  (`xiaoyu9411/MDE`), commit `b086913` as retrieved for this audit.
- `Hozo2005`, `Shi2020_normal`, and `Shi2020_lognormal`: equations in the
  corresponding publications; no separate study-level estimator package was
  used as the numerical authority.

For `metaBLUE` and `estmeansd`, tests covered the range, quartile, and
five-element scenarios. In a further audit using 60 generated positive-data
cases (20 per scenario), the maximum absolute discrepancies were:

| Estimator component | Maximum absolute discrepancy |
|---|---:|
| Luo mean | 0 |
| Wan SD | 0 |
| QE mean | 3.997e-15 |
| QE SD | 1.665e-15 |
| Box--Cox mean | 0 |
| Box--Cox SD | 0 |
| MLN mean | 0 |
| MLN SD | 0 |

The stochastic Box--Cox and MLN comparisons used the same random-number seed
in both packages. The default Monte Carlo sizes now follow `estmeansd`: `n +
1000` for Box--Cox and 10,000 for MLN. A user-supplied `n_mc` overrides these
defaults.

For Tang et al., all six published companion-code examples (two methods by
three scenarios) agreed within `1e-10`. An additional 30 generated gamma-data
cases per method gave the same selected family in every case; the largest
absolute difference was `6.25e-7` for wQE and `6.07e-11` for MDE, consistent
with L-BFGS-B numerical tolerance.

The executable regression tests are in
`tests/testthat/test-published-reference-equivalence.R`.

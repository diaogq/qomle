# Method references and software attribution

The published estimators in `R/published_methods.R` are reimplementations in
the `qomle` interface. They are not presented as original methods of this
package.

| Package identifier | Primary methodological reference | Reference implementation used for validation |
|---|---|---|
| `Hozo2005` | Hozo SP, Djulbegovic B, Hozo I. Estimating the mean and variance from the median, range, and the size of a sample. *BMC Medical Research Methodology*. 2005;5:13. https://doi.org/10.1186/1471-2288-5-13 | Formula checked against the publication |
| `Wan2014` | Wan X, Wang W, Liu J, Tong T. Estimating the sample mean and standard deviation from the sample size, median, range and/or interquartile range. *BMC Medical Research Methodology*. 2014;14:135. https://doi.org/10.1186/1471-2288-14-135 | `metaBLUE` 1.0.0, `Wan.std()` |
| `Luo2018` | Luo D, Wan X, Liu J, Tong T. Optimally estimating the sample mean from the sample size, median, mid-range, and/or mid-quartile range. *Statistical Methods in Medical Research*. 2018;27:1785–1805. https://doi.org/10.1177/0962280216669183 | `metaBLUE` 1.0.0, `Luo.mean()` |
| `Shi2020_normal` | Shi J, Luo D, Weng H, et al. Optimally estimating the sample standard deviation from the five-number summary. *Research Synthesis Methods*. 2020;11:641–654. https://doi.org/10.1002/jrsm.1429 | Formula checked against the publication and the implementation used by `metamedian` |
| `Shi2020_lognormal` | Shi J, Tong T, Wang Y, Genton MG. Estimating the mean and variance from the five-number summary of a log-normal distribution. *Statistics and Its Interface*. 2020;13:519–531. https://doi.org/10.4310/SII.2020.v13.n4.a9 | Formula checked against the publication and the implementation used by `metamedian` |
| `McGrath2020_QE` | McGrath S, Zhao X, Steele R, et al. Estimating the sample mean and standard deviation from commonly reported quantiles in meta-analysis. *Statistical Methods in Medical Research*. 2020;29:2520–2537. https://doi.org/10.1177/0962280219889080 | `estmeansd` 1.0.1, `qe.mean.sd()` |
| `McGrath2020_BC` | McGrath S, Zhao X, Steele R, et al. Same article as above. | `estmeansd` 1.0.1, `bc.mean.sd()` |
| `Cai2021_MLN` | Cai S, Zhou J, Pan J. Estimating the sample mean and standard deviation from order statistics and sample size in meta-analysis. *Statistical Methods in Medical Research*. 2021;30:2701–2719. https://doi.org/10.1177/09622802211047348 | `estmeansd` 1.0.1, `mln.mean.sd()` |
| `Tang2026_wQE` | Tang X, Tong T, Zhang X, Chu H. Minimum distance estimation of mean and standard deviation from reported quantiles. *Research Synthesis Methods*. 2026;17:958–975. https://doi.org/10.1017/rsm.2026.10090 | Independent implementation of equations (8) and (10), numerically cross-checked against the authors' companion repository: https://github.com/xiaoyu9411/MDE |
| `Tang2026_MDE` | Tang X, Tong T, Zhang X, Chu H. Same article as above. | Independent implementation of equations (9) and (10), numerically cross-checked against the authors' companion repository: https://github.com/xiaoyu9411/MDE |

The `metaBLUE` and `estmeansd` packages are GPL-licensed. The `qomle`
implementations were written within this package from the published algorithms
and were numerically cross-checked against those packages; neither package is
an installation-time or run-time dependency.

The Tang et al. estimators were independently written from the published
equations. Their companion implementation was used only for validation and is
not copied, imported, or required at run time. Following that implementation,
the probabilities assigned to the reported minimum and maximum are
`0.625/n` and `1 - 0.625/n`, respectively.

Automated reference-equivalence tests compare the Wan and Luo results with
`metaBLUE` 1.0.0, and the QE, Box--Cox, and MLN results with `estmeansd` 1.0.1
under all three summary scenarios. The Tang tests use the numerical results
from the examples in the authors' companion code. The stochastic Box--Cox and
MLN comparisons set the same random-number seed in both packages.

## Direct median-based pooling

The `pool_medians()` implementation follows:

- McGrath S, Zhao X, Qin ZZ, Steele R, Benedetti A. One-sample aggregate data
  meta-analysis of medians. *Statistics in Medicine*. 2019;38:969--984.
  https://doi.org/10.1002/sim.8013
- McGrath S, Sohn H, Steele R, Benedetti A. Meta-analysis of the difference of
  medians. *Biometrical Journal*. 2020;62:69--98.
  https://doi.org/10.1002/bimj.201900036



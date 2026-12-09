# betascoreCorEllip 0.1.1

* References completed with their arXiv identifiers and versions. The methods
  are described in Martin and Marin (2026), arXiv:2612.12504v1,
  <https://arxiv.org/abs/2612.12504v1>, and the package extends 'betascoreCor'
  of Martin and Almaraz (2026), arXiv:2012.14238v3,
  <https://arxiv.org/abs/2012.14238v3>. No change in the functions.

# betascoreCorEllip 0.1.0

* First version, the elliptical extension of 'betascoreCor' 0.1.0, to be merged
  into it. It contains the functions of 'betascoreCor' with the same names and
  arguments, and in addition:
* Argument `correction` of `bctest()` and `bcpath()`. With `correction = "tau"`
  the test-statistic is divided by an estimate of the factor tau(beta, g) of
  its distribution under the null hypothesis at an elliptical distribution,
  and the tests keep their asymptotic size over the whole elliptical family
  (and, for complete uncorrelatedness, for independent, identically
  distributed and symmetric components). `"tau.radial"` uses the estimator
  based on the squared radius and `"sigma1"` the ratio of the constants of
  Tyler, for comparison. The default, `"none"`, gives the tests of
  'betascoreCor'.
* `bctau()`, the estimators of tau(beta, g) based on cross moments and on the
  squared radius. The observations are standardized with the symmetric square
  root of the estimated correlation matrix and the estimated standard
  deviations, so that the estimates do not depend on the units of the
  variables.
* `bcsigma1()`, the estimator of the ratio of the constants of Tyler (1983).
* `bcelliptic()`, the scale factor, the constant sigma1 of Tyler (1983) and the
  factor tau for the multivariate normal, t and power exponential
  distributions.
* `bckendall()`, the test of equicorrelation based on Kendall's rank
  correlations of Perreault, Neslehova and Duchesne (2023), also reported by
  `bcclassical()` for the hypothesis `"equi.unknown"`.
* The simulation results of the paper of Martin and Almaraz (`bcsim()`) and
  the vignettes of 'betascoreCor' are not included.

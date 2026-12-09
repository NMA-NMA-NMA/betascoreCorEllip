# betascoreCorEllip

Robust Rao's beta-score tests on the correlation matrix, corrected so that
they keep their asymptotic size over the whole family of elliptical
distributions, for four hypotheses: a specified correlation matrix, a fixed
equicorrelation, complete uncorrelatedness and an equicorrelation with an
unknown common coefficient. The tuning parameter `beta >= 0` balances
robustness and efficiency, and `beta = 0` gives the classical Rao's score
test. The test-statistic is divided by an estimate of the factor tau(beta, g)
of its distribution under the null hypothesis, based on cross moments of the
standardized observations.

The package is the elliptical extension of
[betascoreCor](https://github.com/NMA-NMA-NMA/betascoreCor) and will be merged
into it. The functions have the same names, so the two packages should not be
attached at the same time.

## Installation

```r
# install.packages("remotes")
remotes::install_github("NMA-NMA-NMA/betascoreCorEllip")
```

## Example

```r
library(betascoreCorEllip)
data("heptathlon", package = "HSAUR2")
X <- as.matrix(heptathlon[, 1:7])
run <- c("hurdles", "run200m", "run800m")
X[, run] <- -X[, run]

bctest(X, "equi.unknown", beta = 0.1, correction = "tau")   # corrected test
bcpath(X, "equi.unknown", beta = seq(0, 0.4, by = 0.1),
       correction = "tau")                                  # against beta
bckendall(X)                                                # Kendall, for comparison

bcelliptic(0.3, 3, "t", df = 5)   # sigma1 and tau at the t distribution
```

## References

Martin, N. and Marin, J. M. (2026). Robust Rao's score tests on correlation
matrices under elliptical distributions. arXiv:2612.12504v1.
<https://arxiv.org/abs/2612.12504v1>

Martin, N. and Almaraz, E. (2026). Rao's score tests on correlation matrices.
arXiv:2012.14238v3. <https://arxiv.org/abs/2012.14238v3>

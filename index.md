# multibayes

**multibayes** is an R package for making claims about several
parameters from a Bayesian model, when the number of tests should be
taken into account.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("mar-cald/multibayes")
```

## What it does

| Function | Input | Output |
|----|----|----|
| [`pd.adjust()`](https://mar-cald.github.io/multibayes/reference/pd.adjust.md) | Posterior draws, or a vector of *pd* values | For each parameter, the probability of direction (*pd*) and its value under a more skeptical prior (`pd.adj`) |
| [`joint()`](https://mar-cald.github.io/multibayes/reference/joint.md) | Posterior draws | Simultaneous credible intervals, or with `interval = FALSE` the joint probability of the strongest directional claims |

### `pd.adjust()`

A direction is usually claimed when *pd* reaches a threshold such as
0.975. With many parameters, this rule makes more and more wrong claims.
[`pd.adjust()`](https://mar-cald.github.io/multibayes/reference/pd.adjust.md)
separates two choices.

- `threshold` (`c`, default 0.975) is the posterior probability you
  require to make a claim. It stays the same whatever the number of
  tests.
- `pi.max` is the largest prior probability you allow for either
  direction of a parameter. With 0.5 nothing changes. A larger value
  makes the prior more skeptical about each claim.

`pd.adj` is the posterior probability of the favored direction when that
direction has prior probability `1 - pi.max`. A direction is claimed
when `pd.adj >= c`, which is the same as `pd >= c*`, a larger value
shown in the output. The model is not refitted.

To choose `pi.max`, think of how many effects in the family could be
null. That proportion is a reference value. If as many as 70% of the
effects were null, at most 30% would lie in each direction, so each
direction should be allowed a prior probability as low as 0.3, which
gives `pi.max = 0.7`. A larger value gives fewer false claims at a cost
in power. The same `pi.max` is used for every test, so you should be
equally skeptical of a claim about any parameter in the family. The
parameters can be on different scales. If the direction of a parameter
is already known, its null value can be set to a minimum effect of
practical interest in that direction (`null.value` takes one value per
parameter), with the prior of the fitted model centred on it. `pd.adj`
remains a probability about the direction of a parameter. Alternatively,
`p0` sets the largest prior probability that no claim in the family is
correct, and `pi.max` is then `p0^(1/m)` for `m` tests, which suits the
aim of avoiding any false claim in the family.

The prior of the fitted model must be continuous and symmetric about the
null value, as flat priors and symmetric priors centred on it are
(normal or Student-t priors, for example).

``` r

library(multibayes)
draws <- MASS::mvrnorm(4000, mu = c(1, 0.2, 3), Sigma = diag(3))
colnames(draws) <- c("b1", "b2", "b3")

res <- pd.adjust(draws = draws, pi.max = 0.7)
res          # pd, pd.adj, and the thresholds
plot(res)    # pd.adj, pd, and the range of the posterior probability as the prior changes
```

### `joint()`

``` r

joint(draws)                     # simultaneous credible intervals
joint(draws, interval = FALSE)   # joint probability of the strongest claims
```

The simultaneous intervals suit the aim of avoiding any false claim in
the family. The joint probability is useful when a set of claims and
their directions are specified in advance and evaluated together.
Simultaneous intervals need more draws as the number of parameters
grows, and
[`joint()`](https://mar-cald.github.io/multibayes/reference/joint.md)
warns when there are too few.

## Citation

> Calderan, M., Gambarota, F., Finos, L., & Altoè, G. (2026). A
> Prior-Odds Adjustment for the Probability of Direction in Multiple
> Testing. Retrieved from <https://osf.io/preprints/psyarxiv/8zwx2_v2>

Run `citation("multibayes")` in R for the full reference (article and
package entries).

------------------------------------------------------------------------

## License

GNU General Public License, Version 3

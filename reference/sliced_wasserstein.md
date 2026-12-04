# Sliced Wasserstein Distance

Estimates the pairwise sliced Wasserstein distances between empirical
distributions represented as matrices using Monte Carlo simulation. This
is a wrapper around
[`compute_all_distances()`](https://janhove.github.io/slicer/reference/compute_all_distances.md).

## Usage

``` r
sliced_wasserstein(
  distributions,
  p = 2,
  A = NULL,
  trafo = c("none", "scale", "whiten", "Cholesky", "ZCA", "ZCA-cor", "PCA", "PCA-cor"),
  test_idx = NULL,
  equal_weighting = TRUE,
  L = 50,
  seed = NULL,
  verbose = TRUE
)
```

## Arguments

- distributions:

  List of matrices representing empirical distributions.

- p:

  Order of sliced Wasserstein distance. Defaults to 2.

- A:

  Optionally, an invertible matrix specifying a linear transformation to
  be applied to all input distributions.

- trafo:

  Transformation to be applied to all distributions. Defaults to
  `"none"`. Ignored if `A` is supplied. See details.

- test_idx:

  Optionally, a vector of indices. If supplied, skip the distance
  computations between distribution pairs whose indices both occur in
  this vector. If a `trafo` is specified, these distributions aren't
  used to estimate the scaling or whitening transformation to be used.

- equal_weighting:

  Only relevant if `trafo` is specified. If `TRUE` (default), the pooled
  covariance matrix is the mean of covariance matrices of the individual
  distributions. If `FALSE`, the matrices representing the distributions
  are concatenated and the covariance matrix of this combined matrix is
  used.

- L:

  Number of random projection directions. Defaults to 50.

- seed:

  Optional random seed.

- verbose:

  If `TRUE`, show progress.

## Value

Matrix with estimated sliced Wasserstein distances of order `p` the
distributions.

## Transformations

Sliced Wasserstein distances are scale-sensitive: if you know the sliced
Wasserstein distances between distributions of heights and weights
expressed in feet and pounds, there's no way to convert these to sliced
Wasserstein distances between the same distributions, but with the
variables expressed in metres and kilograms. Standardising the
distributions in some way may therefore be a good idea. **Scaling** or
**whitening** the distributions may therefore be a good idea.

If the parameter `trafo` is specified, a common scaling or whitening
transformation is applied to all distributions. To this end, a pooled
covariance matrix for the `distributions` (save for those indexed by
`test_idx`) is constructed. If `equal_weighting == TRUE` (default), this
pooled covariance matrix is the average of the covariance matrices of
the individual distributions; otherwise, all matrices in `distributions`
are concatenated, and the covariance matrix of this combined
distribution is used.

If `trafo == "scale"`, this pooled covariance matrix is used to
construct a scaling matrix that is used to transform each distribution.

If
`trafo %in% c("whiten", "Cholesky", "ZCA", "ZCA-cor", "PCA", "PCA-cor")`,
the pooled covariance matrix is used to construct a whitening matrix
using the method specified. For sliced Wasserstein distances, the
whitening method itself doesn't matter; when `"whiten"` is specified,
`"Cholesky"` whitening is used.

Under the hood, it is not the distributions that are transformed but
rather the projection directions. In typical use cases, this is a bit
more efficient.

## Examples

``` r
M1 <- matrix(rlnorm(50), ncol = 5)
M2 <- matrix(rnorm(250), ncol = 5)
M3 <- matrix(rcauchy(75), ncol = 5)
sliced_wasserstein(list(M1, M2, M3), L = 20, verbose = FALSE)
#>          [,1]     [,2]     [,3]
#> [1,] 0.000000 1.699823 4.609548
#> [2,] 1.699823 0.000000 4.751587
#> [3,] 4.609548 4.751587 0.000000

sliced_wasserstein(list(M1, M2, M3), L = 20, verbose = FALSE, trafo = "whiten")
#>          [,1]     [,2]     [,3]
#> [1,] 0.000000 0.905068 1.621010
#> [2,] 0.905068 0.000000 1.246946
#> [3,] 1.621010 1.246946 0.000000
```

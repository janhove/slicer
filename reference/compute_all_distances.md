# Pairwise Wasserstein Distances Along Projection Directions Between Several Empirical Distributions

This function computes Wasserstein distances between the projections of
several empirical directions along specified projection directions. The
projection directions can optionally be transformed by means of a linear
map. The functions can output the distances along each projection
direction, or the distances averaged over projection directions. If the
projection directions are uniformly sampled from the unit sphere (using
[`generate_directions()`](https://janhove.github.io/slicer/reference/generate_directions.md)),
the averaged version estimates the sliced Wasserstein distances.

## Usage

``` r
compute_all_distances(
  distributions,
  thetas = NULL,
  A = NULL,
  trafo = c("none", "scale", "whiten", "Cholesky", "ZCA", "ZCA-cor", "PCA", "PCA-cor"),
  p = 2,
  verbose = TRUE,
  average = FALSE,
  test_idx = NULL,
  equal_weighting = TRUE
)
```

## Arguments

- distributions:

  A list of matrices representing empirical distributions.

- thetas:

  A matrix, each row of which represents a projection direction.

- A:

  Optionally, a matrix used to transform each projection direction.

- trafo:

  Transformation to be applied to all distributions. Defaults to
  `"none"`. Ignored if `A` is supplied. See details.

- p:

  Order of the Wasserstein distances. Defaults to 2.

- verbose:

  If `TRUE`, show progress.

- average:

  If `FALSE`, the distance matrix for each projection direction is
  output. If `TRUE`, the distance matrices for the different projection
  directions are averaged. See details below.

- test_idx:

  Optionally, a vector of indices. If supplied, skip the distance
  computations between distribution pairs whose indices both occur in
  this vector.

- equal_weighting:

  Only relevant if `trafo` is specified. If `TRUE` (default), the pooled
  covariance matrix is the mean of covariance matrices of the individual
  distributions. If `FALSE`, the matrices representing the distributions
  are concatenated and the covariance matrix of this combined matrix is
  used.

## Value

If `keep_projections = TRUE`, a list of matrices containing
p-Wasserstein distances raised to the p-th power, one for each
projection direction; otherwise, a matrix with the averages of the
p-Wasserstein distances raised to the p-th power.

## Averaging

When using `average = TRUE`, the distances are raised to the p-th power,
averaged for each distribution pair, and then the p-th root is computed.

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
M1 <- matrix(rnorm(50), ncol = 5)
M2 <- matrix(rnorm(50), ncol = 5)
M3 <- matrix(rnorm(250), ncol = 5)

# Sliced Wasserstein of order 2
my_directions <- generate_directions(20, 5)
compute_all_distances(list(M1, M2, M3), my_directions,
  average = TRUE, verbose = FALSE)
#>           [,1]      [,2]      [,3]
#> [1,] 0.0000000 0.6104348 0.4788046
#> [2,] 0.6104348 0.0000000 0.5193320
#> [3,] 0.4788046 0.5193320 0.0000000

# Sliced Wasserstein of order 1
compute_all_distances(list(M1, M2, M3), my_directions, p = 1,
  average = TRUE, verbose = FALSE)
#>           [,1]      [,2]      [,3]
#> [1,] 0.0000000 0.4833153 0.3750074
#> [2,] 0.4833153 0.0000000 0.4101071
#> [3,] 0.3750074 0.4101071 0.0000000

# Marginal squared 2-Wasserstein distances:
marginal_wass <- compute_all_distances(list(M1, M2, M3), diag(1, 5),
  average = FALSE, verbose = FALSE)
marginal_wass[[3]] # along third dimension
#>           [,1]      [,2]      [,3]
#> [1,] 0.0000000 0.6347678 0.3158111
#> [2,] 0.6347678 0.0000000 0.5919710
#> [3,] 0.3158111 0.5919710 0.0000000

# Reweight projection directions (shear transformation)
A <- diag(c(4, 0.5, 3, 2, 1))
shear_wass <- compute_all_distances(list(M1, M2, M3), diag(1, 5), A = A,
  average = FALSE, verbose = FALSE)
shear_wass[[3]]
#>           [,1]     [,2]      [,3]
#> [1,] 0.0000000 1.904303 0.9474332
#> [2,] 1.9043034 0.000000 1.7759130
#> [3,] 0.9474332 1.775913 0.0000000

# Use Cholesky whitening
cholesky_was <- compute_all_distances(list(M1, M2, M3), diag(1, 5),
  trafo = "Cholesky")
#> Computing transformation matrix...
#> Transforming...
#> Projecting...
#> Computing distances...
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |==============                                                        |  20%
  |                                                                            
  |============================                                          |  40%
  |                                                                            
  |==========================================                            |  60%
  |                                                                            
  |========================================================              |  80%
  |                                                                            
  |======================================================================| 100%
```

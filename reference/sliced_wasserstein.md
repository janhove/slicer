# Sliced Wasserstein Distance

Estimates the pairwise sliced Wasserstein distances between empirical
distributions represented as matrices using Monte Carlo simulation. This
is a wrapper around
[`compute_all_distances()`](https://janhove.github.io/slicer/reference/compute_all_distances.md).

Optionally, a matrix `thetas` can be supplied. Each row of `thetas` will
be interpreted as a projection direction. These rows do not have to be
unit vectors, allowing users to transform the projection directions
rather than the matrices.

## Usage

``` r
sliced_wasserstein(
  distributions,
  p = 2,
  thetas = NULL,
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

- thetas:

  Optionally, a matrix, each row of which represents a projection
  direction.

- L:

  If no `thetas` are provided, `L` random projection directions are
  generated. Defaults to 50.

- seed:

  Optional random seed.

- verbose:

  If `TRUE`, show progress.

## Value

Matrix with estimated sliced Wasserstein distances of order `p` the
distributions.

## Examples

``` r
M1 <- matrix(rnorm(50), ncol = 5)
M2 <- matrix(rnorm(250), ncol = 5)
M3 <- matrix(rcauchy(75), ncol = 5)
sliced_wasserstein(list(M1, M2, M3), L = 20, verbose = FALSE)
#>           [,1]      [,2]     [,3]
#> [1,] 0.0000000 0.6487079 4.993523
#> [2,] 0.6487079 0.0000000 4.751587
#> [3,] 4.9935229 4.7515869 0.000000
```

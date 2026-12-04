# How to compute Wasserstein and sliced Wasserstein distances

## Goal

This vignette explains how you can use `slicer` to compute Wasserstein
distances between univariate empirical distributions as well as sliced
Wasserstein distances between multivariate empirical distributions.

## Wasserstein distances between univariate empirical distributions

Let’s first load the `slicer` package and set a random seed.

``` r

library(slicer)
set.seed(20261127)
```

Given two empirical distributions on $`\mathbb{R}`$,

``` math
P = \frac{1}{m}\sum_{i=1}^m \delta_{x_i}
```
and

``` math
Q = \frac{1}{n}\sum_{j=1}^n \delta_{y_j},
```

we want to compute the Wasserstein distance of order
$`p \in [1, \infty)`$ between $`P`$ and $`Q`$. This is defined as

``` math
\mathbf{W}_p(P, Q) := \min_{\substack{X \sim P \\ Y \sim Q}} \left(\mathbb{E}|X - Y|^p\right)^{1/p}.
```

The distributions $`P`$ and $`Q`$ are represented as the vectors (or
matrices) $`x = (x_1, \dots, x_m) \in \mathbb{R}^{m \times 1}`$ and
$`y = (y_1, \dots, y_n) \in \mathbb{R}^{n \times 1}`$, respectively. For
instance,

``` r

P <- rnorm(25)
Q <- rcauchy(14)
```

The **north-west corner** algorithm is used to compute exact Wasserstein
distances of order $`p`$. The function
[`nw_corner_distance()`](https://janhove.github.io/slicer/reference/nw_corner_distance.md)
runs it.

``` r

nw_corner_distance(P, Q, p = 2)
#> [1] 12.9565
nw_corner_distance(P, Q, p = 1)
#> [1] 4.631694
```

This algorithm is essentially a sorting operation with some bells and
whistles. When working with large presorted vectors, you can set the
parameter value for `presorted` to `TRUE` for some speed-up.

Typically, we will have several empirical distributions
$`P_1, \dots, P_N`$. The function
[`compute_all_distances()`](https://janhove.github.io/slicer/reference/compute_all_distances.md)
takes a list of empirical distributions represented as vectors (or
matrices). If we don’t specify anything to the contrary, it will assume
that the input distributions are all univariate. By default, Wasserstein
distances of order $`p = 2`$ are computed.

``` r

P1 <- P
P2 <- Q
P3 <- rt(33, df = 2)
P4 <- rbinom(77, 1, 0.4)
pw_dists <- compute_all_distances(list(P1, P2, P3, P4))
#> No projection directions (thetas) supplied. Assuming univariate distributions.
pw_dists
#>            [,1]     [,2]       [,3]       [,4]
#> [1,]  0.0000000 12.95650  0.7488466  0.6651383
#> [2,] 12.9564978  0.00000 12.8409776 13.1296393
#> [3,]  0.7488466 12.84098  0.0000000  1.3095995
#> [4,]  0.6651383 13.12964  1.3095995  0.0000000
```

Different orders ($`p`$) can be specified, too:

``` r

compute_all_distances(list(P1, P2, P3, P4), p = 1)
#> No projection directions (thetas) supplied. Assuming univariate distributions.
#>           [,1]     [,2]      [,3]      [,4]
#> [1,] 0.0000000 4.631694 0.6089591 0.4935667
#> [2,] 4.6316940 0.000000 4.5050272 5.0493714
#> [3,] 0.6089591 4.505027 0.0000000 0.9382985
#> [4,] 0.4935667 5.049371 0.9382985 0.0000000
```

## Wasserstein distances between projected multivariate distributions

While it is possible to define Wasserstein distances between
$`d`$-dimensional distributions for $`d \geq 2`$, these distances are
expensive to compute. Moreover, they are not Hilbertian. The `slicer`
package does not include any functions for computing Wasserstein
distances between multivariate distributions.

However, what we can do is define a number of vectors
$`\theta_1, \dots, \theta_L \in \mathbb{R}^d`$ and compute
$`p`$-Wasserstein distances between the projections of the distributions
onto these vectors. More precisely, let $`P_1, \dots, P_N`$ be
$`d`$-dimensional empirical distributions and let
$`\theta_1, \dots, \theta_L`$ be projection vectors in $`\mathbb{R}^d`$.
We now compute

``` math
\mathbf{W}_p({\theta_{\ell}}_{\#}^{\star} P_i, {\theta_{\ell}}_{\#}^{\star} P_j)
```
for all $`\ell = 1, \dots, L, 1 \leq i < j \leq N`$, where
$`v_{\#}^{\star}Q`$ is the pushforward (image) measure of $`Q`$ under
the map $`x \mapsto v^{\top}x`$. That is, for $`X \sim Q`$,
$`v_{\#}^{\star}Q`$ is the distribution of $`v^{\top}X`$.

Using `slicer`, we can compute these $`L \cdot N(N-1)/2`$ pairwise
distances as follows. We first represent each $`d`$-dimensional
empirical distribution

``` math
P_i = \frac{1}{n_i}\sum_{k = 1}^{n_i} \delta_{x_{i, k}},
```
with $`x_{i,k} \in \mathbb{R}^d`$, as a matrix,

``` math
M_i = 
\begin{pmatrix}
  x^{\top}_{i, 1} \\
  \vdots \\
  x^{\top}_{i, n_i}
\end{pmatrix} \in \mathbb{R}^{n_i \times d}.
```

We put these matrices $`M_1, \dots, M_N`$ in a list.

Then, we define a matrix

``` math
\Theta = \begin{pmatrix} \theta^{\top}_1 \\ \vdots \\ \theta^{\top}_L \end{pmatrix} \in \mathbb{R}^{L \times d}
```
that contains the projection vectors. If we’re just interested in
obtaining Wasserstein distances between the corresponding marginal
distributions, we set $`\Theta = I_d`$.

Then, we feed the list of $`M`$-matrices and $`\Theta`$ to
[`compute_all_distances()`](https://janhove.github.io/slicer/reference/compute_all_distances.md).

By way of example, we generate a number ($`N`$) of samples from
different Gaussian mixtures with a randomly chosen number of components
$`c ~ \textrm{Unif}(1, 2, \dots, C)`$ using the following code.

``` r

rgmm_random <- function(n, C, d) {
  p <- sample.int(C, 1) 
  mu <- matrix(runif(p * d, -5, 5), nrow = p, ncol = d)
  chol_list <- lapply(seq_len(p), function(j) {
    a <- runif(1, 1, 4)
    A <- matrix(runif(d * d, -1, 1), d, d)
    B <- diag(runif(d, 0, 1), nrow = d)
    Sigma <- a * tcrossprod(A) + B
    chol(Sigma)       
  })
  z <- sample.int(p, n, replace = TRUE)
  X <- matrix(0, nrow = n, ncol = d)
  for (j in seq_len(p)) {
    idx <- which(z == j)
    m <- length(idx)
    if (m > 0) {
      Z <- matrix(rnorm(m * d), m, d)
      X[idx, ] <- Z %*% chol_list[[j]] +
        matrix(mu[j, ], m, d, byrow = TRUE)
    }
  }
  list(distribution = X, components = p)
}
rgmm_random_N <- function(N = 100, n = 50, C = 4, d = 8) {
  replicate(N, rgmm_random(n, C, d), simplify = FALSE)
}
```

We generate $`N = 6`$ 8-dimensional empirical distributions by drawing
samples of size $`n = 500`$ from Gaussian mixture models with between 1
and $`C = 4`$ mixture components. (It is not necessary for the
distributions to be supported on the same number of points.)

``` r

rgmms <- rgmm_random_N(N = 6, n = 500, C = 4, d = 8)
distributions <- lapply(rgmms, `[[`, "distribution") 
```

If we want to compute the pairwise Wasserstein distances between the
corresponding margins (i.e., after projecting the distributions onto
each of the cardinal axes) as well as those between the projections
onto, say, the vector

``` math
\theta_9 = \frac{1}{\sqrt{3}}(0, 1, 0, 1, 0, 0, 0, 1)^{\top},
```
then we put the canonical basis vectors $`e_1, \dots, e_8`$ as well as
$`\theta_9`$ into a matrix:

``` r

Theta <- rbind(
  diag(1, 8),
  1/sqrt(3) * c(0, 1, 0, 1, 0, 0, 0, 1)
)
Theta
#>       [,1]      [,2] [,3]      [,4] [,5] [,6] [,7]      [,8]
#>  [1,]    1 0.0000000    0 0.0000000    0    0    0 0.0000000
#>  [2,]    0 1.0000000    0 0.0000000    0    0    0 0.0000000
#>  [3,]    0 0.0000000    1 0.0000000    0    0    0 0.0000000
#>  [4,]    0 0.0000000    0 1.0000000    0    0    0 0.0000000
#>  [5,]    0 0.0000000    0 0.0000000    1    0    0 0.0000000
#>  [6,]    0 0.0000000    0 0.0000000    0    1    0 0.0000000
#>  [7,]    0 0.0000000    0 0.0000000    0    0    1 0.0000000
#>  [8,]    0 0.0000000    0 0.0000000    0    0    0 1.0000000
#>  [9,]    0 0.5773503    0 0.5773503    0    0    0 0.5773503
```

The squared 2-Wasserstein distances between the projections onto each
row of `Theta` can now be computed as follows:

``` r

all_dists <- compute_all_distances(distributions, 
                                   thetas = Theta, verbose = FALSE)
```

The object `all_dists` is a list with 9 elements (the number of
projection directions), each of which contains Wasserstein distances of
order $`p = 2`$:

``` r

# Along fourth canonical basis vector
all_dists[[4]]
#>          [,1]     [,2]     [,3]      [,4]     [,5]      [,6]
#> [1,] 0.000000 2.952689 2.083046 2.2764196 6.652555 1.8963125
#> [2,] 2.952689 0.000000 1.577975 2.0129035 3.825847 1.4682641
#> [3,] 2.083046 1.577975 0.000000 2.5174294 5.248374 1.8304772
#> [4,] 2.276420 2.012904 2.517429 0.0000000 4.915259 0.9330631
#> [5,] 6.652555 3.825847 5.248374 4.9152593 0.000000 4.8843543
#> [6,] 1.896313 1.468264 1.830477 0.9330631 4.884354 0.0000000

# Along theta_9
all_dists[[9]]
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]
#> [1,] 0.000000 1.700711 1.327930 1.578773 1.101304 1.426572
#> [2,] 1.700711 0.000000 1.354216 2.673711 2.581817 1.449346
#> [3,] 1.327930 1.354216 0.000000 2.793255 1.988653 2.106673
#> [4,] 1.578773 2.673711 2.793255 0.000000 1.770249 1.518653
#> [5,] 1.101304 2.581817 1.988653 1.770249 0.000000 2.036168
#> [6,] 1.426572 1.449346 2.106673 1.518653 2.036168 0.000000
```

## Sliced Wasserstein distances

To estimate sliced Wasserstein distances between $`d`$-variate empirical
probability distributions, we generate independent
$`\theta_1, \dots, \theta_L`$ uniformly at random from the unit sphere
in $`\mathbb{R}^d`$. The function
[`generate_directions()`](https://janhove.github.io/slicer/reference/generate_directions.md)
takes care of this:

``` r

Theta <- generate_directions(L = 50, d = 8)
```

We again use
[`compute_all_distances()`](https://janhove.github.io/slicer/reference/compute_all_distances.md)
but set the `average` parameter to `TRUE`. The function now averages the
$`L`$ Wasserstein distances computed for each pair of distributions like
so:

``` math
\widehat{\mathbf{SW}}_p(P_i, P_j) = \left(\frac{1}{L}\sum_{\ell = 1}^L \mathbf{W}^p_p({\theta_{\ell}}_{\#}^{\star} P_i, {\theta_{\ell}}_{\#}^{\star} P_j)\right)^{1/p}.
```
By default, squared sliced Wasserstein distances of order $`p = 2`$ are
output:

``` r

sw_dists <- compute_all_distances(distributions, 
                                  thetas = Theta, 
                                  average = TRUE,
                                  verbose = FALSE)
sw_dists
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]
#> [1,] 0.000000 2.313574 3.040518 3.314623 3.720747 2.332420
#> [2,] 2.313574 0.000000 2.948313 2.936219 2.809954 2.387548
#> [3,] 3.040518 2.948313 0.000000 2.496130 3.360621 2.157694
#> [4,] 3.314623 2.936219 2.496130 0.000000 2.951600 2.341854
#> [5,] 3.720747 2.809954 3.360621 2.951600 0.000000 3.200044
#> [6,] 2.332420 2.387548 2.157694 2.341854 3.200044 0.000000
```

Of course, sliced Wasserstein distances of other orders can be computed.
This outputs the sliced Wasserstein distances of order $`p = 1`$:

``` r

sw_dists_1 <- compute_all_distances(distributions, 
                                    thetas = Theta, p = 1, 
                                    average = TRUE, verbose = FALSE)
sw_dists_1
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]
#> [1,] 0.000000 1.880820 2.467932 2.604680 3.054911 1.972036
#> [2,] 1.880820 0.000000 2.433770 2.368508 2.176191 1.993633
#> [3,] 2.467932 2.433770 0.000000 1.929907 2.670532 1.713286
#> [4,] 2.604680 2.368508 1.929907 0.000000 2.389608 1.841168
#> [5,] 3.054911 2.176191 2.670532 2.389608 0.000000 2.671466
#> [6,] 1.972036 1.993633 1.713286 1.841168 2.671466 0.000000
```

The function
[`sliced_wasserstein()`](https://janhove.github.io/slicer/reference/sliced_wasserstein.md)
is a convenient wrapper around
[`compute_all_distances()`](https://janhove.github.io/slicer/reference/compute_all_distances.md):

``` r

sliced_wasserstein(distributions, p = 1, verbose = FALSE)
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]
#> [1,] 0.000000 1.798971 2.295812 2.347730 2.854404 1.802319
#> [2,] 1.798971 0.000000 2.277688 2.161953 2.256553 1.729196
#> [3,] 2.295812 2.277688 0.000000 1.910960 2.928078 1.841535
#> [4,] 2.347730 2.161953 1.910960 0.000000 2.366832 1.774386
#> [5,] 2.854404 2.256553 2.928078 2.366832 0.000000 2.490842
#> [6,] 1.802319 1.729196 1.841535 1.774386 2.490842 0.000000
```

The results don’t match those in `sw_dists_1` exactly because
[`sliced_wasserstein()`](https://janhove.github.io/slicer/reference/sliced_wasserstein.md)
generates a new set of $`\theta_1, \dots, \theta_L`$ projection vectors.
By increasing `L`, the Monte Carlo error (due to the randomness in these
projection vectors) can be reduced:

``` r

sliced_wasserstein(distributions, p = 1, verbose = FALSE, L = 2000)
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]
#> [1,] 0.000000 1.923555 2.545547 2.657816 3.272265 1.880376
#> [2,] 1.923555 0.000000 2.714307 2.427760 2.472354 1.905772
#> [3,] 2.545547 2.714307 0.000000 1.845576 2.857278 1.850214
#> [4,] 2.657816 2.427760 1.845576 0.000000 2.319275 1.843193
#> [5,] 3.272265 2.472354 2.857278 2.319275 0.000000 2.611422
#> [6,] 1.880376 1.905772 1.850214 1.843193 2.611422 0.000000
sliced_wasserstein(distributions, p = 1, verbose = FALSE, L = 2000)
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]
#> [1,] 0.000000 1.919916 2.517934 2.595159 3.173325 1.811032
#> [2,] 1.919916 0.000000 2.768089 2.385139 2.382914 1.921390
#> [3,] 2.517934 2.768089 0.000000 1.836174 2.851059 1.880159
#> [4,] 2.595159 2.385139 1.836174 0.000000 2.297967 1.839276
#> [5,] 3.173325 2.382914 2.851059 2.297967 0.000000 2.583492
#> [6,] 1.811032 1.921390 1.880159 1.839276 2.583492 0.000000
```

## Sliced Wasserstein distances between affinely transformed distributions

Sliced Wasserstein distances are scale-sensitive: if you know the sliced
Wasserstein distances between distributions of heights and weights
expressed in feet and pounds, there’s no way to convert these to sliced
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
whitening method itself doesn’t matter; when `"whiten"` is specified,
`"Cholesky"` whitening is used.

``` r

sw_scaled <- sliced_wasserstein(distributions, p = 2, trafo = "scale", verbose = FALSE)
sw_whiten <- sliced_wasserstein(distributions, p = 2, trafo = "whiten", verbose = FALSE)
```

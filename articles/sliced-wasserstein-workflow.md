# (Sliced) Wasserstein kernels and Gaussian process regression

## Goal

This vignette illustrates how you can use the `slicer` package in order
to construct kernels based on (sliced) Wasserstein distances and use
these in a Gaussian process regression model.

## Toy example

In our toy example, we’re ging to generate empirical distributions from
bivariate Gaussian mixtures with four isotropic components laid out
symmetrically around the origin. These distributions differ from one
another in that they are rotated counterclockwise by an angle
$`\omega \in [0, \pi/2)`$. The goal of the analysis is to retrieve the
specific angles by which the distributions were rotated.

## Functions

Let’s load `slicer`.

``` r

library(slicer)
```

To generate the input distributions, we define `generate_data()`:

``` r

generate_data <- function(n = 200, a = 5, angle = 0, Sigma = diag(1, 2)) {
  mus <- cbind(c(a, 0), c(0, a), c(-a, 0), c(0, -a))
  R <- rbind(
    c(cos(angle), -sin(angle)),
    c(sin(angle), cos(angle))
  )
  cluster <- sample(1:4, size = n, replace = TRUE)
  d <- matrix(0, nrow = n, ncol = 2)
  for (i in 1:4) {
    d[which(cluster == i), ] <- MASS::mvrnorm(
      sum(cluster == i), mu = mus[, i], Sigma = Sigma
    )
  }
  d %*% t(R)
}
```

The plots below show two empirical distributions, once using a rotation
angle of $`\omega = \pi/16`$ and once using one of $`\omega = 3\pi/8`$.

``` r

set.seed(20261127)

op <- par(no.readonly = TRUE, bty = "n")
par(mfrow = c(1, 2))
generate_data(angle = pi/16) |> 
  plot(xlab = "first dimension", ylab = "second dimension", asp = 1)
generate_data(angle = 3*pi/8) |> 
  plot(xlab = "first dimension", ylab = "second dimension", asp = 1)
```

![](sliced-wasserstein-workflow_files/figure-html/unnamed-chunk-3-1.png)

``` r

par(op)
```

## Data generation

We generate 60 matrices (40 for training, 20 for testing) containing
empirical distributions with the rotation angles sampled uniformly from
$`[0, \pi/4)`$. Each empirical distribution is based on 200 data points.

``` r

sample_size <- 200
N_train <- 40
N_test  <- 20
angle_range <- c(0, pi/4)

angles <- runif(N_train + N_test, angle_range[1], angle_range[2])

distributions <- vector("list", N_train + N_test)
for (i in seq_len(N_train + N_test)) {
  distributions[[i]] <- generate_data(angle = angles[i])
}
```

## Distances

As explained in the vignette
[`vignette("wasserstein-computations")`](https://janhove.github.io/slicer/articles/wasserstein-computations.md),
we can use the function
[`sliced_wasserstein()`](https://janhove.github.io/slicer/reference/sliced_wasserstein.md)
to estimate pairwise sliced Wasserstein distances between all elements
of a list of empirical distributions represented as matrices. By
default, sliced Wasserstein distances of order $`p = 2`$ are estimated:

``` r

sw2_dist <- sliced_wasserstein(distributions, verbose = FALSE)
```

We can also compute (normal) Wasserstein distances between the
corresponding marginal distributions of these distributions, here again
of order $`p = 2`$. To this end, we use
[`compute_all_distances()`](https://janhove.github.io/slicer/reference/compute_all_distances.md)
and use the identity matrix as the matrix with projection directions
(`thetas`):

``` r

margin_ws2_dist <- compute_all_distances(distributions, thetas = diag(1, 2),
                                         verbose = FALSE)
```

## Gaussian process models with tuned hyperparameters

### Gaussian RBF kernels

The function
[`fit_gpr()`](https://janhove.github.io/slicer/reference/fit_gpr.md)
takes a single matrix with pairwise distances and uses it as input to a
Gaussian process regression model with (by default) a Gaussian RBF
(squared exponential) kernel:
``` math
k_{\textrm{RBF}}(x, x') = s^2\exp\left(-\frac{d^2(x, x')}{2t^2}\right)
```
, where $`s^2 > 0`$ is a scaling factor, $`t > 0`$ is the length-scale,
and $`d(x, x')`$ is the distance between the inputs $`x`$ and $`x'`$.

The model’s and the kernel’s hyperparameters are tuned using the
training data by minimising the negative marginal log-likelihood.

We first fit a model using the sliced Wasserstein distances of order
$`p = 2`$.

``` r

sw2_fit <- fit_gpr(sw2_dist,
  training_idx = seq_len(N_train),
  test_idx = N_train + seq_len(N_test),
  y_train = angles[seq_len(N_train)],
  y_test = angles[N_train + seq_len(N_test)],
  verbose = FALSE)
```

The output includes predictions for the test data, the covariance for
the predictions (if the true test outcomes were provided), and the
estimated hyperparameters.

``` r

str(sw2_fit)
#> List of 9
#>  $ kernels         : chr "rbf"
#>  $ params          : logi NA
#>  $ test_predictions: num [1:20] 0.724 0.261 0.148 0.529 0.554 ...
#>  $ test_variance   : num [1:20, 1:20] 1.60e-03 -1.47e-04 9.87e-05 4.03e-04 -1.71e-04 ...
#>  $ RMSE            : num 0.0317
#>  $ length_scale    : num 2.69
#>  $ scaling_factor  : num 0.193
#>  $ noise_variance  : num 7.8e-07
#>  $ nll             : num -61.6
plot(angles[N_train + seq_len(N_test)], sw2_fit$test_predictions,
     xlab = "true test outcomes", ylab = "predicted test outcomes", asp = 1)
abline(a = 0, b = 1, lty = "dotted")
```

![](sliced-wasserstein-workflow_files/figure-html/unnamed-chunk-8-1.png)

The function
[`fit_gpr()`](https://janhove.github.io/slicer/reference/fit_gpr.md) can
also be used when multiple matrices with distances are provided. Now,
estimated length-scale and (kernel) variance hyperparameters are
provided for the (by default) Gaussian RBF corresponding to each squared
distance matrix.

``` r

margin_ws2_fit <- fit_gpr(margin_ws2_dist,
  training_idx = seq_len(N_train),
  test_idx = N_train + seq_len(N_test),
  y_train = angles[seq_len(N_train)],
  y_test = angles[N_train + seq_len(N_test)],
  verbose = FALSE)
str(margin_ws2_fit)
#> List of 9
#>  $ kernels         : chr [1:2] "rbf" "rbf"
#>  $ params          : logi [1:2] NA NA
#>  $ test_predictions: num [1:20] 0.681 0.261 0.123 0.56 0.569 ...
#>  $ test_variance   : num [1:20, 1:20] 1.39e-03 -1.94e-04 2.42e-05 4.80e-04 -6.60e-05 ...
#>  $ RMSE            : num 0.0413
#>  $ length_scale    : num [1:2] 4.77 5.36
#>  $ scaling_factor  : num [1:2] 0.218 0.219
#>  $ noise_variance  : num 0.000513
#>  $ nll             : num -64.7
plot(angles[N_train + seq_len(N_test)], margin_ws2_fit$test_predictions,
     xlab = "true test outcomes", ylab = "predicted test outcomes", asp = 1)
abline(a = 0, b = 1, lty = "dotted")
```

![](sliced-wasserstein-workflow_files/figure-html/unnamed-chunk-9-1.png)

We can combine the marginal and sliced Wasserstein distances into a list
with three distance matrices, too:

``` r

total_fit <- fit_gpr(list(sw2_dist, margin_ws2_dist[[1]], margin_ws2_dist[[2]]),
  training_idx = seq_len(N_train),
  test_idx = N_train + seq_len(N_test),
  y_train = angles[seq_len(N_train)],
  y_test = angles[N_train + seq_len(N_test)],
  verbose = FALSE)
str(total_fit)
#> List of 9
#>  $ kernels         : chr [1:3] "rbf" "rbf" "rbf"
#>  $ params          : logi [1:3] NA NA NA
#>  $ test_predictions: num [1:20] 0.683 0.257 0.129 0.551 0.548 ...
#>  $ test_variance   : num [1:20, 1:20] 1.69e-03 -2.00e-04 3.87e-05 4.28e-04 -1.11e-04 ...
#>  $ RMSE            : num 0.0388
#>  $ length_scale    : num [1:3] 0.37 4.43 4.95
#>  $ scaling_factor  : num [1:3] 0.000592 0.182378 0.185987
#>  $ noise_variance  : num 0.000182
#>  $ nll             : num -65.1
plot(angles[N_train + seq_len(N_test)], total_fit$test_predictions,
     xlab = "true test outcomes", ylab = "predicted test outcomes", asp = 1)
abline(a = 0, b = 1, lty = "dotted")
```

![](sliced-wasserstein-workflow_files/figure-html/unnamed-chunk-10-1.png)

Parallel processing can be enabled using the `cores` parameter:

``` r

total_fit <- fit_gpr(list(sw2_dist, margin_ws2_dist[[1]], margin_ws2_dist[[2]]),
  training_idx = seq_len(N_train),
  test_idx = N_train + seq_len(N_test),
  y_train = angles[seq_len(N_train)],
  y_test = angles[N_train + seq_len(N_test)],
  runs = 10L, cores = 2L,
  verbose = FALSE)
str(total_fit)
#> List of 9
#>  $ kernels         : chr [1:3] "rbf" "rbf" "rbf"
#>  $ params          : logi [1:3] NA NA NA
#>  $ test_predictions: num [1:20] 0.683 0.257 0.129 0.551 0.548 ...
#>  $ test_variance   : num [1:20, 1:20] 1.69e-03 -2.00e-04 3.87e-05 4.28e-04 -1.11e-04 ...
#>  $ RMSE            : num 0.0388
#>  $ length_scale    : num [1:3] 0.37 4.43 4.96
#>  $ scaling_factor  : num [1:3] 0.000591 0.182983 0.186394
#>  $ noise_variance  : num 0.000182
#>  $ nll             : num -65.1
```

### Other kernels

Instead of the Gaussian RBF kernel, Matérn kernels with smoothness
parameter $`\nu > 0`$ and power exponential kernels with an exponent
$`\kappa \in (0, 2]`$ can be used. We can use a different kernel for
each distance matrix; the total kernel used is then a conical
combination of these kernels.

For instance, the following fit uses the Matérn kernel with
$`\nu = 2.3`$ for the sliced Wasserstein distances, the Matérn kernel
with $`\nu = 0.5`$ for the Wasserstein distances along the first axis,
and the power exponential kernel with $`\kappa = 0.8`$ for the
Wasserstein distances along the second axis.

``` r

total_fit_mixed <- fit_gpr(list(sw2_dist, margin_ws2_dist[[1]], margin_ws2_dist[[2]]),
  training_idx = seq_len(N_train),
  test_idx = N_train + seq_len(N_test),
  y_train = angles[seq_len(N_train)],
  y_test = angles[N_train + seq_len(N_test)],
  kernels = c("matern", "matern", "powexp"),
  params = c(2.3, 0.5, 0.8),
  verbose = FALSE)
str(total_fit_mixed)
#> List of 9
#>  $ kernels         : chr [1:3] "matern" "matern" "powexp"
#>  $ params          : num [1:3] 2.3 0.5 0.8
#>  $ test_predictions: num [1:20] 0.724 0.26 0.148 0.53 0.553 ...
#>  $ test_variance   : num [1:20, 1:20] 1.61e-03 -1.48e-04 9.72e-05 4.07e-04 -1.73e-04 ...
#>  $ RMSE            : num 0.0313
#>  $ length_scale    : num [1:3] 5.39 5.30e+05 8.54e+04
#>  $ scaling_factor  : num [1:3] 4.37e-01 4.95e-06 8.79e-05
#>  $ noise_variance  : num 5.13e-09
#>  $ nll             : num -61.1
```

## Scoring rule

Finally, a GPR’s **negative log predictive density** (NLPD) for some
test data can be obtained like so:

``` r

nlpd_gpr(total_fit_mixed, angles[N_train + seq_len(N_test)])
#> [1] -2.085333
#> attr(,"jitter_used")
#> [1] 0
```

## On Wasserstein distances of different orders

Marginal Wasserstein distances of order $`p = 2`$ as well as sliced
Wasserstein distances of order $`p = 2`$ are suitable for kernel
construction. (The technical reason is that they are Hilbertian
distances.) This is not true, or not known to be true, for any order
$`p \neq 2`$.

However, the *square root* of the marginal and sliced Wasserstein
distances of order $`p = 1`$ is also a suitable distance. We may compute
the sliced Wasserstein distance of order $`p = 1`$ as follows:

``` r

sw1_dist <- sliced_wasserstein(distributions, verbose = FALSE, p = 1)
```

The matrix `sw1_dist` contains the pairwise $`\mathbf{SW}_1`$ distances,
not the $`\sqrt{\mathbf{SW}_1}`$ distances. The way to make this clear
to the model is to set the `squared` flag to `TRUE`:

``` r

sw1_fit <- fit_gpr(sw1_dist,
  training_idx = seq_len(N_train),
  test_idx = N_train + seq_len(N_test),
  y_train = angles[seq_len(N_train)],
  y_test = angles[N_train + seq_len(N_test)],
  squared = TRUE,
  verbose = FALSE)
str(sw1_fit)
#> List of 9
#>  $ kernels         : chr "rbf"
#>  $ params          : logi NA
#>  $ test_predictions: num [1:20] 0.697 0.251 0.137 0.522 0.56 ...
#>  $ test_variance   : num [1:20, 1:20] 3.89e-03 -1.15e-04 -5.55e-06 2.74e-04 -1.87e-04 ...
#>  $ RMSE            : num 0.0288
#>  $ length_scale    : num 4.28
#>  $ scaling_factor  : num 0.431
#>  $ noise_variance  : num 1.64e-05
#>  $ nll             : num -50.2
```

Alternatively, use `sqrt(sw1_dist)` and set `squared = FALSE` (default).

As you can verify, failing to take into account that we need the square
roots of the $`\mathbf{SW}_1`$ distances will cause problems with the
model fit.

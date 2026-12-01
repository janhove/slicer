# Gaussian Process Fitting With Tuned Hyperparameters

Fits a Gaussian process regression model on the basis of pairwise
distances. Gaussian radial basis function, power exponential, and Matérn
covariance functions are available for kernel construction. Model
parameters (length-scale, kernel variance, noise variance) are tuned by
minimising the model's negative marginal log-likelihood on the training
data.

## Usage

``` r
fit_gpr(
  D,
  training_idx,
  test_idx,
  y_train,
  y_test = NULL,
  centre = TRUE,
  use_gradient = TRUE,
  kernels = "rbf",
  params = NA,
  squared = FALSE,
  runs = 10L,
  cores = 1L,
  verbose = TRUE,
  maxit = 500
)
```

## Arguments

- D:

  A matrix, or a list of matrices, containing pairwise distances between
  all objects.

- training_idx:

  A vector with the row (and column) numbers corresponding to the
  training entries in `D`.

- test_idx:

  A vector with the row (and column) numbers corresponding to the test
  entries in `D`.

- y_train:

  A vector with the training outcomes.

- y_test:

  Optionally, a vector with the test outcomes.

- centre:

  If `TRUE`, the training outcomes are centred around their mean before
  fitting the model. The mean is then added back to the predictions at
  the end.

- use_gradient:

  If `TRUE`, closed-form expressions for the RBF's gradient are used.
  Else, the optimiser uses the finite-differences method. Ignored when
  non-RBF kernels are used.

- kernels:

  A vector with kernels (`"rbf", "powexp", "matern"`).

- params:

  Kernel parameters (smoothness for Matern; exponent for power
  exponential; ignored for RBF).

- squared:

  Set to `TRUE` if the distances in `D` are squared. Defaults to
  `FALSE`.

- runs:

  Number of independent attempts to find a minimum when optimising the
  hyperparameters.

- cores:

  Number of cores used for parallel processing.

- verbose:

  If `TRUE`, progress is shown on the console. Only works if
  `cores == 1L`.

- maxit:

  Maximum number of iterations per optimisation run.

## Value

A list containing the predictions for the test objects as well as their
variance, the root mean squared error (if the true test outcomes are
provided), and the three tuned hyperparameter values.

## Examples

``` r
# Single kernel
N1 <- 40
N2 <- 10
x_train <- seq(-pi, pi, length.out = N1)
x_test  <- runif(N2, -pi, pi)
y_train <- x_train * plogis(x_train) * cos(x_train) + rnorm(N1, sd = 0.5)
y_test <- x_test * plogis(x_test) * cos(x_test)
D <- outer(c(x_train, x_test), c(x_train, x_test), "-") |> abs()
fit <- fit_gpr(D, seq_len(N1), N1 + seq_len(N2), y_train, y_test, runs = 5L)
#> Hyperparameter search 1 of 5.
#> Optimum set at 60.2101.
#> Hyperparameter search 2 of 5.
#> Current optimum improved from 60.2101 to 37.1895.
#> Hyperparameter search 3 of 5.
#> Hyperparameter search 4 of 5.
#> Hyperparameter search 5 of 5.
curve(x * plogis(x) * cos(x), -pi, pi,
  ylim = range(
    c(y_train, fit$test_predictions + 2 * sqrt(diag(fit$test_variance)),
               fit$test_predictions - 2 * sqrt(diag(fit$test_variance)))
   )
 )
points(x_train, y_train, pch = 1)
points(x_test, fit$test_predictions, pch = 16)
segments(x0 = x_test,
  y0 = fit$test_predictions - 2 * sqrt(diag(fit$test_variance)),
  y1 = fit$test_predictions + 2 * sqrt(diag(fit$test_variance)))

fit
#> $kernels
#> [1] "rbf"
#> 
#> $params
#> [1] NA
#> 
#> $test_predictions
#>  [1] -2.95394638  0.24553465  0.48853794 -3.15966948  0.24072829  0.27183577
#>  [7]  0.05792163 -0.19404832 -0.52155671 -1.96499082
#> 
#> $test_variance
#>                [,1]          [,2]          [,3]          [,4]          [,5]
#>  [1,]  4.396645e-02 -0.0001086874 -0.0003241665  4.945867e-02  1.277026e-04
#>  [2,] -1.086874e-04  0.0327235244 -0.0006095737 -1.773160e-04  2.376324e-02
#>  [3,] -3.241665e-04 -0.0006095737  0.0300374629  1.875421e-03  8.937130e-04
#>  [4,]  4.945867e-02 -0.0001773160  0.0018754213  6.172812e-02 -4.287171e-05
#>  [5,]  1.277026e-04  0.0237632372  0.0008937130 -4.287171e-05  3.144090e-02
#>  [6,] -4.025979e-05  0.0312093203 -0.0001535976 -1.693440e-04  2.875369e-02
#>  [7,] -9.992107e-05  0.0253002028 -0.0006408163 -5.130709e-05  7.689965e-03
#>  [8,]  1.527643e-03  0.0017440729  0.0144127982  8.498434e-04  1.157948e-03
#>  [9,] -1.899323e-04  0.0008801638 -0.0013858016 -9.220462e-04 -3.224032e-03
#> [10,]  2.226029e-02  0.0002263673 -0.0051741587  1.494979e-02  3.131097e-04
#>                [,6]          [,7]         [,8]          [,9]         [,10]
#>  [1,] -4.025979e-05 -9.992107e-05 0.0015276431 -0.0001899323  2.226029e-02
#>  [2,]  3.120932e-02  2.530020e-02 0.0017440729  0.0008801638  2.263673e-04
#>  [3,] -1.535976e-04 -6.408163e-04 0.0144127982 -0.0013858016 -5.174159e-03
#>  [4,] -1.693440e-04 -5.130709e-05 0.0008498434 -0.0009220462  1.494979e-02
#>  [5,]  2.875369e-02  7.689965e-03 0.0011579475 -0.0032240316  3.131097e-04
#>  [6,]  3.257594e-02  1.832363e-02 0.0019614333 -0.0005389685  3.227391e-04
#>  [7,]  1.832363e-02  3.640594e-02 0.0002029056  0.0017373411 -4.929225e-05
#>  [8,]  1.961433e-03  2.029056e-04 0.0298893038  0.0200222471  6.600078e-04
#>  [9,] -5.389685e-04  1.737341e-03 0.0200222471  0.0298942941  1.817705e-03
#> [10,]  3.227391e-04 -4.929225e-05 0.0006600078  0.0018177053  3.270888e-02
#> 
#> $RMSE
#> [1] 0.2331714
#> 
#> $length_scale
#> [1] 1.12309
#> 
#> $scaling_factor
#> [1] 2.215961
#> 
#> $noise_variance
#> [1] 0.2053036
#> 
#> $nll
#> [1] 37.18952
#> 
fit$RMSE
#> [1] 0.2331714

# Multiple kernels
N1 <- 25
N2 <- 10
x_train1 <- runif(N1, -pi, pi)
x_train2 <- runif(N1, 0, 1)
x_test1  <- runif(N2, -pi, pi)
x_test2  <- runif(N2, 0, 1)
y_train <- dnorm(x_train2) + plogis(x_train1) * cos(x_train1)
y_test <- dnorm(x_test2) + plogis(x_test1) * cos(x_test1)
D1 <- outer(c(x_train1, x_test1), c(x_train1, x_test1), "-") |> abs()
D2 <- outer(c(x_train2, x_test2), c(x_train2, x_test2), "-") |> abs()

# Single core
fit <- fit_gpr(list(D1, D2), seq_len(N1), N1 + seq_len(N2),
  y_train, y_test, runs = 5L)
#> Hyperparameter search 1 of 5.
#> Optimum set at 14.5824.
#> Hyperparameter search 2 of 5.
#> Current optimum improved from 14.5824 to -164.7926.
#> Hyperparameter search 3 of 5.
#> Hyperparameter search 4 of 5.
#> Current optimum improved from -164.7926 to -165.1224.
#> Hyperparameter search 5 of 5.
plot(y_test, fit$test_predictions)
abline(a = 0, b = 1, lty = 1)
segments(x0 = y_test,
  y0 = fit$test_predictions - 2 * sqrt(diag(fit$test_variance)),
  y1 = fit$test_predictions + 2 * sqrt(diag(fit$test_variance)), lty = 2)
#> Warning: NaNs produced
#> Warning: NaNs produced

fit
#> $kernels
#> [1] "rbf" "rbf"
#> 
#> $params
#> [1] NA NA
#> 
#> $test_predictions
#>  [1] 0.326696287 0.281950478 0.570619364 0.286853072 0.337780510 0.301271892
#>  [7] 0.743408040 0.384939375 0.002382051 0.463439954
#> 
#> $test_variance
#>                [,1]          [,2]          [,3]          [,4]          [,5]
#>  [1,]  1.665335e-16  3.608225e-16 -2.775558e-17 -2.775558e-17  1.659783e-14
#>  [2,]  3.608225e-16  9.936496e-15  4.163336e-16 -6.661338e-16  4.151679e-13
#>  [3,] -2.775558e-17  4.163336e-16  5.551115e-17 -2.775558e-17  3.801126e-14
#>  [4,] -2.775558e-17 -6.661338e-16 -2.775558e-17  0.000000e+00 -2.930989e-14
#>  [5,]  1.659783e-14  4.151679e-13  3.801126e-14 -2.930989e-14  1.845291e-11
#>  [6,]  0.000000e+00  4.996004e-16  1.942890e-16 -2.220446e-16  5.911938e-15
#>  [7,]  0.000000e+00  4.364564e-15  3.608225e-16 -9.714451e-17  2.150224e-13
#>  [8,]  1.526557e-16  1.110223e-15  1.249001e-16 -6.036838e-16  6.839321e-14
#>  [9,] -6.245005e-17  5.342948e-16  4.163336e-17  2.081668e-16  1.207368e-15
#> [10,]  5.551115e-17 -1.110223e-16  1.387779e-16 -1.942890e-16 -6.827872e-15
#>                [,6]          [,7]          [,8]          [,9]         [,10]
#>  [1,]  0.000000e+00  0.000000e+00  1.526557e-16 -6.245005e-17  5.551115e-17
#>  [2,]  4.996004e-16  4.364564e-15  1.110223e-15  5.342948e-16 -1.110223e-16
#>  [3,]  1.942890e-16  3.608225e-16  1.249001e-16  4.163336e-17  1.387779e-16
#>  [4,] -2.220446e-16 -9.714451e-17 -6.036838e-16  2.081668e-16 -1.942890e-16
#>  [5,]  5.911938e-15  2.150224e-13  6.839321e-14  1.207368e-15 -6.827872e-15
#>  [6,] -2.220446e-16 -9.853229e-16  4.579670e-16 -6.314393e-16  8.326673e-17
#>  [7,] -9.853229e-16  1.365574e-14  1.776357e-15  3.885781e-16 -5.134781e-16
#>  [8,]  4.579670e-16  1.776357e-15  1.887379e-15 -9.159340e-16  3.747003e-16
#>  [9,] -6.314393e-16  3.885781e-16 -9.159340e-16  8.881784e-16 -3.816392e-16
#> [10,]  8.326673e-17 -5.134781e-16  3.747003e-16 -3.816392e-16  1.110223e-16
#> 
#> $RMSE
#> [1] 2.120211e-07
#> 
#> $length_scale
#> [1] 1.454058 1.358905
#> 
#> $scaling_factor
#> [1] 0.22836506 0.02695844
#> 
#> $noise_variance
#> [1] 7.759282e-17
#> 
#> $nll
#> [1] -165.1224
#> 

# Multiple cores
fit <- fit_gpr(list(D1, D2), seq_len(N1), N1 + seq_len(N2),
 y_train, y_test, runs = 6L, cores = 2L)
fit
#> $kernels
#> [1] "rbf" "rbf"
#> 
#> $params
#> [1] NA NA
#> 
#> $test_predictions
#>  [1] 0.326696311 0.281950496 0.570619401 0.286853098 0.337781101 0.301271901
#>  [7] 0.743408068 0.384939376 0.002382048 0.463439967
#> 
#> $test_variance
#>                [,1]          [,2]          [,3]          [,4]          [,5]
#>  [1,]  1.387779e-16  1.942890e-16  5.551115e-17 -1.665335e-16  1.365574e-14
#>  [2,]  1.942890e-16  9.658940e-15  8.326673e-17 -4.440892e-16  4.189427e-13
#>  [3,]  5.551115e-17  8.326673e-17  1.665335e-16  2.775558e-17  7.008283e-15
#>  [4,] -1.665335e-16 -4.440892e-16  2.775558e-17  5.551115e-17 -1.196265e-14
#>  [5,]  1.365574e-14  4.189427e-13  7.008283e-15 -1.196265e-14  1.970626e-11
#>  [6,]  1.665335e-16  4.718448e-16  2.775558e-17 -2.220446e-16  3.960721e-14
#>  [7,] -5.551115e-16  9.298118e-16  1.026956e-15  1.693090e-15  4.562323e-14
#>  [8,]  2.220446e-16  1.387779e-16  4.440892e-16  4.371503e-16 -3.427814e-15
#>  [9,] -1.595946e-16  1.137979e-15 -2.359224e-16 -6.938894e-18  3.254341e-14
#> [10,]  1.665335e-16  4.996004e-16 -5.551115e-17 -2.775558e-16  2.731149e-14
#>                [,6]          [,7]          [,8]          [,9]         [,10]
#>  [1,]  1.665335e-16 -5.551115e-16  2.220446e-16 -1.595946e-16  1.665335e-16
#>  [2,]  4.718448e-16  9.298118e-16  1.387779e-16  1.137979e-15  4.996004e-16
#>  [3,]  2.775558e-17  1.026956e-15  4.440892e-16 -2.359224e-16 -5.551115e-17
#>  [4,] -2.220446e-16  1.693090e-15  4.371503e-16 -6.938894e-18 -2.775558e-16
#>  [5,]  3.960721e-14  4.562323e-14 -3.427814e-15  3.254341e-14  2.731149e-14
#>  [6,]  4.440892e-16 -1.540434e-15 -1.873501e-16 -6.938894e-17  3.885781e-16
#>  [7,] -1.540434e-15  1.987299e-14  3.469447e-15 -4.440892e-16 -2.206568e-15
#>  [8,] -1.873501e-16  3.469447e-15  1.110223e-15 -1.082467e-15 -1.249001e-16
#>  [9,] -6.938894e-17 -4.440892e-16 -1.082467e-15  1.304512e-15 -9.714451e-17
#> [10,]  3.885781e-16 -2.206568e-15 -1.249001e-16 -9.714451e-17  3.608225e-16
#> 
#> $RMSE
#> [1] 3.815333e-07
#> 
#> $length_scale
#> [1] 1.442632 1.398385
#> 
#> $scaling_factor
#> [1] 0.20230814 0.03691743
#> 
#> $noise_variance
#> [1] 6.55007e-17
#> 
#> $nll
#> [1] -165.4551
#> 
```

# Gaussian Process Fitting to Test Data with Tuned Hyperparameters

This function generates predictions using a Gaussian process model with
one or several Gaussian RBF kernels. The hyperparameters are tuned using
the training data by minimising the model's negative marginal
log-likelihood.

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
# Multiple kernels
N1 <- 25
N2 <- 10
x_train1 <- runif(N1, -pi, pi)
x_train2 <- runif(N1, 0, 1)
x_test1  <- runif(N2, -pi, pi)
x_test2  <- runif(N2, 0, 1)
y_train <- x_train2 * plogis(x_train1) * cos(x_train1)
y_test <- x_test2 * plogis(x_test1) * cos(x_test1)
D1 <- outer(c(x_train1, x_test1), c(x_train1, x_test1), "-") |> abs()
D2 <- outer(c(x_train2, x_test2), c(x_train2, x_test2), "-") |> abs()

# Single core
fit <- fit_gpr(list(D1, D2), seq_len(N1), N1 + seq_len(N2),
  y_train, y_test, runs = 5L)
#> Hyperparameter search 1 of 5.
#> Optimum set at -6.7314.
#> Hyperparameter search 2 of 5.
#> Hyperparameter search 3 of 5.
#> Hyperparameter search 4 of 5.
#> Current optimum improved from -6.7314 to -6.7314.
#> Hyperparameter search 5 of 5.
#> Current optimum improved from -6.7314 to -9.017.
plot(y_test, fit$test_predictions)
abline(a = 0, b = 1, lty = 1)
segments(x0 = y_test,
  y0 = fit$test_predictions - 2 * sqrt(diag(fit$test_variance)),
  y1 = fit$test_predictions + 2 * sqrt(diag(fit$test_variance)), lty = 2)

fit
#> $kernels
#> [1] "rbf" "rbf"
#> 
#> $params
#> [1] NA NA
#> 
#> $test_predictions
#>  [1]  0.103830794 -0.132076894 -0.003158281  0.001231893  0.005440031
#>  [6]  0.006426044 -0.231259373 -0.120341869 -0.010865328 -0.041989315
#> 
#> $test_variance
#>                [,1]          [,2]          [,3]          [,4]          [,5]
#>  [1,]  7.163248e-03 -3.070661e-04  1.830971e-03  0.0017314539  1.789712e-03
#>  [2,] -3.070661e-04  6.803654e-03  1.940791e-04 -0.0002627405 -1.832221e-03
#>  [3,]  1.830971e-03  1.940791e-04  4.648522e-03  0.0016053607  2.603677e-03
#>  [4,]  1.731454e-03 -2.627405e-04  1.605361e-03  0.0090118667 -1.650292e-04
#>  [5,]  1.789712e-03 -1.832221e-03  2.603677e-03 -0.0001650292  6.179616e-03
#>  [6,]  8.600023e-05  9.692872e-04  2.482438e-04  0.0002121835 -7.401895e-05
#>  [7,]  2.717008e-07 -1.738051e-03  3.467539e-04  0.0008381861  3.669201e-03
#>  [8,] -3.097721e-04  6.669074e-03  1.271349e-04 -0.0003451667 -1.754104e-03
#>  [9,] -1.675128e-03 -9.418802e-06 -3.751075e-04  0.0011683158 -1.241100e-03
#> [10,] -9.619194e-04  2.091709e-03  9.068154e-05  0.0019654476 -1.922666e-03
#>                [,6]          [,7]          [,8]          [,9]         [,10]
#>  [1,]  8.600023e-05  2.717008e-07 -3.097721e-04 -1.675128e-03 -9.619194e-04
#>  [2,]  9.692872e-04 -1.738051e-03  6.669074e-03 -9.418802e-06  2.091709e-03
#>  [3,]  2.482438e-04  3.467539e-04  1.271349e-04 -3.751075e-04  9.068154e-05
#>  [4,]  2.121835e-04  8.381861e-04 -3.451667e-04  1.168316e-03  1.965448e-03
#>  [5,] -7.401895e-05  3.669201e-03 -1.754104e-03 -1.241100e-03 -1.922666e-03
#>  [6,]  5.682993e-03  1.776463e-03  1.051526e-03 -5.752644e-05  2.145327e-03
#>  [7,]  1.776463e-03  1.045690e-02 -1.445064e-03 -3.625266e-04  1.602205e-03
#>  [8,]  1.051526e-03 -1.445064e-03  6.667653e-03  2.304282e-06  2.170804e-03
#>  [9,] -5.752644e-05 -3.625266e-04  2.304282e-06  6.229976e-03  7.565511e-04
#> [10,]  2.145327e-03  1.602205e-03  2.170804e-03  7.565511e-04  1.021098e-02
#> 
#> $RMSE
#> [1] 0.1799551
#> 
#> $length_scale
#> [1] 1.24592089 0.05816673
#> 
#> $scaling_factor
#> [1] 0.03429483 0.01699099
#> 
#> $noise_variance
#> [1] 0.0100511
#> 
#> $nll
#> [1] -9.017049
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
#>  [1]  0.14581269 -0.13213996  0.03651058 -0.01417798  0.12054389 -0.08410437
#>  [7] -0.10441279 -0.12414877 -0.13922319 -0.14835727
#> 
#> $test_variance
#>                [,1]          [,2]          [,3]          [,4]          [,5]
#>  [1,]  3.601550e-03  1.126491e-05  0.0026668095  0.0021801940  0.0015817036
#>  [2,]  1.126491e-05  2.809438e-03 -0.0005949770  0.0001959675 -0.0005306658
#>  [3,]  2.666809e-03 -5.949770e-04  0.0033210507  0.0019998420  0.0021923365
#>  [4,]  2.180194e-03  1.959675e-04  0.0019998420  0.0027625946  0.0004119281
#>  [5,]  1.581704e-03 -5.306658e-04  0.0021923365  0.0004119281  0.0031036109
#>  [6,] -3.566067e-04  2.297777e-03 -0.0006749669 -0.0006875619 -0.0007063739
#>  [7,] -1.365516e-03  1.708555e-03  0.0001084236 -0.0005874027  0.0013498426
#>  [8,] -1.914001e-05  2.828679e-03 -0.0006035512  0.0001927867 -0.0004873604
#>  [9,] -6.028382e-04 -7.059145e-04  0.0014259297  0.0011240744  0.0009844555
#> [10,] -3.977803e-04  2.608274e-03 -0.0002549208  0.0002959781  0.0002243535
#>                [,6]          [,7]          [,8]          [,9]         [,10]
#>  [1,] -0.0003566067 -0.0013655156 -1.914001e-05 -0.0006028382 -0.0003977803
#>  [2,]  0.0022977767  0.0017085552  2.828679e-03 -0.0007059145  0.0026082741
#>  [3,] -0.0006749669  0.0001084236 -6.035512e-04  0.0014259297 -0.0002549208
#>  [4,] -0.0006875619 -0.0005874027  1.927867e-04  0.0011240744  0.0002959781
#>  [5,] -0.0007063739  0.0013498426 -4.873604e-04  0.0009844555  0.0002243535
#>  [6,]  0.0041531800  0.0012317086  2.259704e-03 -0.0006168251  0.0013301812
#>  [7,]  0.0012317086  0.0045573329  1.824699e-03  0.0019125355  0.0030103345
#>  [8,]  0.0022597042  0.0018246992  2.854666e-03 -0.0006772008  0.0026886700
#>  [9,] -0.0006168251  0.0019125355 -6.772008e-04  0.0046568303  0.0001277542
#> [10,]  0.0013301812  0.0030103345  2.688670e-03  0.0001277542  0.0033832625
#> 
#> $RMSE
#> [1] 0.1455051
#> 
#> $length_scale
#> [1] 1.7085837 0.5538312
#> 
#> $scaling_factor
#> [1] 0.05464436 0.02405432
#> 
#> $noise_variance
#> [1] 0.01605887
#> 
#> $nll
#> [1] -8.956527
#> 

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
#> Optimum set at 58.5666.
#> Hyperparameter search 2 of 5.
#> Current optimum improved from 58.5666 to 58.5666.
#> Hyperparameter search 3 of 5.
#> Current optimum improved from 58.5666 to 58.5666.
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
#>  [1] -0.2303337 -0.2303337 -0.2303337 -0.2303337 -0.2303337 -0.2303337
#>  [7] -0.2303337 -0.2303337 -0.2303337 -0.2303337
#> 
#> $test_variance
#>             [,1]       [,2]       [,3]       [,4]       [,5]       [,6]
#>  [1,] 0.02017865 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000
#>  [2,] 0.00000000 0.02017865 0.00000000 0.00000000 0.00000000 0.00000000
#>  [3,] 0.00000000 0.00000000 0.02017865 0.00000000 0.00000000 0.00000000
#>  [4,] 0.00000000 0.00000000 0.00000000 0.02017865 0.00000000 0.00000000
#>  [5,] 0.00000000 0.00000000 0.00000000 0.00000000 0.02017865 0.00000000
#>  [6,] 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000 0.02017865
#>  [7,] 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000
#>  [8,] 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000
#>  [9,] 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000
#> [10,] 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000 0.00000000
#>             [,7]       [,8]       [,9]      [,10]
#>  [1,] 0.00000000 0.00000000 0.00000000 0.00000000
#>  [2,] 0.00000000 0.00000000 0.00000000 0.00000000
#>  [3,] 0.00000000 0.00000000 0.00000000 0.00000000
#>  [4,] 0.00000000 0.00000000 0.00000000 0.00000000
#>  [5,] 0.00000000 0.00000000 0.00000000 0.00000000
#>  [6,] 0.00000000 0.00000000 0.00000000 0.00000000
#>  [7,] 0.02017865 0.00000000 0.00000000 0.00000000
#>  [8,] 0.00000000 0.02017865 0.00000000 0.00000000
#>  [9,] 0.00000000 0.00000000 0.02017865 0.00000000
#> [10,] 0.00000000 0.00000000 0.00000000 0.02017865
#> 
#> $RMSE
#> [1] 1.214508
#> 
#> $length_scale
#> [1] 0.0004954946
#> 
#> $scaling_factor
#> [1] 0.02017865
#> 
#> $noise_variance
#> [1] 1.074493
#> 
#> $nll
#> [1] 58.56664
#> 
fit$RMSE
#> [1] 1.214508
```

test_that("RBF gradient descent works (one kernel)", {

  set.seed(101837)
  N1 <- 100
  N2 <- 20
  x_train <- seq(-pi, pi, length.out = N1)
  x_test  <- runif(N2, -pi, pi)
  y_train <- x_train * plogis(x_train) * cos(x_train) + rnorm(N1, sd = 0.5)
  y_test <- x_test * plogis(x_test) * cos(x_test) + rnorm(N2, sd = 0.5)

  D <- outer(c(x_train, x_test), c(x_train, x_test), "-") |> abs()
  fit_gd <- fit_gpr(D, seq_len(N1), N1 + seq_len(N2), y_train, y_test,
                    runs = 20L, use_gradient = TRUE, verbose = FALSE)
  fit_nogd <- fit_gpr(D, seq_len(N1), N1 + seq_len(N2), y_train, y_test,
                      runs = 20L, use_gradient = FALSE, verbose = FALSE)

  # Don't expect equal but at least similar
  expect_equal(fit_gd, fit_nogd, tolerance = 0.01)

})

test_that("RBF gradient descent works with squared distances (one kernel)", {

  set.seed(101837)
  N1 <- 100
  N2 <- 20
  x_train <- seq(-pi, pi, length.out = N1)
  x_test  <- runif(N2, -pi, pi)
  y_train <- x_train * plogis(x_train) * cos(x_train) + rnorm(N1, sd = 0.5)
  y_test <- x_test * plogis(x_test) * cos(x_test) + rnorm(N2, sd = 0.5)

  D <- outer(c(x_train, x_test), c(x_train, x_test), "-")^2
  fit_gd <- fit_gpr(D, seq_len(N1), N1 + seq_len(N2), y_train, y_test,
                    runs = 20L, use_gradient = TRUE, verbose = FALSE, squared = TRUE)
  fit_nogd <- fit_gpr(D, seq_len(N1), N1 + seq_len(N2), y_train, y_test,
                      runs = 20L, use_gradient = FALSE, verbose = FALSE, squared = TRUE)

  # Don't expect equal but at least similar
  expect_equal(fit_gd, fit_nogd, tolerance = 0.01)

})

test_that("RBF gradient descent works (two kernels)", {

  set.seed(10005)
  N1 <- 100
  N2 <- 20
  x_train1 <- runif(N1, -pi, pi)
  x_train2 <- runif(N1, 0, 1)
  x_test1  <- runif(N2, -pi, pi)
  x_test2  <- runif(N2, 0, 1)
  y_train <- dnorm(x_train2) + plogis(x_train1) * cos(x_train1) + rnorm(N1, sd = 0.5)
  y_test <- dnorm(x_test2) + plogis(x_test1) * cos(x_test1) + rnorm(N2, sd = 0.5)
  D1 <- outer(c(x_train1, x_test1), c(x_train1, x_test1), "-") |> abs()
  D2 <- outer(c(x_train2, x_test2), c(x_train2, x_test2), "-") |> abs()

  fit_gd <- fit_gpr(list(D1, D2), seq_len(N1), N1 + seq_len(N2), y_train, y_test,
                    runs = 20L, use_gradient = TRUE, verbose = FALSE)
  fit_nogd <- fit_gpr(list(D1, D2), seq_len(N1), N1 + seq_len(N2), y_train, y_test,
                      runs = 50L, use_gradient = FALSE, verbose = FALSE)

  # Don't expect equal but at least similar
  expect_equal(fit_gd, fit_nogd, tolerance = 0.01)

})

test_that("RBF gradient descent works with squared distances (two kernels)", {

  set.seed(10005)
  N1 <- 100
  N2 <- 20
  x_train1 <- runif(N1, -pi, pi)
  x_train2 <- runif(N1, 0, 1)
  x_test1  <- runif(N2, -pi, pi)
  x_test2  <- runif(N2, 0, 1)
  y_train <- dnorm(x_train2) + plogis(x_train1) * cos(x_train1) + rnorm(N1, sd = 0.5)
  y_test <- dnorm(x_test2) + plogis(x_test1) * cos(x_test1) + rnorm(N2, sd = 0.5)
  D1 <- outer(c(x_train1, x_test1), c(x_train1, x_test1), "-")^2
  D2 <- outer(c(x_train2, x_test2), c(x_train2, x_test2), "-")^2

  fit_gd <- fit_gpr(list(D1, D2), seq_len(N1), N1 + seq_len(N2), y_train, y_test,
                    runs = 20L, use_gradient = TRUE, verbose = FALSE, squared = TRUE)
  fit_nogd <- fit_gpr(list(D1, D2), seq_len(N1), N1 + seq_len(N2), y_train, y_test,
                      runs = 50L, use_gradient = FALSE, verbose = FALSE, squared = TRUE)

  # Don't expect equal but at least similar
  expect_equal(fit_gd, fit_nogd, tolerance = 0.01)

})

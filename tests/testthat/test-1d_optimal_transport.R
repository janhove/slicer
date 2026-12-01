test_that("NW corner works (equal-sized)", {
  x <- rnorm(10)
  y <- rnorm(10)

  p <- rpois(1, 2) + 1
  my_dist <- mean(abs(sort(x) - sort(y))^p)^(1/p)

  expect_equal(nw_corner_distance(x, y, p = p), my_dist)

  x_sort <- sort(x)
  y_sort <- sort(y)

  expect_equal(nw_corner_distance(x_sort, y_sort, p = p, presorted = TRUE), my_dist)
})

test_that("NW corner works (different sized)", {
  x_vals <- c(-2, 1, 4, 7)
  x_weights <- c(2, 3, 1, 2)
  x <- rep(x_vals, x_weights)
  x <- sample(x)

  y_vals <- c(-1, 2, 6)
  y_weights <-  c(3, 1, 4)
  y <- rep(y_vals, y_weights)
  y <- sample(y)

  expect_equal(nw_corner_distance(x, y, p = 1), 1.75)
})

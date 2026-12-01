test_that("wasserstein works (equal sizes)", {

  d <- 2

  M1 <- matrix(rnorm(60), ncol = d)
  M2 <- matrix(rnorm(60), ncol = d)
  M3 <- matrix(rnorm(60), ncol = d)

  p <- rpois(1, 3) + 1

  all_dists <- compute_all_distances(list(M1, M2, M3),
                                     thetas = diag(1, d),
                                     verbose = FALSE, p = p)

  WS_1_12 <- mean(abs((sort(M1[, 1]) - sort(M2[, 1])))^p)^(1/p)
  WS_1_13 <- mean(abs((sort(M1[, 1]) - sort(M3[, 1])))^p)^(1/p)
  WS_1_23 <- mean(abs((sort(M2[, 1]) - sort(M3[, 1])))^p)^(1/p)

  WS_2_12 <- mean(abs((sort(M1[, 2]) - sort(M2[, 2])))^p)^(1/p)
  WS_2_13 <- mean(abs((sort(M1[, 2]) - sort(M3[, 2])))^p)^(1/p)
  WS_2_23 <- mean(abs((sort(M2[, 2]) - sort(M3[, 2])))^p)^(1/p)

  expect_equal(all_dists[[1]][1, 2], WS_1_12)
  expect_equal(all_dists[[1]][1, 3], WS_1_13)
  expect_equal(all_dists[[1]][2, 3], WS_1_23)

  expect_equal(all_dists[[2]][1, 2], WS_2_12)
  expect_equal(all_dists[[2]][1, 3], WS_2_13)
  expect_equal(all_dists[[2]][2, 3], WS_2_23)

})

test_that("wasserstein errors (different dimensions)", {

  M1 <- matrix(rnorm(60), ncol = 2)
  M2 <- matrix(rnorm(60), ncol = 3)

  expect_error(
    compute_all_distances(list(M1, M2), thetas = diag(1, 2),
                          verbose = FALSE, p = 2)
  )

})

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

test_that("wasserstein is homogeneous", {

  M1 <- matrix(rnorm(30), ncol = 3)
  M2 <- matrix(rnorm(60), ncol = 3)

  my_trafo <- diag(rcauchy(3))

  p <- rpois(1, 4) + 1

  ws1 <- compute_all_distances(list(M1, M2), thetas = diag(1, 3),
                               verbose = FALSE, p = p)
  ws2 <- compute_all_distances(list(M1, M2), A = my_trafo, thetas = diag(1, 3),
                               verbose = FALSE, p = p)

  expect_equal(abs(my_trafo[1, 1]) * ws1[[1]], ws2[[1]])
  expect_equal(abs(my_trafo[2, 2]) * ws1[[2]], ws2[[2]])
  expect_equal(abs(my_trafo[3, 3]) * ws1[[3]], ws2[[3]])

})

test_that("scaling + sliced WS works", {

  M1 <- matrix(rnorm(60), ncol = 3)
  M2 <- matrix(rlnorm(30), ncol = 3)

  my_trafo <- diag(rcauchy(3))

  M1_trafo <- M1 %*% my_trafo
  M2_trafo <- M2 %*% my_trafo

  n_rep <- 100
  L <- 50

  dist_orig <- replicate(
    n_rep,
    sliced_wasserstein(list(M1, M2), trafo = "scale", verbose = FALSE, L = L)
  )
  dist_trafo <- replicate(
    n_rep,
    sliced_wasserstein(list(M1_trafo, M2_trafo), trafo = "scale", verbose = FALSE, L = L)
  )

  expect_gt(
    t.test(dist_orig, dist_trafo)$p.value,
    0.01
  )

})

test_that("whitening + sliced WS works", {

  M1 <- matrix(rnorm(60), ncol = 3)
  M2 <- matrix(rlnorm(30), ncol = 3)

  my_trafo <- matrix(rcauchy(9), ncol = 3, nrow  = 3)

  M1_trafo <- M1 %*% my_trafo
  M2_trafo <- M2 %*% my_trafo

  n_rep <- 100
  L <- 50

  dist_orig <- replicate(
    n_rep,
    sliced_wasserstein(list(M1, M2), trafo = "whiten", verbose = FALSE, L = L)
  )
  dist_trafo <- replicate(
    n_rep,
    sliced_wasserstein(list(M1_trafo, M2_trafo), trafo = "whiten", verbose = FALSE, L = L)
  )

  expect_gt(
    t.test(dist_orig, dist_trafo)$p.value,
    0.01
  )

})

test_that("transforming distributions works", {

  M1 <- matrix(rnorm(120), ncol = 3)
  M2 <- matrix(rnorm(60), ncol = 3)

  sqrt_A <- matrix(rnorm(9), ncol = 3)
  A <- crossprod(sqrt_A)

  M1_trafo <- M1 %*% A
  M2_trafo <- M2 %*% A

  n_rep <- 300
  L <- 50

  sw_trafo_distr <- replicate(
    n_rep,
    sliced_wasserstein(list(M1_trafo, M2_trafo), L = L, verbose = FALSE)
  )

  sw_trafo_thetas <- replicate(
    n_rep,
    sliced_wasserstein(list(M1, M2), A = A, L = L, verbose = FALSE)
  )

  expect_gt(
    t.test(sw_trafo_distr, sw_trafo_thetas)$p.value,
    0.01
  )
})

test_that("whitening choice irrelevant for sliced WS", {

  M1 <- matrix(rnorm(60), ncol = 3)
  M2 <- matrix(rnorm(30), ncol = 3)

  n_rep <- 100
  L <- 50

  cholesky_sw <- replicate(
    n_rep,
    sliced_wasserstein(list(M1, M2), trafo = "Cholesky", verbose = FALSE, L = L)
  )
  zca_sw <- replicate(
    n_rep,
    sliced_wasserstein(list(M1, M2), trafo = "ZCA", verbose = FALSE, L = L)
  )
  zca_cor_sw <- replicate(
    n_rep,
    sliced_wasserstein(list(M1, M2), trafo = "ZCA-cor", verbose = FALSE, L = L)
  )
  pca_sw <- replicate(
    n_rep,
    sliced_wasserstein(list(M1, M2), trafo = "PCA", verbose = FALSE, L = L)
  )
  pca_cor_sw <- replicate(
    n_rep,
    sliced_wasserstein(list(M1, M2), trafo = "PCA-cor", verbose = FALSE, L = L)
  )

  res <- data.frame(
    ws = c(cholesky_sw, zca_sw, zca_cor_sw, pca_sw, pca_cor_sw),
    method = rep(LETTERS[1:5], each = n_rep)
  )

  expect_gt(
    oneway.test(ws ~ method, res)$p.value,
    0.01
  )

})

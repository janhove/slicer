test_that("theta directions are on unit sphere", {
  L <- 15
  d <- 7
  thetas <- generate_directions(L, d)

  expect_equal(
    diag(tcrossprod(thetas)), rep(1, L)
  )
})

test_that("theta directions are on unit sphere", {
  L <- 15
  d <- rpois(1, 4) + 2
  thetas <- generate_directions(L, d)

  expect_equal(
    diag(tcrossprod(thetas)), rep(1, L)
  )
})

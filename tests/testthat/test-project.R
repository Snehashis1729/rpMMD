test_that("projected samples have the correct dimensions", {
  set.seed(1)
  
  X <- matrix(stats::rnorm(30), nrow = 10, ncol = 3)
  Y <- matrix(stats::rnorm(24), nrow = 8, ncol = 3)
  
  U <- rpmmd_directions(p = 3, nproj = 5)
  
  out <- rpmmd_project(X, Y, U)
  
  expect_equal(dim(out$X_proj), c(10, 5))
  expect_equal(dim(out$Y_proj), c(8, 5))
})

test_that("projection values agree with direct matrix multiplication", {
  set.seed(1)
  
  X <- matrix(stats::rnorm(12), nrow = 4, ncol = 3)
  Y <- matrix(stats::rnorm(9), nrow = 3, ncol = 3)
  
  U <- rpmmd_directions(p = 3, nproj = 2)
  
  out <- rpmmd_project(X, Y, U)
  
  expect_equal(out$X_proj, X %*% t(U))
  expect_equal(out$Y_proj, Y %*% t(U))
})

test_that("Projection rejects non-finite matrices", {
  X <- matrix(1:6, ncol = 3)
  Y <- X
  U <- diag(3)

  for (value in c(NA_real_, NaN, Inf)) {
    bad <- X
    bad[1, 1] <- value

    expect_error(rpmmd_project(bad, Y, U), "finite")
    expect_error(rpmmd_project(X, bad, U), "finite")
    expect_error(rpmmd_project(X, Y, bad), "finite")
  }
})

test_that("Projection rejects complex matrices", {
  X <- matrix(1:6, ncol = 3)
  Y <- X
  U <- diag(3)

  expect_error(rpmmd_project(X + 1i, Y, U), "numeric matrix")
  expect_error(rpmmd_project(X, Y + 1i, U), "numeric matrix")
  expect_error(rpmmd_project(X, Y, U + 1i), "numeric matrix")
})

test_that("Projection rejects empty matrices", {
  X <- matrix(1:6, ncol = 3)
  Y <- X
  U <- diag(3)
  empty <- matrix(numeric(0), nrow = 0, ncol = 3)

  expect_error(rpmmd_project(empty, Y, U), "positive dimensions")
  expect_error(rpmmd_project(X, empty, U), "positive dimensions")
  expect_error(rpmmd_project(X, Y, empty), "positive dimensions")

  empty_col <- matrix(numeric(0), nrow = 2, ncol = 0)

  expect_error(
    rpmmd_project(empty_col, empty_col, empty_col),
    "positive dimensions"
  )
})

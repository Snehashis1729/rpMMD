test_that("random directions have the correct dimensions", {
  set.seed(1)
  
  U <- rpmmd_directions(p = 3, nproj = 5)
  
  expect_equal(dim(U), c(5, 3))
})

test_that("random directions have unit norm", {
  set.seed(1)
  
  U <- rpmmd_directions(p = 3, nproj = 5)
  
  expect_equal(
    rowSums(U^2),
    rep(1, 5),
    tolerance = 1e-12
  )
})
test_that("Direction generation rejects invalid inputs", {
  invalid <- list(
    NA_real_, NaN, Inf, -Inf, 0, -1, 1.5,
    1 + 2i, "3", c(1, 2), NULL,
    .Machine$integer.max + 1
  )

  for (value in invalid) {
    expect_error(
      rpmmd_directions(p = value, nproj = 5),
      "`p` must be a positive integer."
    )

    expect_error(
      rpmmd_directions(p = 3, nproj = value),
      "`nproj` must be a positive integer."
    )
  }
})

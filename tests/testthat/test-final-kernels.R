
test_that("Both kernels agree across R and C++ engines", {

  set.seed(200)

  x <- rnorm(30)
  y <- rnorm(40, mean = 0.5)

  for (kernel in c("gaussian", "laplace")) {

    for (h in c(0.5, 1, 2)) {

      a <- rpmmd_mmd(
        x, y, h,
        engine = "r",
        kernel = kernel
      )

      b <- rpmmd_mmd(
        x, y, h,
        engine = "cpp",
        kernel = kernel
      )

      expect_lt(abs(a - b), 1e-12)
    }
  }
})

test_that("Laplacian kernel matches analytical calculation", {

  expected <- 2 * exp(-1) -
    (2 * exp(-2) + exp(-1) + exp(-3)) / 2

  expect_equal(
    rpmmd_mmd(
      c(0, 1),
      c(2, 3),
      bandwidth = 1,
      kernel = "laplace"
    ),
    expected,
    tolerance = 1e-12
  )
})

test_that("Both complete testing engines agree", {

  set.seed(201)

  X <- matrix(rnorm(60), ncol = 3)
  Y <- matrix(rnorm(75, mean = 0.5), ncol = 3)

  for (kernel in c("gaussian", "laplace")) {

    for (method in c("cvm", "ks")) {

      set.seed(202)

      a <- rpmmd_test(
        X, Y,
        statistic = method,
        nproj = 5,
        nperm = 19,
        engine = "r",
        kernel = kernel
      )

      set.seed(202)

      b <- rpmmd_test(
        X, Y,
        statistic = method,
        nproj = 5,
        nperm = 19,
        engine = "cpp",
        kernel = kernel
      )

      expect_lt(
        abs(a$combined_statistic - b$combined_statistic),
        1e-10
      )

      expect_lt(
        max(abs(a$perm_statistics - b$perm_statistics)),
        1e-10
      )

      expect_equal(a$p_value, b$p_value)

      if (method == "ks") {

        expect_equal(
          b$combined_statistic,
          sqrt(max(abs(b$mmd_by_projection)))
        )
      }
    }
  }
})

test_that("PKS handles negative squared MMD estimates", {

  X <- matrix(c(0, 1, 2), ncol = 1)

  fit <- rpmmd_test(
    X, X,
    statistic = "ks",
    nproj = 1,
    nperm = 9,
    bandwidth = 1
  )

  expect_lt(fit$mmd_by_projection, 0)

  expect_equal(
    fit$combined_statistic,
    sqrt(abs(fit$mmd_by_projection))
  )
})

test_that("Invalid inputs are rejected", {

  expect_error(
    rpmmd_mmd(c(1, 2), c(3, 4), kernel = "invalid")
  )

  expect_error(
    rpmmd_mmd(c(1 + 1i, 2), c(3, 4))
  )
})


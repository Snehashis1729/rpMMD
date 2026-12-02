

test_that("S3 plotting produces a valid graphics file", {

  set.seed(1234)

  X <- matrix(rnorm(30), ncol = 3)
  Y <- matrix(rnorm(30, mean = 0.5), ncol = 3)

  fit <- rpmmd_test(
    X, Y,
    nproj = 5,
    nperm = 19
  )

  draw_plot <- function() {

    f <- tempfile(fileext = ".pdf")

    grDevices::pdf(f)

    on.exit({
      grDevices::dev.off()
      unlink(f)
    })

    plot(fit)
  }

  expect_silent(draw_plot())
})

test_that("Permutation testing is reproducible", {

  X <- matrix(seq_len(30), ncol = 3)
  Y <- X + 1

  set.seed(1234)

  a <- rpmmd_test(
    X, Y,
    nproj = 5,
    nperm = 19,
    kernel = "laplace"
  )

  set.seed(1234)

  b <- rpmmd_test(
    X, Y,
    nproj = 5,
    nperm = 19,
    kernel = "laplace"
  )

  expect_equal(a, b)

  expect_s3_class(a, "rpmmd_result")

  expect_true(
    a$p_value >= 1 / (a$nperm + 1)
  )
})



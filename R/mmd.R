
rpmmd_bandwidth <- function(x, y) {

  d <- stats::dist(c(x, y))
  d <- d[d > 0]

  if (!length(d)) {
    return(1)
  }

  stats::median(d)
}

mmd_r <- function(x, y, bandwidth, kernel = "gaussian") {

  evaluate_kernel <- function(a, b) {

    z <- outer(a, b, "-") / bandwidth

    if (kernel == "laplace") {
      return(exp(-abs(z)))
    }

    exp(-0.5 * z^2)
  }

  Kxx <- evaluate_kernel(x, x)
  Kyy <- evaluate_kernel(y, y)
  Kxy <- evaluate_kernel(x, y)

  n <- as.double(length(x))
  m <- as.double(length(y))

  (sum(Kxx) - sum(diag(Kxx))) / (n * (n - 1)) +
    (sum(Kyy) - sum(diag(Kyy))) / (m * (m - 1)) -
    2 * mean(Kxy)
}

#' Compute projected squared maximum mean discrepancy
#'
#' @param x Real numeric vector for the first sample.
#' @param y Real numeric vector for the second sample.
#' @param bandwidth Positive bandwidth, or NULL for the
#'   median of positive pooled pairwise distances.
#' @param engine Computational engine, "cpp" or "r".
#' @param kernel Kernel, "gaussian" or "laplace".
#'
#' @details The estimator is unbiased for a fixed bandwidth.
#'   Data-dependent bandwidth selection need not preserve
#'   exact unbiasedness. Negative estimates are possible.
#'
#' @return A numeric squared MMD estimate.
#'
#' @examples
#' rpmmd_mmd(c(1, 2, 3), c(2, 3, 4))
#'
#' @export
rpmmd_mmd <- function(
    x,
    y,
    bandwidth = NULL,
    engine = c("cpp", "r"),
    kernel = c("gaussian", "laplace")
) {

  engine <- match.arg(engine)
  kernel <- match.arg(kernel)

  valid <- function(z) {

    is.numeric(z) &&
      !is.complex(z) &&
      is.null(dim(z)) &&
      length(z) >= 2 &&
      all(is.finite(z))
  }

  if (!valid(x) || !valid(y)) {
    stop("Samples must be finite real numeric vectors of length >= 2.")
  }

  if (is.null(bandwidth)) {
    bandwidth <- rpmmd_bandwidth(x, y)
  }

  if (length(bandwidth) != 1 ||
      !is.numeric(bandwidth) ||
      is.complex(bandwidth) ||
      !is.finite(bandwidth) ||
      bandwidth <= 0) {
    stop("Bandwidth must be positive and finite.")
  }

  if (engine == "cpp") {

    return(
      mmd_cpp(
        x, y, bandwidth,
        kernel == "laplace"
      )
    )
  }

  mmd_r(x, y, bandwidth, kernel)
}


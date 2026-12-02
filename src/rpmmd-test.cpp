
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

inline double kernel_value(
    double x, double y, double h, bool laplace) {

  double z = (x - y) / h;

  if (laplace) {
    return std::exp(-std::abs(z));
  }

  return std::exp(-0.5 * z * z);
}

// [[Rcpp::export]]
double mmd_cpp(
    NumericVector x,
    NumericVector y,
    double bandwidth,
    bool laplace = false) {

  R_xlen_t n = x.size();
  R_xlen_t m = y.size();

  if (n < 2 || m < 2) {
    stop("Each sample must contain at least two observations.");
  }

  if (!std::isfinite(bandwidth) || bandwidth <= 0) {
    stop("Invalid bandwidth.");
  }

  long double xx = 0.0L;
  long double yy = 0.0L;
  long double xy = 0.0L;

  for (R_xlen_t i = 0; i < n; ++i) {
    for (R_xlen_t j = i + 1; j < n; ++j) {
      xx += kernel_value(x[i], x[j], bandwidth, laplace);
    }
  }

  for (R_xlen_t i = 0; i < m; ++i) {
    for (R_xlen_t j = i + 1; j < m; ++j) {
      yy += kernel_value(y[i], y[j], bandwidth, laplace);
    }
  }

  for (R_xlen_t i = 0; i < n; ++i) {
    for (R_xlen_t j = 0; j < m; ++j) {
      xy += kernel_value(x[i], y[j], bandwidth, laplace);
    }
  }

  double nd = static_cast<double>(n);
  double md = static_cast<double>(m);

  return 2.0L * xx / (nd * (nd - 1.0)) +
         2.0L * yy / (md * (md - 1.0)) -
         2.0L * xy / (nd * md);
}


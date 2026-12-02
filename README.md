
# rpMMD

Random-Projection Maximum Mean Discrepancy Tests

## Overview

rpMMD is an R package for nonparametric multivariate
two-sample testing using random projections and kernel
maximum mean discrepancy.

The package supports Gaussian and Laplacian kernels,
PCvM-type and PKS-type statistics, permutation testing,
Rcpp acceleration, and S3 methods for displaying and
visualizing results.

The methodology is inspired by Shi, Du and Xie (2025).

## Installation

```r
install.packages("remotes")
remotes::install_github("Snehashis1729/rpMMD")
```

A working C++ compiler is required for source installation.

## Quick example

```r
library(rpMMD)
set.seed(123)

X <- matrix(rnorm(150), ncol = 3)
Y <- matrix(rnorm(150, mean = 0.6), ncol = 3)

fit <- rpmmd_test(
  X, Y,
  statistic = "cvm",
  nproj = 20,
  nperm = 199,
  kernel = "laplace"
)

print(fit)
summary(fit)
plot(fit)
```


## Available functions

| Function | Description |
|---|---|
| `rpmmd_directions()` | Generate random unit directions |
| `rpmmd_project()` | Project multivariate samples |
| `rpmmd_mmd()` | Estimate squared kernel MMD |
| `rpmmd_test()` | Conduct a multivariate two-sample test |
| `print()` | Display test results |
| `summary()` | Summarize test results |
| `plot()` | Visualize permutation distributions |

## Statistical experiments

The simulation study contains 1,500 independently
simulated datasets and 3,000 hypothesis-test decisions.

Five distributional scenarios and three sample-size
and dimension configurations are considered.

![Empirical Type I error and power](analysis/rejection_rates.png)

- [Simulation script](analysis/run_simulation.R)
- [Complete simulation results](analysis/simulation_raw.csv)
- [Simulation summary](analysis/simulation_summary.csv)

## Computational benchmarking

The installed C++ implementation achieved approximately
4.43 to 4.63 times speedup for individual MMD calculations
and 2.74 to 3.92 times speedup for complete permutation tests
in the recorded experiments.

![Computational benchmarks](analysis/benchmark.png)

- [Benchmark script](analysis/run_benchmarks.R)
- [Benchmark summary](analysis/benchmark_summary.csv)
- [Computing environment](analysis/session_info.txt)

## Documentation

- [Mathematical PDF vignette](docs/rpMMD-vignette.pdf)
- [HTML vignette](docs/rpMMD-vignette.html)
- [Vignette source](vignettes/introduction.Rmd)
- [Final presentation](docs/presentation.html)

## Validation

The package contains analytical kernel tests,
numerical equivalence tests, input validation tests,
permutation calibration tests and S3 method tests.

## Limitations

Finite random projections and Monte Carlo permutations
provide approximations. Performance depends on the
underlying distributions and computational settings.

The package implements an adaptation of the original
projected-testing methodology.

## License

MIT

## Reference

Shi, X., Du, J., and Xie, T. (2025). Multivariate two-sample tests via random projection. Statistics and Computing, 35, Article 98. https://doi.org/10.1007/s11222-025-10627-5

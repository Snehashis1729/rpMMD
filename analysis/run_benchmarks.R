

library(rpMMD)

stopifnot(
  "kernel" %in% names(formals(rpmmd_test))
)

set.seed(1729)

records <- list()

index <- 0L

# --------------------------------------------------
# Benchmark individual MMD calculations
# --------------------------------------------------

for (n in c(100, 300, 600)) {

  x <- rnorm(n)
  y <- rnorm(n, mean = 0.5)

  a <- rpmmd_mmd(
    x, y,
    bandwidth = 1,
    engine = "r",
    kernel = "laplace"
  )

  b <- rpmmd_mmd(
    x, y,
    bandwidth = 1,
    engine = "cpp",
    kernel = "laplace"
  )

  stopifnot(abs(a - b) < 1e-12)

  for (engine in c("r", "cpp")) {

    for (r in seq_len(5)) {

      elapsed <- system.time({

        for (j in seq_len(20)) {

          rpmmd_mmd(
            x, y,
            bandwidth = 1,
            engine = engine,
            kernel = "laplace"
          )
        }

      })[["elapsed"]] / 20

      index <- index + 1L

      records[[index]] <- data.frame(
        task = "Single MMD",
        n = n,
        engine = engine,
        replication = r,
        seconds = elapsed
      )
    }
  }

  cat("MMD benchmark completed: n =", n, "\n")
}

# --------------------------------------------------
# Benchmark complete permutation tests
# --------------------------------------------------

for (n in c(25, 50, 100)) {

  X <- matrix(rnorm(n * 3), ncol = 3)
  Y <- matrix(rnorm(n * 3, mean = 0.5), ncol = 3)

  run_test <- function(engine) {

    set.seed(200)

    rpmmd_test(
      X, Y,
      statistic = "cvm",
      nproj = 12,
      nperm = 99,
      engine = engine,
      kernel = "laplace"
    )
  }

  # Verify numerical equivalence first

  fit_r <- run_test("r")
  fit_cpp <- run_test("cpp")

  stopifnot(
    abs(
      fit_r$combined_statistic -
        fit_cpp$combined_statistic
    ) < 1e-10,

    max(abs(
      fit_r$perm_statistics -
        fit_cpp$perm_statistics
    )) < 1e-10,

    fit_r$p_value == fit_cpp$p_value
  )

  for (engine in c("r", "cpp")) {

    for (r in seq_len(5)) {

      elapsed <- system.time({

        run_test(engine)

      })[["elapsed"]]

      index <- index + 1L

      records[[index]] <- data.frame(
        task = "Permutation test",
        n = n,
        engine = engine,
        replication = r,
        seconds = elapsed
      )
    }
  }

  cat(
    "Permutation benchmark completed: n =",
    n, "\n"
  )
}

# --------------------------------------------------
# Summarize benchmark results
# --------------------------------------------------

benchmark_raw <- do.call(rbind, records)

medians <- aggregate(
  seconds ~ task + n + engine,
  data = benchmark_raw,
  FUN = median
)

r_times <- subset(
  medians,
  engine == "r"
)

cpp_times <- subset(
  medians,
  engine == "cpp"
)

benchmark_summary <- merge(
  r_times[, c("task", "n", "seconds")],
  cpp_times[, c("task", "n", "seconds")],
  by = c("task", "n"),
  suffixes = c("_R", "_CPP")
)

benchmark_summary$speedup <- ifelse(
  benchmark_summary$seconds_CPP > 0,
  benchmark_summary$seconds_R /
    benchmark_summary$seconds_CPP,
  NA_real_
)

write.csv(
  benchmark_raw,
  "analysis/benchmark_raw.csv",
  row.names = FALSE
)

write.csv(
  benchmark_summary,
  "analysis/benchmark_summary.csv",
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  "analysis/session_info.txt"
)

# --------------------------------------------------
# Benchmark visualization
# --------------------------------------------------

png(
  "analysis/benchmark.png",
  width = 1800,
  height = 900,
  res = 180
)

par(
  mfrow = c(1, 2),
  mar = c(5, 4.5, 3, 1),
  las = 1
)

for (task_name in unique(benchmark_summary$task)) {

  z <- subset(
    benchmark_summary,
    benchmark_summary$task == task_name
  )

  times <- rbind(
    z$seconds_R,
    z$seconds_CPP
  )

  barplot(
    times,
    beside = TRUE,
    names.arg = z$n,
    col = c("#215C98", "#C66B32"),
    border = NA,
    xlab = "Sample size per group",
    ylab = "Median elapsed seconds",
    main = task_name,
    ylim = c(0, max(times, 0.001) * 1.3)
  )

  legend(
    "topleft",
    legend = c("R", "C++"),
    fill = c("#215C98", "#C66B32"),
    bty = "n"
  )
}

dev.off()

cat("\n====================================\n")
cat("BENCHMARK SUCCESSFULLY COMPLETED\n")
cat("====================================\n\n")

print(
  benchmark_summary,
  row.names = FALSE,
  digits = 5
)



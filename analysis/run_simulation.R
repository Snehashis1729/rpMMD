

devtools::load_all(quiet = TRUE)

set.seed(1729)

M <- 100
B <- 99
K <- 12
alpha <- 0.05

settings <- data.frame(
  n = c(25, 50, 25),
  p = c(3, 3, 10)
)

scenarios <- c(
  "Null",
  "Mean",
  "Variance",
  "Shape",
  "Correlation"
)

methods <- c("cvm", "ks")

# --------------------------------------------------
# Data generation
# --------------------------------------------------

generate_data <- function(n, p, scenario) {

  X <- matrix(rnorm(n * p), nrow = n, ncol = p)

  Y <- switch(

    scenario,

    Null = matrix(
      rnorm(n * p),
      nrow = n
    ),

    Mean = matrix(
      rnorm(n * p, mean = 1.5 / sqrt(p)),
      nrow = n
    ),

    Variance = matrix(
      rnorm(n * p, sd = 2),
      nrow = n
    ),

    Shape = matrix(
      rt(n * p, df = 3) / sqrt(3),
      nrow = n
    ),

    Correlation = matrix(
      rnorm(n * p),
      nrow = n
    ) %*% chol(
      matrix(0.8, p, p) + diag(0.2, p)
    )
  )

  list(X = X, Y = Y)
}

# --------------------------------------------------
# Run simulations
# --------------------------------------------------

total <- nrow(settings) * length(scenarios) * M

records <- vector("list", total)

counter <- 0L

data_seeds <- sample.int(10000000, total)

for (i in seq_len(nrow(settings))) {

  n <- settings$n[i]
  p <- settings$p[i]

  for (scenario in scenarios) {

    cat(
      "\nRunning:",
      scenario,
      "| n =", n,
      "| p =", p,
      "\n"
    )

    for (r in seq_len(M)) {

      counter <- counter + 1L

      set.seed(data_seeds[counter])

      data <- generate_data(n, p, scenario)

      test_seed <- sample.int(10000000, 1)

      pvalues <- vapply(

        methods,

        function(method) {

          # Match directions and permutations
          # across the two methods.

          set.seed(test_seed)

          fit <- rpmmd_test(
            data$X,
            data$Y,
            statistic = method,
            nproj = K,
            nperm = B,
            engine = "cpp",
            kernel = "laplace"
          )

          fit$p_value
        },

        numeric(1)
      )

      records[[counter]] <- data.frame(
        n = n,
        p = p,
        scenario = scenario,
        replication = r,
        method = c("PCvM", "PKS"),
        p_value = unname(pvalues),
        reject = unname(pvalues <= alpha)
      )

      if (r %% 25 == 0) {

        cat(
          "Completed",
          r, "of", M,
          "replications\n"
        )
      }
    }
  }
}

simulation_raw <- do.call(rbind, records)

# --------------------------------------------------
# Calculate Type I error and power
# --------------------------------------------------

groups <- split(

  simulation_raw,

  interaction(
    simulation_raw$n,
    simulation_raw$p,
    simulation_raw$scenario,
    simulation_raw$method,
    drop = TRUE
  )
)

simulation_summary <- do.call(

  rbind,

  lapply(groups, function(z) {

    rejected <- sum(z$reject)

    total <- nrow(z)

    ci <- binom.test(
      rejected,
      total
    )$conf.int

    data.frame(
      n = z$n[1],
      p = z$p[1],
      scenario = z$scenario[1],
      method = z$method[1],
      replications = total,
      rejection_rate = rejected / total,
      lower_95 = ci[1],
      upper_95 = ci[2]
    )
  })
)

rownames(simulation_summary) <- NULL

simulation_summary <- simulation_summary[
  order(
    simulation_summary$n,
    simulation_summary$p,
    match(simulation_summary$scenario, scenarios),
    simulation_summary$method
  ),
]

stopifnot(
  nrow(simulation_raw) == 3000,
  nrow(simulation_summary) == 30,
  all(simulation_summary$replications == M),
  all(simulation_raw$p_value >= 1 / (B + 1)),
  all(simulation_raw$p_value <= 1)
)

# --------------------------------------------------
# Save results
# --------------------------------------------------

write.csv(
  simulation_raw,
  "analysis/simulation_raw.csv",
  row.names = FALSE
)

write.csv(
  simulation_summary,
  "analysis/simulation_summary.csv",
  row.names = FALSE
)

# --------------------------------------------------
# Generate rejection-rate plots
# --------------------------------------------------

plot_results <- function(tab) {

  old <- par(no.readonly = TRUE)

  on.exit(par(old))

  par(
    mfrow = c(2, 2),
    mar = c(4, 4, 3, 1),
    las = 1
  )

  colors <- c("#215C98", "#C66B32")

  for (i in seq_len(nrow(settings))) {

    n <- settings$n[i]
    p <- settings$p[i]

    z <- subset(
      tab,
      tab$n == settings$n[i] & tab$p == settings$p[i]
    )

    plot(
      1:5,
      rep(0, 5),
      type = "n",
      ylim = c(0, 1.05),
      xlim = c(0.6, 5.4),
      xaxt = "n",
      xlab = "",
      ylab = "Rejection probability",
      main = paste("n =", n, "| p =", p)
    )

    axis(
      1,
      at = 1:5,
      labels = c(
        "Null", "Mean", "Var.",
        "Shape", "Corr."
      )
    )

    abline(
      h = 0.05,
      col = "gray50",
      lty = 2
    )

    for (j in 1:2) {

      method_name <- c("PCvM", "PKS")[j]

      w <- z[z$method == method_name, ]

      w <- w[match(scenarios, w$scenario), ]

      x <- 1:5 + c(-0.13, 0.13)[j]

      arrows(
        x,
        w$lower_95,
        x,
        w$upper_95,
        angle = 90,
        code = 3,
        length = 0.035,
        col = colors[j]
      )

      points(
        x,
        w$rejection_rate,
        pch = c(16, 17)[j],
        col = colors[j],
        cex = 1.3
      )
    }
  }

  plot.new()

  legend(
    "center",
    legend = c(
      "PCvM",
      "PKS",
      "Nominal level: 0.05"
    ),
    col = c(colors, "gray50"),
    pch = c(16, 17, NA),
    lty = c(NA, NA, 2),
    bty = "n",
    cex = 1.2
  )
}

png(
  "analysis/rejection_rates.png",
  width = 1800,
  height = 1350,
  res = 180
)

plot_results(simulation_summary)

dev.off()

cat("\n====================================\n")
cat("SIMULATION SUCCESSFULLY COMPLETED\n")
cat("====================================\n\n")

print(
  simulation_summary,
  row.names = FALSE,
  digits = 3
)

cat("\nTYPE I ERROR:\n")

print(
  subset(simulation_summary, scenario == "Null"),
  row.names = FALSE,
  digits = 3
)

cat("\nPOWER:\n")

print(
  subset(simulation_summary, scenario != "Null"),
  row.names = FALSE,
  digits = 3
)



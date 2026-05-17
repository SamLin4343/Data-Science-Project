# ============================================================
# MA214 Project 2 - Part I Simulation
# Study A: Non-Normality (Skewed Errors)
# Study B: Heteroskedasticity
# ============================================================

set.seed(123)
n_reps       <- 500
B            <- 1000
beta0        <- 1
beta1        <- 2
sample_sizes <- c(30, 100, 200)

# ── Run one simulation cell ───────────────────────────────────
run_simulation <- function(n, error_type, severity) {
  
  cov_cls  <- numeric(n_reps)
  cov_boot <- numeric(n_reps)
  wid_cls  <- numeric(n_reps)
  wid_boot <- numeric(n_reps)
  slopes   <- numeric(n_reps)
  rej_cls  <- numeric(n_reps)
  rej_boot <- numeric(n_reps)
  
  for (i in 1:n_reps) {
    
    # Generate data
    X <- rnorm(n)
    if (error_type == "A") {
      epsilon <- rchisq(n, df = severity) - severity
    } else {
      epsilon <- rnorm(n) * (1 + severity * abs(X))
    }
    Y <- beta0 + beta1 * X + epsilon
    
    # Fit OLS using lm()
    fit    <- lm(Y ~ X)
    b1_hat <- coef(fit)["X"]
    ci_cls <- confint(fit)["X", ]
    p_cls  <- summary(fit)$coefficients["X", "Pr(>|t|)"]
    
    cov_cls[i] <- ci_cls["2.5 %"] <= beta1 & beta1 <= ci_cls["97.5 %"]
    wid_cls[i] <- ci_cls["97.5 %"] - ci_cls["2.5 %"]
    slopes[i]  <- b1_hat
    rej_cls[i] <- p_cls < 0.05
    
    # Bootstrap
    boot_slopes <- numeric(B)
    for (j in 1:B) {
      idx    <- sample(n, n, replace = TRUE)
      X_boot <- X[idx]
      Y_boot <- Y[idx]
      boot_slopes[j] <- coef(lm(Y_boot ~ X_boot))["X_boot"]
    }
    
    ci_boot     <- quantile(boot_slopes, c(0.025, 0.975))
    centered    <- boot_slopes - mean(boot_slopes)
    p_boot      <- mean(abs(centered) >= abs(b1_hat))
    
    cov_boot[i] <- ci_boot[1] <= beta1 & beta1 <= ci_boot[2]
    wid_boot[i] <- ci_boot[2] - ci_boot[1]
    rej_boot[i] <- p_boot < 0.05
  }
  
  list(
    coverage_cls  = round(mean(cov_cls),  3),
    coverage_boot = round(mean(cov_boot), 3),
    width_cls     = round(mean(wid_cls),  3),
    width_boot    = round(mean(wid_boot), 3),
    bias          = round(mean(slopes) - beta1, 4),
    reject_cls    = round(mean(rej_cls),  3),
    reject_boot   = round(mean(rej_boot), 3),
    slopes        = slopes
  )
}

# Print results table 
print_results <- function(scenarios, labels, error_type, title) {
  
  cat("\n")
  cat(strrep("=", 105), "\n")
  cat(title, "\n")
  cat(strrep("=", 105), "\n")
  cat(sprintf("%-18s | %3s | %8s | %8s | %8s | %8s | %8s | %8s | %8s\n",
              "Scenario", "n",
              "Cov.Cls", "Cov.Boot",
              "Wid.Cls", "Wid.Boot",
              "Bias", "Rej.Cls", "Rej.Boot"))
  cat(strrep("-", 105), "\n")
  
  all_results <- list()
  
  for (s in seq_along(scenarios)) {
    for (n in sample_sizes) {
      cat("  Running:", labels[s], "| n =", n, "...\n")
      flush.console()
      
      res <- run_simulation(n, error_type, scenarios[s])
      
      cat(sprintf("%-18s | %3d | %8.3f | %8.3f | %8.3f | %8.3f | %8.4f | %8.3f | %8.3f\n",
                  labels[s], n,
                  res$coverage_cls,  res$coverage_boot,
                  res$width_cls,     res$width_boot,
                  res$bias,
                  res$reject_cls,    res$reject_boot))
      
      all_results[[paste0(labels[s], "_n", n)]] <- res
    }
  }
  
  return(all_results)
}

# Histogram function 
plot_hist <- function(slopes, title) {
  hist(slopes,
       main   = title,
       xlab   = expression(hat(beta)[1]),
       col    = "blue",
       border = "white",
       breaks = 30)
  abline(v = beta1, col = "red", lwd = 2, lty = 2)
  legend("topright",
         legend = expression(beta[1] == 2),
         col = "red", lty = 2, lwd = 2, bty = "n")
}

# Study A 
results_A <- print_results(
  scenarios  = c(10, 5, 2, 1),
  labels     = c("Mild (df=10)", "Moderate (df=5)", "Strong (df=2)", "Severe (df=1)"),
  error_type = "A",
  title      = "STUDY A: NON-NORMALITY (SKEWED ERRORS)"
)

# Study B 
results_B <- print_results(
  scenarios  = c(0.5, 1.0, 1.5, 2.0),
  labels     = c("Mild (c=0.5)", "Moderate (c=1.0)", "Strong (c=1.5)", "Severe (c=2.0)"),
  error_type = "B",
  title      = "STUDY B: HETEROSKEDASTICITY"
)

# Histograms
# Study A — one per scenario at n = 100
par(mfrow = c(2, 2))
for (label in c("Mild (df=10)", "Moderate (df=5)", "Strong (df=2)", "Severe (df=1)")) {
  plot_hist(results_A[[paste0(label, "_n100")]]$slopes,
            paste0("Study A: ", label, " (n=100)"))
}
par(mfrow = c(1, 1))
# Study B — one per scenario at n = 100
par(mfrow = c(2, 2))
for (label in c("Mild (c=0.5)", "Moderate (c=1.0)", "Strong (c=1.5)", "Severe (c=2.0)")) {
  plot_hist(results_B[[paste0(label, "_n100")]]$slopes,
            paste0("Study B: ", label, " (n=100)"))
}
par(mfrow = c(1, 1))

cat("\nDone!\n")

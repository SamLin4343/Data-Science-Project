library(MASS)
library(ggplot2)


data(Boston)

#Scatterplot of Y vs X with OLS line
ggplot(data = Boston, aes(x=medv , y = crim)) +
  geom_point() + geom_smooth(method = "lm", se = FALSE, color = "red")
ggplot(data = Boston, aes(x= medv , y = crim)) +scale_x_log10() +
  scale_y_log10() +
  geom_point() + geom_smooth(method = "lm", se = FALSE, color = "red")

# log both variables
Boston$log_crim <- log(Boston$crim)
Boston$log_medv <- log(Boston$medv)

# classical OLS model
fit_orig <- lm(log_crim ~ log_medv, data = Boston)
summary_orig <- summary(fit_orig)
print(summary_orig)

# classical 95% CI and p-val for slope
classical_ci <- confint(fit_orig, "log_medv", level = 0.95)
classical_p <- summary_orig$coefficients["log_medv", "Pr(>|t|)"]

# bootstrap (1,000)
set.seed(123) #reproducibility
n_iterations <- 1000
boot_slopes <- replicate(n_iterations, {
  indices <- sample(1:nrow(Boston), size = nrow(Boston), replace = TRUE)
  fit <- lm(log_crim ~ log_medv, data = Boston[indices, ])
  coef(fit)["log_medv"]
})

# bootstrap 95% Percentile CI
boot_ci <- quantile(boot_slopes, probs = c(0.025, 0.975))

# bootstrap p-val
# shift the distribution so the mean is 0 to test H0: beta1 = 0 
orig_slope <- coef(fit_orig)["log_medv"]
boot_slopes_centered <- boot_slopes - mean(boot_slopes)
boot_p_value <- mean(abs(boot_slopes_centered) >= abs(orig_slope))

# comparison table
comparison_table <- data.frame(
  Method = c("Classical OLS", "Bootstrap (Percentile)"),
  Lower_Bound = c(classical_ci[1], boot_ci[1]),
  Upper_Bound = c(classical_ci[2], boot_ci[2]),
  P_Value = c(classical_p, boot_p_value)
)
print("--- Comparison of Methods ---")
print(comparison_table)

# visualization of bootstrap dist
df_slopes <- data.frame(Slope = boot_slopes)
ggplot(df_slopes, aes(x = Slope)) +
  geom_histogram(bins = 30, fill = "orchid", color = "white", alpha = 0.7) +
  geom_vline(xintercept = orig_slope, color = "red", size = 1) +
  geom_vline(xintercept = boot_ci[1], color = "blue", linetype = "dashed") +
  geom_vline(xintercept = boot_ci[2], color = "blue", linetype = "dashed") +
  labs(title = "Bootstrap Distribution of Slope (beta1)",
       subtitle = "Red = Point Estimate, Blue = 95% Bootstrap CI",
       x = "Slope Coefficient (log_medv)", y = "Frequency") +
  theme_minimal()

#residual diagnostics
df_diag <- data.frame(Fitted = fitted(fit_orig), Residuals = resid(fit_orig))

# resid vs fitted plot (heteroskedasticity)
ggplot(df_diag, aes(x = Fitted, y = Residuals)) +
  geom_point(alpha = 0.5, color = "steelblue") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_smooth(method = "loess", formula = y ~ x, color = "darkred", se = FALSE) +
  labs(title = "Residuals vs Fitted", x = "Fitted Values", y = "Residuals") +
  theme_minimal()

# Q-Q plot (normality)
ggplot(df_diag, aes(sample = Residuals)) +
  stat_qq(alpha = 0.5, color = "darkgreen") +
  stat_qq_line(color = "red") +
  labs(title = "Normal Q-Q Plot", x = "Theoretical Quantiles", y = "Sample Quantiles") +
  theme_minimal()
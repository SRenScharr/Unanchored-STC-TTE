# Performance metrics for STC TTE simulation.

# Function 6: performance summary
output_fun <- function(final_result, M) {
  bias <- mean(final_result[, 2] - final_result[, 1])
  bias_mcse <- sqrt(1 / (M * (M - 1)) * sum((final_result[, 2] - mean(final_result[, 2])) ^ 2))

  mse <- mean((final_result[, 2] - final_result[, 1]) ^ 2)
  mse_mcse <- sqrt(sum((((final_result[, 2] - final_result[, 1]) ^ 2) - mse) ^ 2) / (M * (M - 1)))

  emp_se <- sd(final_result[, 2])
  emp_se_mcse <- emp_se / sqrt(2 * (M - 1))

  mod_se <- sqrt(mean(final_result[, 3] ^ 2))
  mod_se_mcse <- sqrt(var(final_result[, 3] ^ 2) / (4 * M * mod_se ^ 2))

  coverage <- mean(final_result[, 4])
  coverage_mcse <- sqrt(coverage * (1 - coverage) / M)

  c(bias = bias,
    bias_mcse = bias_mcse,
    mse = mse,
    mse_mcse = mse_mcse,
    emp_se = emp_se,
    emp_se_mcse = emp_se_mcse,
    mod_se = mod_se,
    mod_se_mcse = mod_se_mcse,
    coverage = coverage,
    coverage_mcse = coverage_mcse)
}

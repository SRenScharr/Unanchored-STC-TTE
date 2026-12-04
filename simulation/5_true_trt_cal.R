rm(list = ls())
set.seed(12345)

args_file <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_file, value = TRUE)
if (length(file_arg) > 0) {
  script_dir_run <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  script_dir_run <- getwd()
}
setwd(script_dir_run)

source("0_simulation_parameters.R")
source("1_All_functions.R")

set.seed(2000000)
pop_truth <- cov_sim_copula(
  N = N_pop,
  summ.X = summ_X_pop2,
  cor_mat = cor_mat_pop2,
  covariates = covariates,
  con_ind = con_ind,
  bin_ind = bin_ind
)

truth_result_fixed <- calculate_truth_counterfactual(
  pop_cov = pop_truth,
  b.coef = beta_main,
  b.trt = beta_trt_x,
  weib.shape = weib_shape,
  weib.scale = weib_scale,
  cens_max = cens_max,
  admin_cens_time = admin_cens_trial2,
  outcome_time = outcome_time
)

fixed_truth_summary <- data.frame(
  hr_true = as.numeric(truth_result_fixed$hr_true),
  hr_ci_lower = as.numeric(truth_result_fixed$hr_true_ci[1]),
  hr_ci_upper = as.numeric(truth_result_fixed$hr_true_ci[2]),
  rmst_diff = as.numeric(truth_result_fixed$rmst_diff),
  surv_diff = as.numeric(truth_result_fixed$surv_diff),
  event_rate_ctrl = as.numeric(truth_result_fixed$event_rate_control),
  event_rate_trt = as.numeric(truth_result_fixed$event_rate_treated)
)

write.csv(
  fixed_truth_summary,
  file = file.path(output_dir, "fixed_truth_summary.csv"),
  row.names = FALSE
)

print(fixed_truth_summary)

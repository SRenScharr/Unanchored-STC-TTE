# Default parameters for STC TTE simulation.


nsim <- 1000
N_pop <- 1000000
n_truth_km <- 100000
n_trial <- as.integer(Sys.getenv("STC_N_TRIAL", unset = "200"))
n_time_point_trial2 <- 30
n_boot_stc <- as.integer(Sys.getenv("STC_N_BOOT", unset = "1000"))
use_bootstrap_se <- as.logical(Sys.getenv("STC_USE_BOOTSTRAP_SE", unset = "TRUE"))
outcome_time <- 3
weib_shape <- 1.5 # increasing hazard over time
weib_scale <- 0.1
cens_max <- 100 # uniform censoring for the IPD trial only
cens_max_trial1 <- cens_max
cens_max_trial2 <- Inf # no uniform censoring for the AgD trial
admin_cens_trial1 <- 3
admin_cens_trial2 <- 3
time_pred_source <- "ipd"
time_pred_grid <- "km"

covariates <- c("x1", "x2", "x3")
con_ind <- 1
bin_ind <- c(2, 3)

summ_X_pop1 <- rbind(
  c(0.0, 0.45, 0.65),
  c(1.0, NA, NA)
)
colnames(summ_X_pop1) <- covariates

cor_mat <- matrix(c(1.0,  0.5,  0.5,
                    0.5,  1.0,  0.5,
                    0.5,  0.5,  1.0), nrow = 3, ncol = 3)

cor_mat_pop2 <- cor_mat

summ_X_pop2 <- rbind(
  c(0.21, 0.35, 0.55),
  c(sqrt(1.5), NA, NA)
)
colnames(summ_X_pop2) <- covariates

beta_main_cov <- c(0.5, -0.3, 0.2)
names(beta_main_cov) <- covariates
beta_main <- c(beta_main_cov, trt = -0.4)

# ! One effect modifier: treatment-by-x1 only.
beta_trt_x <- c(x1 = -0.3)

script_dir <- getwd()
output_label <- Sys.getenv(
  "STC_OUTPUT_LABEL",
  unset = ifelse(use_bootstrap_se, paste0("boot", n_boot_stc), "no_boot")
)
output_root <- Sys.getenv("STC_OUTPUT_ROOT", unset = file.path(script_dir, "results"))
output_dir <- file.path(output_root, output_label)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

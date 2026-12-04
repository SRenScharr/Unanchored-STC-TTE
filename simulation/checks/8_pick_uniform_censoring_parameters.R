# picked as 28
# cens_max_trial1 <- 28

rm(list = ls())
set.seed(12345)

args_file <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_file, value = TRUE)
if (length(file_arg) > 0) {
  script_dir_run <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  script_dir_run <- getwd()
}

stc_dir <- if (basename(script_dir_run) == "checks") {
  dirname(script_dir_run)
} else {
  script_dir_run
}
setwd(stc_dir)

source(file.path(stc_dir, "0_simulation_parameters.R"))
source(file.path(stc_dir, "1_All_functions.R"))

target_uniform_censor_pct <- as.numeric(Sys.getenv("STC_CENSOR_TARGET_PCT", unset = "20"))
n_rep <- as.integer(Sys.getenv("STC_CENSOR_REPS", unset = "100"))
n_per_trial <- as.integer(Sys.getenv("STC_CENSOR_N_TRIAL", unset = as.character(n_trial)))
n_pop_check <- as.integer(Sys.getenv("STC_CENSOR_N_POP", unset = "10000"))

cens_max_grid <- as.numeric(strsplit(
  Sys.getenv("STC_CENSOR_MAX_GRID", unset = "8,10,12,15,20,25,26,27,28,29,30,31,32,40,60,80,100,150"),
  ","
)[[1]])

censor_output_dir <- file.path(stc_dir, "results", "uniform_censoring_calibration")
dir.create(censor_output_dir, recursive = TRUE, showWarnings = FALSE)

simulate_censoring_once <- function(cens_max_candidate, rep_id) {
  set.seed(8000000 + round(cens_max_candidate * 100) + rep_id)

  pop_cov1 <- cov_sim_copula(
    N = n_pop_check,
    summ.X = summ_X_pop1,
    cor_mat = cor_mat,
    covariates = covariates,
    con_ind = con_ind,
    bin_ind = bin_ind
  )

  pop_trial1 <- pop_cov1[sample(seq_len(n_pop_check), size = n_per_trial, replace = FALSE), ]

  ipd_trial1 <- IPD_sim(
    mycov = pop_trial1,
    treat_vec = rep(1, nrow(pop_trial1)),
    b.coef = beta_main,
    b.trt = beta_trt_x,
    weib.shape = weib_shape,
    weib.scale = weib_scale,
    cens_max = cens_max_candidate
  )

  before_admin <- ipd_trial1
  after_admin <- apply_admin_censoring(ipd_trial1, admin_cens_trial1)

  data.frame(
    rep = rep_id,
    cens_max = cens_max_candidate,
    uniform_censor_pct = mean(before_admin$censor_time < before_admin$event_time) * 100,
    admin_censor_pct = mean(before_admin$event_time > admin_cens_trial1) * 100,
    total_censor_pct_after_admin = mean(after_admin$status == 0) * 100,
    event_pct_after_admin = mean(after_admin$status == 1) * 100
  )
}

rep_results <- do.call(
  rbind,
  lapply(cens_max_grid, function(cens_max_candidate) {
    do.call(
      rbind,
      lapply(seq_len(n_rep), function(rep_id) {
        simulate_censoring_once(cens_max_candidate, rep_id)
      })
    )
  })
)

candidate_summary <- aggregate(
  rep_results[, c("uniform_censor_pct", "admin_censor_pct",
                  "total_censor_pct_after_admin", "event_pct_after_admin")],
  by = list(cens_max = rep_results$cens_max),
  FUN = function(x) c(mean = mean(x, na.rm = TRUE),
                      sd = sd(x, na.rm = TRUE),
                      median = median(x, na.rm = TRUE))
)
candidate_summary <- do.call(data.frame, candidate_summary)
names(candidate_summary) <- gsub("\\.", "_", names(candidate_summary))

candidate_summary$distance_to_target <- abs(
  candidate_summary$uniform_censor_pct_mean - target_uniform_censor_pct
)
candidate_summary <- candidate_summary[order(candidate_summary$distance_to_target), ]

recommended <- candidate_summary[1, ]

write.csv(rep_results,
          file.path(censor_output_dir, "censoring_by_replicate.csv"),
          row.names = FALSE)
write.csv(candidate_summary,
          file.path(censor_output_dir, "censoring_candidate_summary.csv"),
          row.names = FALSE)
write.csv(recommended,
          file.path(censor_output_dir, "recommended_uniform_censoring_parameter.csv"),
          row.names = FALSE)

print(candidate_summary)
message(
  "Recommended 20% uniform-censoring candidate: cens_max = ", recommended$cens_max,
  ", mean uniform censoring = ", round(recommended$uniform_censor_pct_mean, 1),
  "%. Outputs saved to: ", censor_output_dir
)



### best candidate
# summ_X_pop2 <- rbind(
#   c(1.10, 0.45, 0.65),
#   c(sqrt(1.5), NA, NA)
# )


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

target_ess <- as.numeric(Sys.getenv("STC_OVERLAP_TARGET_ESS", unset = "50"))
n_rep <- as.integer(Sys.getenv("STC_OVERLAP_REPS", unset = "20"))
n_per_trial <- as.integer(Sys.getenv("STC_OVERLAP_N_TRIAL", unset = as.character(n_trial)))

overlap_output_dir <- file.path(stc_dir, "results", "overlap_calibration")
dir.create(overlap_output_dir, recursive = TRUE, showWarnings = FALSE)

fixed_cor_mat <- matrix(
  c(1.0, 0.5, 0.5,
    0.5, 1.0, 0.5,
    0.5, 0.5, 1.0),
  nrow = 3,
  ncol = 3,
  dimnames = list(covariates, covariates)
)

make_summary_matrix <- function(x1_mean, x2_prob, x3_prob, x1_sd = summ_X_pop2[2, "x1"]) {
  summ <- rbind(
    c(x1_mean, x2_prob, x3_prob),
    c(x1_sd, NA, NA)
  )
  colnames(summ) <- covariates
  summ
}

candidate_grid <- expand.grid(
  x1_mean = as.numeric(strsplit(Sys.getenv("STC_OVERLAP_X1_GRID", unset = "0.21,0.5,0.8,1.1,1.4"), ",")[[1]]),
  x2_prob = as.numeric(strsplit(Sys.getenv("STC_OVERLAP_X2_GRID", unset = "0.10,0.20,0.30,0.35,0.45"), ",")[[1]]),
  x3_prob = as.numeric(strsplit(Sys.getenv("STC_OVERLAP_X3_GRID", unset = "0.20,0.35,0.45,0.55,0.65"), ",")[[1]])
)

# Keep the current good-overlap setting in the output for reference.
candidate_grid <- unique(rbind(
  data.frame(
    x1_mean = summ_X_pop2[1, "x1"],
    x2_prob = summ_X_pop2[1, "x2"],
    x3_prob = summ_X_pop2[1, "x3"]
  ),
  candidate_grid
))

replicate_ess <- function(candidate_id, x1_mean, x2_prob, x3_prob) {
  summ_pop2_candidate <- make_summary_matrix(x1_mean, x2_prob, x3_prob)
  rep_results <- vector("list", n_rep)

  for (rep_id in seq_len(n_rep)) {
    set.seed(7000000 + candidate_id * 1000 + rep_id)

    ipd_cov <- cov_sim_copula(
      N = n_per_trial,
      summ.X = summ_X_pop1,
      cor_mat = fixed_cor_mat,
      covariates = covariates,
      con_ind = con_ind,
      bin_ind = bin_ind
    )

    target_cov <- cov_sim_copula(
      N = n_per_trial,
      summ.X = summ_pop2_candidate,
      cor_mat = fixed_cor_mat,
      covariates = covariates,
      con_ind = con_ind,
      bin_ind = bin_ind
    )

    ess_result <- tryCatch(
      calculate_maic_ess(
        ipd_cov = ipd_cov,
        target_cov = target_cov,
        measured_cov = covariates
      ),
      error = function(e) NULL
    )

    rep_results[[rep_id]] <- data.frame(
      candidate_id = candidate_id,
      rep = rep_id,
      x1_mean = x1_mean,
      x2_prob = x2_prob,
      x3_prob = x3_prob,
      ess = if (is.null(ess_result)) NA_real_ else as.numeric(ess_result$ess),
      ess_percent = if (is.null(ess_result)) NA_real_ else as.numeric(ess_result$ess_percent),
      convergence = if (is.null(ess_result)) NA_integer_ else as.integer(ess_result$convergence)
    )
  }

  do.call(rbind, rep_results)
}

all_rep_results <- do.call(
  rbind,
  lapply(seq_len(nrow(candidate_grid)), function(i) {
    replicate_ess(
      candidate_id = i,
      x1_mean = candidate_grid$x1_mean[i],
      x2_prob = candidate_grid$x2_prob[i],
      x3_prob = candidate_grid$x3_prob[i]
    )
  })
)

candidate_summary <- aggregate(
  all_rep_results[, c("ess", "ess_percent")],
  by = list(
    candidate_id = all_rep_results$candidate_id,
    x1_mean = all_rep_results$x1_mean,
    x2_prob = all_rep_results$x2_prob,
    x3_prob = all_rep_results$x3_prob
  ),
  FUN = function(x) c(mean = mean(x, na.rm = TRUE),
                      sd = sd(x, na.rm = TRUE),
                      median = median(x, na.rm = TRUE))
)
candidate_summary <- do.call(data.frame, candidate_summary)
names(candidate_summary) <- gsub("\\.", "_", names(candidate_summary))

candidate_summary$distance_to_target <- abs(candidate_summary$ess_mean - target_ess)
candidate_summary <- candidate_summary[order(candidate_summary$distance_to_target), ]

recommended <- candidate_summary[1, ]

write.csv(all_rep_results,
          file.path(overlap_output_dir, "ess_by_replicate.csv"),
          row.names = FALSE)
write.csv(candidate_summary,
          file.path(overlap_output_dir, "ess_candidate_summary.csv"),
          row.names = FALSE)
write.csv(recommended,
          file.path(overlap_output_dir, "recommended_bad_overlap_parameters.csv"),
          row.names = FALSE)

print(head(candidate_summary, 20))
message(
  "Recommended bad-overlap candidate: x1_mean = ", recommended$x1_mean,
  ", x2_prob = ", recommended$x2_prob,
  ", x3_prob = ", recommended$x3_prob,
  ", mean ESS = ", round(recommended$ess_mean, 1),
  ". Outputs saved to: ", overlap_output_dir
)


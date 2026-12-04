# Save CSVs, one KM plot, and performance summaries.

save_simulation_outputs <- function(results_list,
                                    truth_result_fixed,
                                    stc_results,
                                    truth_results,
                                    bias_results,
                                    censoring_summary,
                                    overlap_results,
                                    unadjusted_results) {
  all_trial1 <- do.call(rbind, lapply(results_list, function(x) x$ipd_trial1))
  all_trial2 <- do.call(rbind, lapply(results_list, function(x) x$ipd_trial2))

  km_plot_df <- rbind(
    data.frame(time = all_trial1$time, status = all_trial1$status,
               arm = "Trial 1 Treated", stringsAsFactors = FALSE),
    data.frame(time = all_trial2$time, status = all_trial2$status,
               arm = "Trial 2 Control", stringsAsFactors = FALSE)
  )
  km_plot_df$arm <- factor(km_plot_df$arm, levels = c("Trial 2 Control", "Trial 1 Treated"))
  km_fit <- survfit(Surv(time, status) ~ arm, data = km_plot_df)

  png(filename = file.path(output_dir, "km_curve_trial1_treated_vs_trial2_control.png"),
      width = 1200, height = 900, res = 150)
  plot(km_fit,
       col = c("#1f77b4", "#d62728"),
       lwd = 3,
       conf.int = FALSE,
       xlab = "Time",
       ylab = "Survival Probability",
       xlim = c(0, outcome_time),
       main = sprintf("Pooled KM Curves Across %d Simulations", nsim))
  legend("bottomleft",
         legend = levels(km_plot_df$arm),
         col = c("#1f77b4", "#d62728"),
         lwd = 3,
         bty = "n")
  grid()
  dev.off()

  if (is.logical(con_ind)) con_ind <- which(con_ind)
  if (is.logical(bin_ind)) bin_ind <- which(bin_ind)
  con_cov <- covariates[con_ind]
  bin_cov <- covariates[bin_ind]

  summary_step4 <- data.frame(
    trial = c("Trial 1", "Trial 2"),
    participants_per_simulation = c(n_trial, n_trial),
    pooled_participants = c(nrow(all_trial1), nrow(all_trial2)),
    total_participants = c(nrow(all_trial1), nrow(all_trial2)),
    events = c(sum(all_trial1$status), sum(all_trial2$status)),
    censor_rate_percent = c(mean(all_trial1$status == 0) * 100,
                            mean(all_trial2$status == 0) * 100),
    control_n = c(sum(all_trial1$treat == 0), NA),
    treated_n = c(sum(all_trial1$treat == 1), NA),
    stringsAsFactors = FALSE
  )

  for (nm in con_cov) {
    summary_step4[[paste0("mean_", nm)]] <- c(mean(all_trial1[[nm]]), mean(all_trial2[[nm]]))
  }
  for (nm in bin_cov) {
    summary_step4[[paste0("prop_", nm)]] <- c(mean(all_trial1[[nm]]), mean(all_trial2[[nm]]))
  }

  fixed_truth_summary <- data.frame(
    hr_true = as.numeric(truth_result_fixed$hr_true),
    hr_ci_lower = as.numeric(truth_result_fixed$hr_true_ci[1]),
    hr_ci_upper = as.numeric(truth_result_fixed$hr_true_ci[2]),
    rmst_diff = as.numeric(truth_result_fixed$rmst_diff),
    surv_diff = as.numeric(truth_result_fixed$surv_diff),
    event_rate_ctrl = as.numeric(truth_result_fixed$event_rate_control),
    event_rate_trt = as.numeric(truth_result_fixed$event_rate_treated)
  )

  write.csv(summary_step4, file.path(output_dir, "summary_metrics.csv"), row.names = FALSE)
  write.csv(stc_results, file.path(output_dir, "stc_results.csv"), row.names = FALSE)
  write.csv(fixed_truth_summary, file.path(output_dir, "fixed_truth_summary.csv"), row.names = FALSE)
  write.csv(bias_results, file.path(output_dir, "bias_results.csv"), row.names = FALSE)
  write.csv(censoring_summary, file.path(output_dir, "censoring_summary.csv"), row.names = FALSE)
  write.csv(overlap_results, file.path(output_dir, "overlap_ess_results.csv"), row.names = FALSE)
  write.csv(unadjusted_results, file.path(output_dir, "unadjusted_results.csv"), row.names = FALSE)

  per_sim_metrics <- merge(truth_results, stc_results, by = "sim", all = TRUE,
                           suffixes = c("_true", "_stc"))
  per_sim_metrics <- merge(per_sim_metrics, bias_results, by = "sim", all = TRUE)
  per_sim_metrics <- merge(per_sim_metrics, overlap_results, by = "sim", all = TRUE)
  per_sim_metrics <- merge(per_sim_metrics, unadjusted_results, by = "sim", all = TRUE)

  per_sim_metrics$hr_bias_unadj <- per_sim_metrics$hr_unadj - per_sim_metrics$hr_true
  per_sim_metrics$rmst_bias_unadj <- per_sim_metrics$rmst_unadj - per_sim_metrics$rmst_diff_true
  per_sim_metrics$surv_bias_unadj <- per_sim_metrics$surv_unadj - per_sim_metrics$surv_diff_true

  write.csv(per_sim_metrics, file.path(output_dir, "per_simulation_metrics.csv"), row.names = FALSE)
  write.csv(per_sim_metrics, file.path(output_dir, "results_comparison.csv"), row.names = FALSE)

  if (nrow(stc_results) == 0 || nrow(truth_results) == 0) return(invisible(NULL))

  stc_final_hr <- cbind(
    truth_results$hr_true,
    stc_results$hr_est,
    (stc_results$hr_ci_upper - stc_results$hr_ci_lower) / (2 * 1.96),
    as.numeric(truth_results$hr_true >= stc_results$hr_ci_lower &
                 truth_results$hr_true <= stc_results$hr_ci_upper)
  )
  stc_final_rmst <- cbind(
    truth_results$rmst_diff,
    stc_results$rmst_diff,
    (stc_results$rmst_ci_upper - stc_results$rmst_ci_lower) / (2 * 1.96),
    as.numeric(truth_results$rmst_diff >= stc_results$rmst_ci_lower &
                 truth_results$rmst_diff <= stc_results$rmst_ci_upper)
  )
  stc_final_surv <- cbind(
    truth_results$surv_diff,
    stc_results$surv_diff,
    (stc_results$surv_ci_upper - stc_results$surv_ci_lower) / (2 * 1.96),
    as.numeric(truth_results$surv_diff >= stc_results$surv_ci_lower &
                 truth_results$surv_diff <= stc_results$surv_ci_upper)
  )

  perf_stc <- rbind(
    c(endpoint = "HR", output_fun(stc_final_hr, nrow(stc_final_hr))),
    c(endpoint = "RMST_diff", output_fun(stc_final_rmst, nrow(stc_final_rmst))),
    c(endpoint = "Survival_diff", output_fun(stc_final_surv, nrow(stc_final_surv)))
  )
  perf_stc <- as.data.frame(perf_stc, stringsAsFactors = FALSE)
  for (j in 2:ncol(perf_stc)) perf_stc[[j]] <- as.numeric(perf_stc[[j]])
  write.csv(perf_stc, file.path(output_dir, "performance_metrics.csv"), row.names = FALSE)

  if (nrow(unadjusted_results) == 0) return(invisible(NULL))

  unadj_final_hr <- cbind(
    truth_results$hr_true,
    unadjusted_results$hr_unadj,
    (unadjusted_results$hr_unadj_ci_upper - unadjusted_results$hr_unadj_ci_lower) / (2 * 1.96),
    unadjusted_results$hr_unadj_coverage
  )
  unadj_final_rmst <- cbind(
    truth_results$rmst_diff,
    unadjusted_results$rmst_unadj,
    (unadjusted_results$rmst_unadj_ci_upper - unadjusted_results$rmst_unadj_ci_lower) / (2 * 1.96),
    unadjusted_results$rmst_unadj_coverage
  )
  unadj_final_surv <- cbind(
    truth_results$surv_diff,
    unadjusted_results$surv_unadj,
    (unadjusted_results$surv_unadj_ci_upper - unadjusted_results$surv_unadj_ci_lower) / (2 * 1.96),
    unadjusted_results$surv_unadj_coverage
  )

  perf_unadj <- rbind(
    c(endpoint = "HR", output_fun(unadj_final_hr, nrow(unadj_final_hr))),
    c(endpoint = "RMST_diff", output_fun(unadj_final_rmst, nrow(unadj_final_rmst))),
    c(endpoint = "Survival_diff", output_fun(unadj_final_surv, nrow(unadj_final_surv)))
  )
  perf_unadj <- as.data.frame(perf_unadj, stringsAsFactors = FALSE)
  for (j in 2:ncol(perf_unadj)) perf_unadj[[j]] <- as.numeric(perf_unadj[[j]])

  write.csv(perf_unadj, file.path(output_dir, "unadjusted_metrics.csv"), row.names = FALSE)
  write.csv(
    rbind(cbind(method = "STC", perf_stc),
          cbind(method = "Unadjusted", perf_unadj)),
    file.path(output_dir, "performance_metrics_all_methods.csv"),
    row.names = FALSE
  )

  invisible(NULL)
}

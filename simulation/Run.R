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
source("2_STC.R")
source("3_Output_functions.R")
source("4_Save_results.R")

parse_scenario_value <- function(x) {
  if (is.na(x) || x == "NA") {
    return(NA)
  }
  if (x == "Inf") {
    return(Inf)
  }
  if (x == "-Inf") {
    return(-Inf)
  }

  numeric_x <- suppressWarnings(as.numeric(x))
  if (!is.na(numeric_x)) {
    return(numeric_x)
  }

  if (grepl("[()*/^]", x)) {
    return(tryCatch(eval(parse(text = x)), error = function(e) x))
  }

  x
}

apply_stc_scenario <- function(scenario_id,
                               scenario_file = "model_input.csv") {
  scenario_input <- read.csv(
    scenario_file,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  scenario_id <- as.character(scenario_id)
  if (!scenario_id %in% colnames(scenario_input)) {
    stop("Scenario ", scenario_id, " not found in ", scenario_file)
  }

  scenario <- scenario_input[[scenario_id]]
  names(scenario) <- rownames(scenario_input)
  get_value <- function(name, default) {
    if (name %in% names(scenario)) {
      return(parse_scenario_value(scenario[[name]]))
    }
    default
  }

  n_trial <<- as.integer(get_value("N", n_trial))
  cens_max_trial1 <<- get_value("cens_max_trial1", cens_max_trial1)
  cens_max_trial2 <<- get_value("cens_max_trial2", cens_max_trial2)
  cens_max <<- cens_max_trial1
  admin_cens_trial1 <<- get_value("admin_cens_trial1", admin_cens_trial1)
  admin_cens_trial2 <<- get_value("admin_cens_trial2", admin_cens_trial2)
  time_pred_source <<- get_value("time_pred_source", "agd")
  time_pred_grid <<- get_value("time_pred_grid", "equal")

  summ_X_pop1 <<- rbind(
    c(get_value("x1_mean_IPD", summ_X_pop1[1, "x1"]),
      get_value("x2_prob_IPD", summ_X_pop1[1, "x2"]),
      get_value("x3_prob_IPD", summ_X_pop1[1, "x3"])),
    c(get_value("x1_sd_IPD", summ_X_pop1[2, "x1"]), NA, NA)
  )
  colnames(summ_X_pop1) <<- covariates

  summ_X_pop2 <<- rbind(
    c(get_value("x1_mean_AgD", summ_X_pop2[1, "x1"]),
      get_value("x2_prob_AgD", summ_X_pop2[1, "x2"]),
      get_value("x3_prob_AgD", summ_X_pop2[1, "x3"])),
    c(get_value("x1_sd_AgD", summ_X_pop2[2, "x1"]), NA, NA)
  )
  colnames(summ_X_pop2) <<- covariates

  beta_main_cov <<- c(
    x1 = as.numeric(get_value("beta_x1", beta_main["x1"])),
    x2 = as.numeric(get_value("beta_x2", beta_main["x2"])),
    x3 = as.numeric(get_value("beta_x3", beta_main["x3"]))
  )
  beta_main <<- c(beta_main_cov, trt = as.numeric(get_value("beta_trt", beta_main["trt"])))
  beta_trt_x <<- c(x1 = as.numeric(get_value("beta_trt_x1", beta_trt_x["x1"])))

  weib_shape <<- get_value("weib_shape", weib_shape)
  weib_scale <<- get_value("weib_scale", weib_scale)

  scenario_label <<- if ("scenario_label" %in% names(scenario)) {
    scenario[["scenario_label"]]
  } else {
    paste0("N", n_trial, "_x1AgD", summ_X_pop2[1, "x1"],
           "_x2AgD", summ_X_pop2[1, "x2"],
           "_x3AgD", summ_X_pop2[1, "x3"],
           "_cens", cens_max_trial1,
           "_admin", admin_cens_trial1, "_", admin_cens_trial2,
           "_time", time_pred_source, "_", time_pred_grid)
  }
  output_dir <<- file.path(output_root, output_label, paste0("scenario_", scenario_id, "_", scenario_label))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  message("Running scenario ", scenario_id, ": ", scenario_label)
}

make_prediction_times <- function(ipd_trial1, agd_trial2, time_pred_source, time_pred_grid) {
  time_pred_source <- match.arg(time_pred_source, c("agd", "ipd"))
  time_pred_grid <- match.arg(time_pred_grid, c("equal", "km"))

  if (time_pred_source == "agd") {
    source_times <- agd_trial2$time
  } else {
    source_times <- ipd_trial1$time
  }

  max_time <- max(source_times, na.rm = TRUE)
  if (time_pred_grid == "km") {
    time_pred <- sort(unique(c(0, source_times[source_times <= max_time])))
  } else {
    time_pred <- seq(0, max_time, length.out = nrow(agd_trial2))
  }

  unique(time_pred[is.finite(time_pred)])
}

trailing_args <- commandArgs(trailingOnly = TRUE)
scenario_arg <- grep("^--scenario=", trailing_args, value = TRUE)
scenario_id <- Sys.getenv("STC_SCENARIO_ID", unset = "")
if (length(scenario_arg) > 0) {
  scenario_id <- sub("^--scenario=", "", scenario_arg[1])
}

if (nzchar(scenario_id)) {
  apply_stc_scenario(scenario_id)
}

# 3 MAIN SIMULATION LOOP
##########################################################################

results_list <- list()
stc_results <- data.frame()
truth_results <- data.frame()
bias_results <- data.frame()
censoring_summary <- data.frame()
overlap_results <- data.frame()
unadjusted_results <- data.frame()

##########################################################################
# Calculate ground truth once using counterfactual approach
##########################################################################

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

for (v in 1:nsim) {
  set.seed(1000000 + v)

  # Step 1: Generate Population 1 for Trial 1
  pop_cov1 <- cov_sim_copula(
    N = N_pop,
    summ.X = summ_X_pop1,
    cor_mat = cor_mat,
    covariates = covariates,
    con_ind = con_ind,
    bin_ind = bin_ind
  )

  # Step 2: Generate Population 2 for Trial 2 (with different correlation)
  pop_cov2 <- cov_sim_copula(
    N = N_pop,
    summ.X = summ_X_pop2,
    cor_mat = cor_mat_pop2,
    covariates = covariates,
    con_ind = con_ind,
    bin_ind = bin_ind
  )

  # Step 3: Select Trial 1 (simple random sample from Population 1)
  pop_trial1 <- pop_cov1[sample(1:N_pop, size = n_trial, replace = FALSE), ]

  # Step 4: Select Trial 2 (simple random sample from Population 2)
  pop_trial2 <- pop_cov2[sample(1:N_pop, size = n_trial, replace = FALSE), ]

  ess_result <- tryCatch({
    calculate_maic_ess(
      ipd_cov = pop_trial1,
      target_cov = pop_trial2,
      measured_cov = covariates
    )
  }, error = function(e) {
    warning(sprintf("ESS failed in simulation %d: %s", v, e$message))
    NULL
  })

  if (!is.null(ess_result)) {
    overlap_results <- rbind(overlap_results, data.frame(
      sim = v,
      maic_ess = as.numeric(ess_result$ess),
      maic_ess_percent = as.numeric(ess_result$ess_percent),
      weight_min = as.numeric(ess_result$weight_min),
      weight_q25 = as.numeric(ess_result$weight_q25),
      weight_median = as.numeric(ess_result$weight_median),
      weight_q75 = as.numeric(ess_result$weight_q75),
      weight_max = as.numeric(ess_result$weight_max),
      convergence = as.integer(ess_result$convergence)
    ))
  }

  # Step 5: all treated in Trial 1 and simulate TTE
  trial1_treat <- rep(1, nrow(pop_trial1)) # all treated

  ipd_trial1 <- IPD_sim(
    mycov = pop_trial1,
    treat_vec = trial1_treat,
    b.coef = beta_main,
    b.trt = beta_trt_x,
    weib.shape = weib_shape,
    weib.scale = weib_scale,
    cens_max = cens_max_trial1
  )

  # Step 6: Simulate TTE for Trial 2 (control arm)
  ipd_trial2 <- IPD_sim(
    mycov = pop_trial2,
    treat_vec = rep(0, nrow(pop_trial2)), # control only
    b.coef = beta_main,
    b.trt = beta_trt_x,
    weib.shape = weib_shape,
    weib.scale = weib_scale,
    cens_max = cens_max_trial2
  )

  # Step 6b: Apply administrative censoring to both trials
  ipd_trial1 <- apply_admin_censoring(ipd_trial1, admin_cens_trial1)
  ipd_trial2 <- apply_admin_censoring(ipd_trial2, admin_cens_trial2)

  censoring_summary <- rbind(censoring_summary, data.frame(
    sim = v,
    trial1_event_time_gt_admin = mean(ipd_trial1$event_time > admin_cens_trial1),
    trial1_random_censor_before_event = mean(ipd_trial1$censor_time < ipd_trial1$event_time),
    trial1_total_censor_rate = mean(ipd_trial1$status == 0),
    trial2_event_time_gt_admin = mean(ipd_trial2$event_time > admin_cens_trial2),
    trial2_random_censor_before_event = mean(ipd_trial2$censor_time < ipd_trial2$event_time),
    trial2_total_censor_rate = mean(ipd_trial2$status == 0)
  ))

  # Step 7: Aggregate Trial 2 as published study
  agd_trial2 <- aggregate_trial2_km(ipd_trial2)

  # Step 8: Conduct STC (transportability: use pop1 correlation)
  # Guyot-style reconstruction uses a KM-like prediction curve up to the selected follow-up horizon.
  time_pred <- make_prediction_times(ipd_trial1, agd_trial2, time_pred_source, time_pred_grid)

  cor_trial1_est <- cor(ipd_trial1[, covariates])
  stc_result <- tryCatch({
    conduct_stc_tte(
      ipd_trial1,
      agd_trial2,
      time_pred,
      cor_trial1_est,
      outcome_time,
      n_boot_stc = n_boot_stc,
      use_bootstrap_se = use_bootstrap_se
    )
  }, error = function(e) {
    warning(sprintf("STC failed in simulation %d: %s", v, e$message))
    NULL
  })

  if (!is.null(stc_result)) {
    stc_results <- rbind(stc_results, data.frame(
      sim = v,
      hr_est = as.numeric(stc_result$hr_est),
      hr_ci_lower = as.numeric(stc_result$hr_ci[1]),
      hr_ci_upper = as.numeric(stc_result$hr_ci[2]),
      rmst_diff = as.numeric(stc_result$rmst_diff),
      rmst_se_original = as.numeric(stc_result$rmst_diff_se_original),
      rmst_se_boot = as.numeric(stc_result$rmst_diff_se_boot),
      rmst_ci_lower = as.numeric(stc_result$rmst_diff_ci[1]),
      rmst_ci_upper = as.numeric(stc_result$rmst_diff_ci[2]),
      surv_diff = as.numeric(stc_result$surv_diff),
      surv_se_original = as.numeric(stc_result$surv_diff_se_original),
      surv_se_boot = as.numeric(stc_result$surv_diff_se_boot),
      surv_ci_lower = as.numeric(stc_result$surv_diff_ci[1]),
      surv_ci_upper = as.numeric(stc_result$surv_diff_ci[2])
    ))
  }

  # Save data
  results_list[[v]] <- list(
    ipd_trial1 = ipd_trial1,
    ipd_trial2 = ipd_trial2,
    agd_trial2 = agd_trial2
  )

  # Raw per-simulation datasets are kept in memory only; only measurement CSVs are exported.

  # Step 9: Reuse fixed ground truth
  truth_result <- truth_result_fixed

  truth_results <- rbind(truth_results, data.frame(
    sim = v,
    hr_true = as.numeric(truth_result$hr_true),
    hr_ci_lower = as.numeric(truth_result$hr_true_ci[1]),
    hr_ci_upper = as.numeric(truth_result$hr_true_ci[2]),
    rmst_diff = as.numeric(truth_result$rmst_diff),
    surv_diff = as.numeric(truth_result$surv_diff),
    event_rate_ctrl = as.numeric(truth_result$event_rate_control),
    event_rate_trt = as.numeric(truth_result$event_rate_treated)
  ))

  # Step 10: Calculate bias (STC - Truth) and additional metrics
  if (!is.null(stc_result)) {
    # Coverage: does CI contain the true value?
    hr_coverage <- ifelse(
      as.numeric(truth_result$hr_true) >= stc_result$hr_ci[1] &
      as.numeric(truth_result$hr_true) <= stc_result$hr_ci[2], 1, 0
    )
    rmst_coverage <- ifelse(
      as.numeric(truth_result$rmst_diff) >= stc_result$rmst_diff_ci[1] &
      as.numeric(truth_result$rmst_diff) <= stc_result$rmst_diff_ci[2], 1, 0
    )
    surv_coverage <- ifelse(
      as.numeric(truth_result$surv_diff) >= stc_result$surv_diff_ci[1] &
      as.numeric(truth_result$surv_diff) <= stc_result$surv_diff_ci[2], 1, 0
    )

    # Bias
    hr_bias <- as.numeric(stc_result$hr_est) - as.numeric(truth_result$hr_true)
    hr_bias_pct <- hr_bias / as.numeric(truth_result$hr_true) * 100
    rmst_bias <- as.numeric(stc_result$rmst_diff) - as.numeric(truth_result$rmst_diff)
    surv_bias <- as.numeric(stc_result$surv_diff) - as.numeric(truth_result$surv_diff)

    bias_results <- rbind(bias_results, data.frame(
      sim = v,
      hr_bias = hr_bias,
      hr_bias_pct = hr_bias_pct,
      rmst_bias = rmst_bias,
      surv_bias = surv_bias,
      hr_coverage = hr_coverage,
      rmst_coverage = rmst_coverage,
      surv_coverage = surv_coverage
    ))

    # Step 10b: Calculate unadjusted (naive) estimates for comparison
    # This compares Trial 1 treated vs Trial 2 control directly WITHOUT STC adjustment
    data_naive <- rbind(
      ipd_trial1[, c("time", "status", "treat")],
      ipd_trial2[, c("time", "status", "treat")]
    )

    # Naive HR (unadjusted)
    data_naive_hr <- data_naive
    data_naive_hr$status[data_naive_hr$time > outcome_time] <- 0
    data_naive_hr$time <- pmin(data_naive_hr$time, outcome_time)
    naive_hr_model <- coxph(Surv(time, status) ~ treat, data = data_naive_hr)
    hr_unadj <- as.numeric(exp(coef(naive_hr_model))[1])
    hr_unadj_ci <- as.numeric(exp(coef(naive_hr_model)[1] +
                                  c(-1.96, 1.96) * sqrt(vcov(naive_hr_model)[1, 1])))

    # Naive RMST diff
    time_fu_naive <- min(outcome_time, admin_cens_trial1, admin_cens_trial2)
    naive_survfit <- survfit(Surv(time, status) ~ treat, data = data_naive)
    naive_rmst_res <- summary(naive_survfit, rmean = time_fu_naive)$table
    rmst_unadj <- as.numeric(naive_rmst_res[2, "rmean"] - naive_rmst_res[1, "rmean"])
    rmst_unadj_se <- sqrt(naive_rmst_res[2, "se(rmean)"]^2 + naive_rmst_res[1, "se(rmean)"]^2)
    rmst_unadj_ci <- as.numeric(rmst_unadj + c(-1.96, 1.96) * rmst_unadj_se)

    # Naive Survival diff
    naive_surv_res <- summary(naive_survfit, times = time_fu_naive, extend = TRUE)
    surv_unadj <- as.numeric(naive_surv_res$surv[2] - naive_surv_res$surv[1])
    surv_unadj_se <- sqrt(naive_surv_res$std.err[2]^2 + naive_surv_res$std.err[1]^2)
    if (is.finite(surv_unadj_se)) {
      surv_unadj_ci <- as.numeric(surv_unadj + c(-1.96, 1.96) * surv_unadj_se)
    } else {
      surv_unadj_ci <- c(NA_real_, NA_real_)
    }
    if (!is.finite(surv_unadj)) {
      surv_unadj <- NA_real_
    }

    hr_unadj_coverage <- ifelse(
      as.numeric(truth_result$hr_true) >= hr_unadj_ci[1] &
      as.numeric(truth_result$hr_true) <= hr_unadj_ci[2], 1, 0
    )
    rmst_unadj_coverage <- ifelse(
      as.numeric(truth_result$rmst_diff) >= rmst_unadj_ci[1] &
      as.numeric(truth_result$rmst_diff) <= rmst_unadj_ci[2], 1, 0
    )
    surv_unadj_coverage <- ifelse(
      as.numeric(truth_result$surv_diff) >= surv_unadj_ci[1] &
      as.numeric(truth_result$surv_diff) <= surv_unadj_ci[2], 1, 0
    )

    unadjusted_results <- rbind(unadjusted_results, data.frame(
      sim = v,
      hr_unadj = hr_unadj,
      hr_unadj_ci_lower = hr_unadj_ci[1],
      hr_unadj_ci_upper = hr_unadj_ci[2],
      rmst_unadj = rmst_unadj,
      rmst_unadj_ci_lower = rmst_unadj_ci[1],
      rmst_unadj_ci_upper = rmst_unadj_ci[2],
      surv_unadj = surv_unadj,
      surv_unadj_ci_lower = surv_unadj_ci[1],
      surv_unadj_ci_upper = surv_unadj_ci[2],
      hr_unadj_coverage = hr_unadj_coverage,
      rmst_unadj_coverage = rmst_unadj_coverage,
      surv_unadj_coverage = surv_unadj_coverage
    ))
  }

}

save_simulation_outputs(
  results_list = results_list,
  truth_result_fixed = truth_result_fixed,
  stc_results = stc_results,
  truth_results = truth_results,
  bias_results = bias_results,
  censoring_summary = censoring_summary,
  overlap_results = overlap_results,
  unadjusted_results = unadjusted_results
)

message("Simulation complete. Outputs saved to: ", output_dir)

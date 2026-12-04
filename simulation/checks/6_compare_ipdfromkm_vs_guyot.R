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

if (!requireNamespace("IPDfromKM", quietly = TRUE)) {
  stop("Package IPDfromKM is required for this comparison test.")
}

test_nsim <- as.integer(Sys.getenv("STC_COMPARE_NSIM", unset = "20"))
test_N_pop <- as.integer(Sys.getenv("STC_COMPARE_N_POP", unset = "10000"))
test_n_trial <- as.integer(Sys.getenv("STC_COMPARE_N_TRIAL", unset = as.character(n_trial)))
test_n_agd_cov_sim <- as.integer(Sys.getenv("STC_COMPARE_N_AGD_COV", unset = "10000"))

compare_output_dir <- file.path(stc_dir, "results", "ipdfromkm_vs_guyot")
dir.create(compare_output_dir, recursive = TRUE, showWarnings = FALSE)

make_km_curve <- function(time, surv_prob) {
  km <- data.frame(
    time = as.numeric(time),
    surv_prob = as.numeric(surv_prob)
  )
  km <- km[is.finite(km$time) & is.finite(km$surv_prob), ]
  km <- km[order(km$time), ]
  km <- km[!duplicated(km$time), ]

  if (nrow(km) == 0 || km$time[1] > 0) {
    km <- rbind(data.frame(time = 0, surv_prob = 1), km)
  }

  km$surv_prob <- cummin(pmin(pmax(km$surv_prob, 0), 1))
  km$surv_prob[1] <- 1
  km
}

reconstruct_ipd_ipdfromkm <- function(km_curve, n_total, arm_id) {
  km <- make_km_curve(km_curve$time, km_curve$surv_prob)

  ipd <- IPDfromKM::getIPD(
    IPDfromKM::preprocess(
      dat = cbind(km$time, km$surv_prob),
      totalpts = n_total,
      maxy = 1
    ),
    armID = arm_id,
    tot.events = NULL
  )$IPD

  names(ipd)[names(ipd) == "arm"] <- "treat"
  ipd <- ipd[, c("time", "status", "treat")]
  ipd$treat <- arm_id
  ipd
}

make_agd_covariates <- function(agd_trial2, ipd_trial1, n_agd_cov_sim) {
  cov_names <- setdiff(colnames(ipd_trial1), c("time", "status", "treat", "event_time", "censor_time"))
  prob_cols <- paste0(cov_names, "_prob")
  has_prob <- prob_cols %in% colnames(agd_trial2)
  bin_cov <- cov_names[has_prob]
  con_cov <- cov_names[!has_prob]

  mean_cols <- paste0(con_cov, "_mean")
  sd_cols <- paste0(con_cov, "_sd")

  summ_agd <- rbind(
    c(con = as.numeric(agd_trial2[1, mean_cols, drop = TRUE]),
      bin = as.numeric(agd_trial2[1, prob_cols[has_prob], drop = TRUE])),
    c(con = as.numeric(agd_trial2[1, sd_cols, drop = TRUE]),
      bin = rep(NA, length(prob_cols[has_prob])))
  )
  colnames(summ_agd) <- c(con_cov, bin_cov)

  cor_mat_target <- cor(ipd_trial1[, cov_names, drop = FALSE])
  if (any(!is.finite(cor_mat_target))) {
    cor_mat_target <- diag(length(cov_names))
    colnames(cor_mat_target) <- rownames(cor_mat_target) <- cov_names
  }

  agd_cov <- cov_sim_copula(
    N = n_agd_cov_sim,
    summ.X = summ_agd,
    cor_mat = cor_mat_target,
    covariates = c(con_cov, bin_cov),
    con_ind = seq_len(length(con_cov)),
    bin_ind = seq_len(length(bin_cov)) + length(con_cov)
  )
  agd_cov$treat <- 1
  agd_cov
}

predict_stc_curve_basehaz <- function(cox_model, agd_cov, time_pred) {
  bh <- basehaz(cox_model, centered = FALSE)
  coef_names <- names(cox_model$coef)
  lp <- as.vector(exp(as.matrix(agd_cov[, coef_names, drop = FALSE]) %*% cox_model$coef))

  marginal_surv <- approx(
    bh$time,
    rowMeans(exp(-(bh$hazard %o% lp))),
    xout = time_pred,
    rule = 2
  )$y

  make_km_curve(time_pred, marginal_surv)
}

summarise_reconstruction <- function(pseudo_treated, pseudo_control, outcome_time) {
  combined <- rbind(pseudo_treated, pseudo_control)

  hr_fit <- coxph(Surv(time, status) ~ treat, data = combined)
  surv_fit <- survfit(Surv(time, status) ~ treat, data = combined)
  rmst_table <- summary(surv_fit, rmean = outcome_time)$table
  surv_at_time <- summary(surv_fit, times = outcome_time, extend = TRUE)

  data.frame(
    hr = as.numeric(exp(coef(hr_fit))[1]),
    log_hr = as.numeric(coef(hr_fit)[1]),
    rmst_diff = as.numeric(rmst_table[2, "rmean"] - rmst_table[1, "rmean"]),
    surv_diff = as.numeric(surv_at_time$surv[2] - surv_at_time$surv[1]),
    treated_events = sum(pseudo_treated$status),
    control_events = sum(pseudo_control$status),
    treated_n = nrow(pseudo_treated),
    control_n = nrow(pseudo_control)
  )
}

compare_results <- data.frame()
curve_results <- data.frame()

for (v in seq_len(test_nsim)) {
  set.seed(3000000 + v)

  pop_cov1 <- cov_sim_copula(
    N = test_N_pop,
    summ.X = summ_X_pop1,
    cor_mat = cor_mat,
    covariates = covariates,
    con_ind = con_ind,
    bin_ind = bin_ind
  )

  pop_cov2 <- cov_sim_copula(
    N = test_N_pop,
    summ.X = summ_X_pop2,
    cor_mat = cor_mat_pop2,
    covariates = covariates,
    con_ind = con_ind,
    bin_ind = bin_ind
  )

  pop_trial1 <- pop_cov1[sample(seq_len(test_N_pop), size = test_n_trial, replace = FALSE), ]
  pop_trial2 <- pop_cov2[sample(seq_len(test_N_pop), size = test_n_trial, replace = FALSE), ]

  ipd_trial1 <- IPD_sim(
    mycov = pop_trial1,
    treat_vec = rep(1, nrow(pop_trial1)),
    b.coef = beta_main,
    b.trt = beta_trt_x,
    weib.shape = weib_shape,
    weib.scale = weib_scale,
    cens_max = cens_max_trial1
  )

  ipd_trial2 <- IPD_sim(
    mycov = pop_trial2,
    treat_vec = rep(0, nrow(pop_trial2)),
    b.coef = beta_main,
    b.trt = beta_trt_x,
    weib.shape = weib_shape,
    weib.scale = weib_scale,
    cens_max = cens_max_trial2
  )

  ipd_trial1 <- apply_admin_censoring(ipd_trial1, admin_cens_trial1)
  ipd_trial2 <- apply_admin_censoring(ipd_trial2, admin_cens_trial2)
  agd_trial2 <- aggregate_trial2_km(ipd_trial2)

  cov_names <- setdiff(colnames(ipd_trial1), c("time", "status", "treat", "event_time", "censor_time"))
  cox_formula <- as.formula(paste("Surv(time, status) ~", paste(cov_names, collapse = " + ")))
  cox_model <- coxph(cox_formula, data = ipd_trial1, x = TRUE)

  agd_cov <- make_agd_covariates(agd_trial2, ipd_trial1, test_n_agd_cov_sim)
  time_pred <- seq(0, max(agd_trial2$time), length.out = nrow(ipd_trial2))
  stc_curve <- predict_stc_curve_basehaz(cox_model, agd_cov, time_pred)
  agd_control_curve <- make_km_curve(agd_trial2$time, agd_trial2$surv_prob)

  pseudo_stc_ipdfromkm <- reconstruct_ipd_ipdfromkm(stc_curve, nrow(ipd_trial2), arm_id = 1)
  pseudo_control_ipdfromkm <- reconstruct_ipd_ipdfromkm(agd_control_curve, nrow(ipd_trial2), arm_id = 0)

  pseudo_stc_guyot <- reconstruct_ipd_from_km(stc_curve, nrow(ipd_trial2), arm_id = 1)
  pseudo_control_guyot <- reconstruct_ipd_from_km(agd_control_curve, nrow(ipd_trial2), arm_id = 0)

  ipdfromkm_summary <- summarise_reconstruction(
    pseudo_treated = pseudo_stc_ipdfromkm,
    pseudo_control = pseudo_control_ipdfromkm,
    outcome_time = outcome_time
  )

  guyot_summary <- summarise_reconstruction(
    pseudo_treated = pseudo_stc_guyot,
    pseudo_control = pseudo_control_guyot,
    outcome_time = outcome_time
  )

  compare_results <- rbind(
    compare_results,
    cbind(sim = v, reconstruction_method = "IPDfromKM_package", ipdfromkm_summary),
    cbind(sim = v, reconstruction_method = "written_guyot_function", guyot_summary)
  )

  curve_results <- rbind(
    curve_results,
    data.frame(sim = v, curve = "stc_treated", stc_curve),
    data.frame(sim = v, curve = "agd_control", agd_control_curve)
  )
}

method_summary <- aggregate(
  compare_results[, c("hr", "log_hr", "rmst_diff", "surv_diff",
                      "treated_events", "control_events", "treated_n", "control_n")],
  by = list(reconstruction_method = compare_results$reconstruction_method),
  FUN = function(x) c(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
)
method_summary <- do.call(data.frame, method_summary)
names(method_summary) <- gsub("\\.", "_", names(method_summary))

wide_results <- reshape(
  compare_results,
  idvar = "sim",
  timevar = "reconstruction_method",
  direction = "wide"
)

write.csv(compare_results,
          file.path(compare_output_dir, "per_simulation_comparison.csv"),
          row.names = FALSE)
write.csv(method_summary,
          file.path(compare_output_dir, "method_summary.csv"),
          row.names = FALSE)
write.csv(wide_results,
          file.path(compare_output_dir, "wide_comparison.csv"),
          row.names = FALSE)
write.csv(curve_results,
          file.path(compare_output_dir, "km_curves_used_for_reconstruction.csv"),
          row.names = FALSE)

print(compare_results)
print(method_summary)

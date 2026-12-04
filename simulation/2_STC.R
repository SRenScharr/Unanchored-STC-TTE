# STC estimator for TTE simulation.

conduct_stc_tte <- function(ipd_trial1, agd_trial2, time_pred, cor_mat_target,
                            outcome_time, n_boot_stc = 1000,
                            use_bootstrap_se = TRUE) {

  n_trial2 <- agd_trial2$n_total[1]
  n_agd_cov_sim <- 10000
  cov_names <- setdiff(colnames(ipd_trial1), c("time", "status", "treat", "event_time", "censor_time"))

  cox_formula <- as.formula(paste("Surv(time, status) ~", paste(cov_names, collapse = " + ")))
  cox_model <- coxph(cox_formula, data = ipd_trial1, x = TRUE)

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

  agd_cov <- cov_sim_copula(
    N = n_agd_cov_sim, #! 10k
    summ.X = summ_agd,
    cor_mat = cor_mat_target,
    covariates = c(con_cov, bin_cov),
    con_ind = seq_len(length(con_cov)),
    bin_ind = seq_len(length(bin_cov)) + length(con_cov)
  )
  agd_cov$treat <- 1

  bh <- basehaz(cox_model, centered = FALSE)
  coef_names <- names(cox_model$coef)
  lp <- as.vector(exp(as.matrix(agd_cov[, coef_names, drop = FALSE]) %*% cox_model$coef))
  m_pred_surv_raw <- approx(
    bh$time,
    rowMeans(exp(-(bh$hazard %o% lp))),
    xout = time_pred,
    rule = 2
  )$y

  m_pred_surv <- pmin(pmax(m_pred_surv_raw, 0), 1)
  m_pred_surv <- cummin(m_pred_surv)
  time_stc <- time_pred

  if (time_stc[1] > 0) {
    time_stc <- c(0, time_stc)
    m_pred_surv <- c(1, m_pred_surv)
  } else {
    m_pred_surv[1] <- 1
  }

  keep_idx <- !duplicated(time_stc)
  time_stc <- time_stc[keep_idx]
  m_pred_surv <- m_pred_surv[keep_idx]

  pseudoIPD_stc <- reconstruct_ipd_from_km(
    km_data = data.frame(time = time_stc, surv_prob = m_pred_surv),
    n_total = n_trial2,
    arm_id = 1
  )

  pseudoIPD_trial2 <- reconstruct_ipd_from_km(
    km_data = agd_trial2[, c("time", "surv_prob")],
    n_total = n_trial2,
    arm_id = 0
  )

  data_combined <- rbind(pseudoIPD_stc, pseudoIPD_trial2)
  time_fu <- outcome_time
  data_combined_hr <- data_combined
  data_combined_hr$status[data_combined_hr$time > time_fu] <- 0
  data_combined_hr$time <- pmin(data_combined_hr$time, time_fu)

  m_hr <- coxph(Surv(time, status) ~ treat, data = data_combined_hr)
  hr_est <- exp(m_hr$coefficients)
  hr_ci <- exp(m_hr$coefficients + c(-1.96, 1.96) * sqrt(as.numeric(m_hr$var)))

  fit_stc <- survfit(Surv(time, status) ~ 1, data = pseudoIPD_stc)
  fit_agd <- survfit(Surv(time, status) ~ 1, data = pseudoIPD_trial2)

  rmst_stc_res <- summary(fit_stc, rmean = time_fu)$table
  rmst_stc <- as.numeric(rmst_stc_res["rmean"])
  rmst_stc_se <- as.numeric(rmst_stc_res["se(rmean)"])
  rmst_agd_res <- summary(fit_agd, rmean = time_fu)$table
  rmst_agd <- as.numeric(rmst_agd_res["rmean"])
  rmst_agd_se <- as.numeric(rmst_agd_res["se(rmean)"])

  surv_stc_res <- summary(fit_stc, times = time_fu, extend = TRUE)
  surv_stc <- as.numeric(surv_stc_res$surv)
  surv_stc_se <- as.numeric(surv_stc_res$std.err)
  surv_agd_res <- summary(fit_agd, times = time_fu, extend = TRUE)
  surv_agd <- as.numeric(surv_agd_res$surv)
  surv_agd_se <- as.numeric(surv_agd_res$std.err)

  test_boot_fun <- function(i) {
    tryCatch({
      boot_idx <- sample(nrow(ipd_trial1), nrow(ipd_trial1), replace = TRUE)
      boot_ipd_trial1 <- ipd_trial1[boot_idx, , drop = FALSE]

      boot_cor_mat <- cor(boot_ipd_trial1[, cov_names, drop = FALSE])
      if (any(!is.finite(boot_cor_mat))) boot_cor_mat <- cor_mat_target

      boot_agd_cov <- cov_sim_copula(
        N = n_agd_cov_sim, # ! 10k
        summ.X = summ_agd,
        cor_mat = boot_cor_mat,
        covariates = c(con_cov, bin_cov),
        con_ind = seq_len(length(con_cov)),
        bin_ind = seq_len(length(bin_cov)) + length(con_cov)
      )
      boot_agd_cov$treat <- 1

      boot_cox_model <- coxph(cox_formula, data = boot_ipd_trial1, x = TRUE)
      boot_bh <- basehaz(boot_cox_model, centered = FALSE)
      boot_coef_names <- names(boot_cox_model$coef)
      boot_lp <- as.vector(exp(as.matrix(boot_agd_cov[, boot_coef_names, drop = FALSE]) %*% boot_cox_model$coef))
      boot_m_pred_surv_raw <- approx(
        boot_bh$time,
        rowMeans(exp(-(boot_bh$hazard %o% boot_lp))),
        xout = time_pred,
        rule = 2
      )$y

      boot_m_pred_surv <- cummin(pmin(pmax(boot_m_pred_surv_raw, 0), 1))
      boot_time_stc <- time_pred
      if (boot_time_stc[1] > 0) {
        boot_time_stc <- c(0, boot_time_stc)
        boot_m_pred_surv <- c(1, boot_m_pred_surv)
      } else {
        boot_m_pred_surv[1] <- 1
      }

      boot_keep_idx <- !duplicated(boot_time_stc)
      boot_time_stc <- boot_time_stc[boot_keep_idx]
      boot_m_pred_surv <- boot_m_pred_surv[boot_keep_idx]

      boot_pseudoIPD_stc <- reconstruct_ipd_from_km(
        km_data = data.frame(time = boot_time_stc, surv_prob = boot_m_pred_surv),
        n_total = n_trial2,
        arm_id = 1
      )

      boot_fit <- survfit(Surv(time, status) ~ 1, data = boot_pseudoIPD_stc)
      boot_rmst <- as.numeric(summary(boot_fit, rmean = time_fu)$table["rmean"])
      boot_surv <- as.numeric(summary(boot_fit, times = time_fu, extend = TRUE)$surv)

      c(rmst = boot_rmst, surv = boot_surv)
    }, error = function(e) {
      c(rmst = NA_real_, surv = NA_real_)
    })
  }

  rmst_diff_se_original <- sqrt(rmst_stc_se^2 + rmst_agd_se^2)
  surv_diff_se_original <- sqrt(surv_stc_se^2 + surv_agd_se^2)

  rmst_diff_original <- rmst_stc - rmst_agd
  surv_diff_original <- surv_stc - surv_agd

  if (use_bootstrap_se && n_boot_stc > 1) {
    boot.t11 <- sapply(1:n_boot_stc, test_boot_fun)
    boot_rmst <- boot.t11["rmst", ]
    boot_surv <- boot.t11["surv", ]

    rmst_diff <- rmst_diff_original
    rmst_diff_se_boot <- sqrt(var(boot_rmst, na.rm = TRUE) + rmst_agd_se^2)

    surv_diff <- surv_diff_original
    surv_diff_se_boot <- sqrt(var(boot_surv, na.rm = TRUE) + surv_agd_se^2)

    rmst_diff_se_for_ci <- rmst_diff_se_boot
    surv_diff_se_for_ci <- surv_diff_se_boot
  } else {
    rmst_diff <- rmst_diff_original
    surv_diff <- surv_diff_original
    rmst_diff_se_boot <- NA_real_
    surv_diff_se_boot <- NA_real_
    rmst_diff_se_for_ci <- rmst_diff_se_original
    surv_diff_se_for_ci <- surv_diff_se_original
  }

  rmst_diff_ci <- as.numeric(rmst_diff + c(-1.96, 1.96) * rmst_diff_se_for_ci)
  if (is.finite(surv_diff_se_for_ci)) {
    surv_diff_ci <- as.numeric(surv_diff + c(-1.96, 1.96) * surv_diff_se_for_ci)
  } else {
    surv_diff_ci <- c(NA_real_, NA_real_)
  }

  list(
    cox_model = cox_model,
    hr_est = hr_est,
    hr_ci = hr_ci,
    rmst_diff = rmst_diff,
    rmst_diff_ci = rmst_diff_ci,
    rmst_diff_se_original = rmst_diff_se_original,
    rmst_diff_se_boot = rmst_diff_se_boot,
    surv_diff = surv_diff,
    surv_diff_ci = surv_diff_ci,
    surv_diff_se_original = surv_diff_se_original,
    surv_diff_se_boot = surv_diff_se_boot,
    pseudoIPD_stc = pseudoIPD_stc,
    pseudoIPD_trial2 = pseudoIPD_trial2
  )
}

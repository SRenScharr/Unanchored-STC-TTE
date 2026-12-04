# Unanchored STC for time-to-event outcomes.

# Trial 1: IPD, one arm. 
# Trial 2: a published KM curve plus a baseline table,

# NO edits to this file but 03. 

library(survival)


# Simulate N covariate profiles matching published marginal summaries, tied together by a Gaussian copula. borrow the correlation matrix from the IPD.
cov_sim_copula <- function(N, summ.X, cor_mat, covariates, con_ind, bin_ind) {
  cov_con <- covariates[con_ind]
  cov_bin <- covariates[bin_ind]
  n_con <- length(cov_con)
  n_bin <- length(cov_bin)
  margin_type <- c(rep("norm", n_con), rep("binom", n_bin))

  con_list <- vector("list", length = n_con)
  if (n_con > 0) {
    for (ic in 1:n_con) {
      con_list[[ic]] <- list(mean = summ.X[1, cov_con[ic]], sd = summ.X[2, cov_con[ic]])
    }
  }

  bin_list <- vector("list", length = n_bin)
  if (n_bin > 0) {
    for (ib in 1:n_bin) {
      bin_list[[ib]] <- list(size = 1, prob = summ.X[1, cov_bin[ib]])
    }
  }

  myMvd <- copula::mvdc(
    copula = copula::normalCopula(copula::P2p(cor_mat),
                                  dim = length(covariates), dispstr = "un"),
    margins = margin_type,
    paramMargins = c(con_list, bin_list)
  )

  mycov.X <- data.frame(copula::rMvdc(N, myMvd))
  colnames(mycov.X) <- covariates
  mycov.X
}


# Collapse comparator pseudo-IPD into the aggregate shape conduct_stc_tte() expects: time, surv_prob, n_total, plus a summary column per covariate. Reconstructed pseudo-IPD has no covariates, so in practice 03_run_analysis.R attaches the published summaries afterwards.
aggregate_trial2_km <- function(ipd_trial2) {
  km_fit <- survfit(Surv(time, status) ~ 1, data = ipd_trial2)
  time_seq <- sort(unique(c(0, km_fit$time)))
  km_summary <- summary(km_fit, times = time_seq, extend = TRUE)
  surv_probs <- km_summary$surv

  cov_names <- setdiff(colnames(ipd_trial2),
                       c("time", "status", "treat", "event_time", "censor_time"))
  summ <- list(n_total = nrow(ipd_trial2))

  for (nm in cov_names) {
    x <- ipd_trial2[[nm]]
    if (all(x[!is.na(x)] %in% c(0, 1))) {
      summ[[paste0(nm, "_prob")]] <- mean(x, na.rm = TRUE)
    } else {
      summ[[paste0(nm, "_mean")]] <- mean(x, na.rm = TRUE)
      summ[[paste0(nm, "_sd")]] <- sd(x, na.rm = TRUE)
    }
  }

  cbind(
    data.frame(time = time_seq, surv_prob = surv_probs),
    as.data.frame(summ, check.names = FALSE)[rep(1, length(time_seq)), , drop = FALSE]
  )
}


# Guyot reconstruction: patient-level time/status pairs from a survival curve.
reconstruct_ipd_from_km <- function(km_data, n_total, arm_id) {
  km <- data.frame(
    time = as.numeric(km_data$time),
    surv_prob = as.numeric(km_data$surv_prob)
  )
  if ("n_risk" %in% colnames(km_data)) {
    km$n_risk <- as.numeric(km_data$n_risk)
  } else {
    km$n_risk <- NA_real_
  }

  km <- km[is.finite(km$time) & is.finite(km$surv_prob), ]
  km <- km[order(km$time), ]
  km <- km[!duplicated(km$time), ]

  if (nrow(km) == 0 || km$time[1] > 0) {
    km <- rbind(data.frame(time = 0, surv_prob = 1, n_risk = n_total), km)
  }

  km$surv_prob <- cummin(pmin(pmax(km$surv_prob, 0), 1))
  km$surv_prob[1] <- 1
  km$n_risk <- round(km$n_risk)
  km$n_risk[1] <- n_total

  n_time <- nrow(km)
  n_hat <- integer(n_time)
  n_event <- integer(n_time)
  n_censor <- integer(n_time)
  n_hat[1] <- n_total
  surv_hat <- 1

  for (j in seq_len(n_time)) {
    if (j > 1 && n_hat[j] > 0 && surv_hat > 0) {
      n_event[j] <- round(n_hat[j] * (1 - km$surv_prob[j] / surv_hat))
      n_event[j] <- max(min(n_event[j], n_hat[j]), 0)
      surv_hat <- surv_hat * (1 - n_event[j] / n_hat[j])
    }

    if (j < n_time) {
      target_next <- km$n_risk[j + 1]
      if (is.finite(target_next)) {
        n_censor[j] <- max(n_hat[j] - n_event[j] - target_next, 0)
        n_hat[j + 1] <- n_hat[j] - n_event[j] - n_censor[j]
      } else {
        n_censor[j] <- 0
        n_hat[j + 1] <- n_hat[j] - n_event[j]
      }
    }
  }

  event_time <- rep(km$time, n_event)
  censor_time <- numeric(0)
  if (n_time > 1) {
    for (j in seq_len(n_time - 1)) {
      if (n_censor[j] > 0) {
        censor_time <- c(censor_time,
                         rep((km$time[j] + km$time[j + 1]) / 2, n_censor[j]))
      }
    }
  }

  n_left <- n_total - length(event_time) - length(censor_time)
  if (n_left > 0) {
    censor_time <- c(censor_time, rep(max(km$time), n_left))
  }

  ipd <- data.frame(
    time = c(event_time, censor_time),
    status = c(rep(1, length(event_time)), rep(0, length(censor_time))),
    treat = arm_id
  )
  ipd[order(ipd$time, -ipd$status), ]
}


# The estimator. Fit a Cox model to the IPD arm; simulate 10k covariate profiles matching the comparator's published summaries
conduct_stc_tte <- function(ipd_trial1, agd_trial2, time_pred, cor_mat_target,
                            outcome_time, n_boot_stc = 1000,
                            use_bootstrap_se = TRUE) {

  n_trial2 <- agd_trial2$n_total[1]
  n_agd_cov_sim <- 10000
  cov_names <- setdiff(colnames(ipd_trial1),
                       c("time", "status", "treat", "event_time", "censor_time"))

  cox_formula <- as.formula(paste("Surv(time, status) ~",
                                  paste(cov_names, collapse = " + ")))
  cox_model <- coxph(cox_formula, data = ipd_trial1, x = TRUE)

  # binary covariates come published as a proportion, continuous as mean + SD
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

  # cov_sim_copula() below takes covariates continuous-first, but cor_mat_target arrives in the caller's column order - the two agree only if the continuous covariates already lead.
  # 03_run_analysis.R sorts them for you; this only catches direct calls.
  if (!identical(cov_names, c(con_cov, bin_cov))) {
    stop("Covariate columns must run continuous first, then binary.",
         "\n  got:      ", paste(cov_names, collapse = ", "),
         "\n  expected: ", paste(c(con_cov, bin_cov), collapse = ", "),
         "\n  Reorder the columns in ipd_trial1; nothing else about the ",
         "analysis changes.", call. = FALSE)
  }

  agd_cov <- cov_sim_copula(
    N = n_agd_cov_sim, #! 10k
    summ.X = summ_agd,
    cor_mat = cor_mat_target,
    covariates = c(con_cov, bin_cov),
    con_ind = seq_len(length(con_cov)),
    bin_ind = seq_len(length(bin_cov)) + length(con_cov)
  )
  agd_cov$treat <- 1

  # standardise: mean predicted survival over the simulated profiles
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

  # censor both arms at the horizon so neither contributes follow-up the other hasn't got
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

  # one bootstrap replicate: resample the IPD, refit, re-simulate, re-standardise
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
      boot_lp <- as.vector(exp(as.matrix(boot_agd_cov[, boot_coef_names, drop = FALSE]) %*%
                                 boot_cox_model$coef))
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

  # bootstrap SE for our arm, combined with the comparator curve's own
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
    n_boot_failed <- sum(is.na(boot_rmst))
  } else {
    rmst_diff <- rmst_diff_original
    surv_diff <- surv_diff_original
    rmst_diff_se_boot <- NA_real_
    surv_diff_se_boot <- NA_real_
    rmst_diff_se_for_ci <- rmst_diff_se_original
    surv_diff_se_for_ci <- surv_diff_se_original
    n_boot_failed <- NA_integer_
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
    rmst_stc = rmst_stc,
    rmst_agd = rmst_agd,
    surv_stc = surv_stc,
    surv_agd = surv_agd,
    n_boot_failed = n_boot_failed,
    pseudoIPD_stc = pseudoIPD_stc,
    pseudoIPD_trial2 = pseudoIPD_trial2,
    simulated_cov = agd_cov,                                    # for Tables 1, 4
    stc_curve = data.frame(time = time_stc, surv_prob = m_pred_surv),
    covariates = cov_names,
    outcome_time = outcome_time
  )
}


# Optional diagnostic, not part of the estimator: the effective sample size the IPD would have left if reweighted MAIC-style to the target covariate means. A low ESS relative to n means the two populations barely overlap, so the outcome model is extrapolating - STC still returns a confident-looking number there. Reported as an overlap measure only; this is not a MAIC analysis.
calculate_maic_ess <- function(ipd_cov, target_cov, measured_cov) {
  objfn <- function(a1, X) {
    sum(exp(X %*% a1))
  }

  gradfn <- function(a1, X) {
    colSums(sweep(X, 1, exp(X %*% a1), "*"))
  }

  target_mean <- colMeans(target_cov[, measured_cov, drop = FALSE], na.rm = TRUE)
  X_centered <- sweep(as.matrix(ipd_cov[, measured_cov, drop = FALSE]), 2,
                      target_mean, "-")

  opt <- optim(
    par = rep(0, length(measured_cov)),
    fn = objfn,
    gr = gradfn,
    X = X_centered,
    method = "BFGS"
  )

  wt <- as.numeric(exp(X_centered %*% opt$par))
  ess <- sum(wt)^2 / sum(wt^2)

  list(
    ess = ess,
    ess_percent = ess / nrow(ipd_cov) * 100,
    weight_min = min(wt),
    weight_q25 = as.numeric(quantile(wt, 0.25)),
    weight_median = median(wt),
    weight_q75 = as.numeric(quantile(wt, 0.75)),
    weight_max = max(wt),
    convergence = opt$convergence
  )
}

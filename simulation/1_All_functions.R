# Functions for STC TTE simulation.

script_dir <- getwd()

library(survival)
library(dplyr)
library(copula)
library(flexsurv)
library(MASS)

# Function 1: covariates using Gaussian copula
cov_sim_copula <- function(N,
                           summ.X,
                           cor_mat,
                           covariates,
                           con_ind,
                           bin_ind) {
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
    for (ib in 1:n_bin){
      bin_list[[ib]] <- list(size=1, prob = summ.X[1, cov_bin[ib]])
    }
  }

  myMvd <- copula::mvdc(
    copula = normalCopula(copula::P2p(cor_mat), dim = length(covariates), dispstr = "un"),
    margins = margin_type,
    paramMargins = c(con_list, bin_list)
  )

  mycov.X <- data.frame(copula::rMvdc(N, myMvd))
  colnames(mycov.X) <- covariates
  mycov.X
}

# Function 2a: Weibull event times (Yan2025)
# proportional hazards parameterization
sim_weibull_tte <- function(mycov, treat, b.coef, b.trt,
                             weib.shape, weib.scale) {
  N <- nrow(mycov)

  cov_names <- colnames(mycov)
  X <- as.matrix(mycov[, cov_names, drop = FALSE])

  eta_event <- as.vector(X %*% b.coef[cov_names]) +
    b.coef["trt"] * treat +
    # + as.vector((X * treat) %*% b.trt[cov_names])
    b.trt["x1"] * treat * mycov$x1

  flexsurv::rweibullPH(n = N, shape = weib.shape, scale = weib.scale * exp(eta_event))
}

# Function 2b: uniform censoring
sim_censoring <- function(N, cens_max) {
  if (!is.finite(cens_max)) {
    return(rep(Inf, N))
  }
  runif(N, min = 0, max = cens_max)
}

# Function 2: Create TTE dataset (IPD)
IPD_sim <- function(mycov, treat_vec, b.coef, b.trt,
                    weib.shape, weib.scale, cens_max) {
  event_time <- sim_weibull_tte(mycov, treat_vec, b.coef, b.trt,
                                weib.shape, weib.scale)
  censor_time <- sim_censoring(nrow(mycov), cens_max)

  data.frame(
    mycov,
    treat = treat_vec,
    event_time = event_time,
    censor_time = censor_time,
    time = pmin(event_time, censor_time),
    status = as.numeric(event_time < censor_time),
    stringsAsFactors = FALSE
  )
}

# Function 2c: Apply administrative censoring
apply_admin_censoring <- function(tte_data, admin_cens_time) {
  tte_data$time <- pmin(tte_data$time, admin_cens_time)
  tte_data$status <- as.numeric(tte_data$event_time <= admin_cens_time & tte_data$status == 1)
  tte_data$status[tte_data$event_time > admin_cens_time] <- 0
  tte_data
}

# Function 3: Calculate ground truth using counterfactual approach
# Factual: 1M untreated (control) from Pop2
# Counterfactual: Same 1M if treated
# Truth uses only administrative censoring. Uniform random censoring is reserved for observed IPD trial scenarios.
calculate_truth_counterfactual <- function(pop_cov, b.coef, b.trt,
                                      weib.shape, weib.scale, cens_max,
                                      admin_cens_time, outcome_time = admin_cens_time) {
  N_pop <- nrow(pop_cov)

  treat_control <- rep(0, N_pop)
  treat_treated <- rep(1, N_pop)

  event_time_control <- sim_weibull_tte(pop_cov, treat_control, b.coef, b.trt,
                                        weib.shape, weib.scale)
  event_time_treated <- sim_weibull_tte(pop_cov, treat_treated, b.coef, b.trt,
                                        weib.shape, weib.scale)
  censor_time <- rep(Inf, N_pop)

  data_control <- data.frame(
    pop_cov,
    treat = 0,
    event_time = event_time_control,
    censor_time = censor_time,
    time = event_time_control,
    status = 1
  )
  data_control$time <- pmin(data_control$time, admin_cens_time)
  data_control$status <- as.numeric(data_control$event_time <= admin_cens_time & data_control$status == 1)
  data_control$status[data_control$event_time > admin_cens_time] <- 0

  data_treated <- data.frame(
    pop_cov,
    treat = 1,
    event_time = event_time_treated,
    censor_time = censor_time,
    time = event_time_treated,
    status = 1
  )
  data_treated$time <- pmin(data_treated$time, admin_cens_time)
  data_treated$status <- as.numeric(data_treated$event_time <= admin_cens_time & data_treated$status == 1)
  data_treated$status[data_treated$event_time > admin_cens_time] <- 0

  combined_data <- rbind(data_control, data_treated)

  hr_model <- coxph(Surv(time, status) ~ treat, data = combined_data)
  log_hr <- as.numeric(coef(hr_model)[1])
  log_hr_se <- as.numeric(sqrt(diag(vcov(hr_model)))[1])
  hr_true <- exp(log_hr)
  hr_true_ci <- exp(log_hr + c(-1.96, 1.96) * log_hr_se)

  time_fu <- outcome_time

  survfit_ctrl <- survfit(Surv(time, status) ~ 1, data = data_control)
  rmst_ctrl <- summary(survfit_ctrl, rmean = time_fu)$table["rmean"]
  surv_ctrl <- summary(survfit_ctrl, times = time_fu, extend = TRUE)$surv

  survfit_trt <- survfit(Surv(time, status) ~ 1, data = data_treated)
  rmst_trt <- summary(survfit_trt, rmean = time_fu)$table["rmean"]
  surv_trt <- summary(survfit_trt, times = time_fu, extend = TRUE)$surv

  rmst_diff <- as.numeric(rmst_trt - rmst_ctrl)
  surv_diff <- as.numeric(surv_trt - surv_ctrl)

  list(
    n_total = N_pop,
    hr_true = hr_true,
    hr_true_ci = hr_true_ci,
    rmst_diff = rmst_diff,
    surv_diff = surv_diff,
    event_rate_control = mean(data_control$status),
    event_rate_treated = mean(data_treated$status),
    data_control = data_control,
    data_treated = data_treated
  )
}

# Function 4: Aggregate Trial 2 data (KM curve)
# AgD includes total sample size, survival probabilities, and aggregate covariates, but not numbers at risk at each time point.
aggregate_trial2_km <- function(ipd_trial2) {
  km_fit <- survfit(Surv(time, status) ~ 1, data = ipd_trial2)
  time_seq <- sort(unique(c(0, km_fit$time)))
  km_summary <- summary(km_fit, times = time_seq, extend = TRUE)
  surv_probs <- km_summary$surv

  cov_names <- setdiff(colnames(ipd_trial2), c("time", "status", "treat", "event_time", "censor_time"))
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

# Function 5: Guyot-style IPD reconstruction from KM data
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
        censor_time <- c(censor_time, rep((km$time[j] + km$time[j + 1]) / 2, n_censor[j]))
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

# Function 6: MAIC-style effective sample size for trial overlap
calculate_maic_ess <- function(ipd_cov, target_cov, measured_cov) {
  objfn <- function(a1, X) {
    sum(exp(X %*% a1))
  }

  gradfn <- function(a1, X) {
    colSums(sweep(X, 1, exp(X %*% a1), "*"))
  }

  target_mean <- colMeans(target_cov[, measured_cov, drop = FALSE], na.rm = TRUE)
  X_centered <- sweep(as.matrix(ipd_cov[, measured_cov, drop = FALSE]), 2, target_mean, "-")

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


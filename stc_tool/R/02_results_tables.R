# ------------------------------------------------------------------------------
# 02_results_tables.R  --  tables and KM figure from conduct_stc_tte(); sourced by 03_run_analysis.R

# ------------------------------------------------------------------------------
# Naive comparison: IPD arm vs comparator pseudo-IPD, no adjustment
stc_naive_comparison <- function(ipd_trial1, pseudoIPD_trial2, outcome_time) {

  naive_data <- rbind(
    ipd_trial1[, c("time", "status", "treat")],
    pseudoIPD_trial2[, c("time", "status", "treat")]
  )

  # HR over the same window as the comparator curve
  naive_data_hr <- naive_data
  naive_data_hr$status[naive_data_hr$time > outcome_time] <- 0
  naive_data_hr$time <- pmin(naive_data_hr$time, outcome_time)

  naive_model <- coxph(Surv(time, status) ~ treat, data = naive_data_hr)
  hr <- as.numeric(exp(coef(naive_model)))
  hr_ci <- as.numeric(exp(coef(naive_model) +
                            c(-1.96, 1.96) * sqrt(vcov(naive_model)[1, 1])))

  naive_fit <- survfit(Surv(time, status) ~ treat, data = naive_data)

  rmst_tab <- summary(naive_fit, rmean = outcome_time)$table
  rmst_diff <- as.numeric(rmst_tab[2, "rmean"] - rmst_tab[1, "rmean"])
  rmst_se <- sqrt(rmst_tab[2, "se(rmean)"]^2 + rmst_tab[1, "se(rmean)"]^2)
  rmst_ci <- rmst_diff + c(-1.96, 1.96) * rmst_se

  surv_tab <- summary(naive_fit, times = outcome_time, extend = TRUE)
  surv_diff <- as.numeric(surv_tab$surv[2] - surv_tab$surv[1])
  surv_se <- sqrt(surv_tab$std.err[2]^2 + surv_tab$std.err[1]^2)
  surv_ci <- surv_diff + c(-1.96, 1.96) * surv_se

  list(
    hr_est = hr, hr_ci = hr_ci,
    rmst_diff = rmst_diff, rmst_diff_ci = rmst_ci,
    surv_diff = surv_diff, surv_diff_ci = surv_ci
  )
}

# ------------------------------------------------------------------------------
# One row of the effects table: HR, RMST and survival differences with CIs
stc_effect_row <- function(res, method) {
  data.frame(
    method       = method,
    HR           = as.numeric(res$hr_est),
    HR_lower     = as.numeric(res$hr_ci[1]),
    HR_upper     = as.numeric(res$hr_ci[2]),
    RMST_diff    = as.numeric(res$rmst_diff),
    RMST_lower   = as.numeric(res$rmst_diff_ci[1]),
    RMST_upper   = as.numeric(res$rmst_diff_ci[2]),
    Surv_diff    = as.numeric(res$surv_diff),
    Surv_lower   = as.numeric(res$surv_diff_ci[1]),
    Surv_upper   = as.numeric(res$surv_diff_ci[2]),
    stringsAsFactors = FALSE
  )
}


# ------------------------------------------------------------------------------
# Table 3: naive and STC-adjusted effects (numeric)
stc_results_table <- function(stc_result, naive_result = NULL,
                              extra_rows = NULL, digits = 3) {
  rows <- list()

  if (!is.null(extra_rows)) {
    for (nm in names(extra_rows)) {
      rows[[length(rows) + 1]] <- stc_effect_row(extra_rows[[nm]], nm)
    }
  }
  if (!is.null(naive_result)) {
    rows[[length(rows) + 1]] <- stc_effect_row(naive_result, "Naive (unadjusted)")
  }
  rows[[length(rows) + 1]] <- stc_effect_row(stc_result, "STC (covariate-adjusted)")

  out <- do.call(rbind, rows)
  num <- vapply(out, is.numeric, logical(1))
  out[num] <- lapply(out[num], round, digits)
  rownames(out) <- NULL
  out
}


# ------------------------------------------------------------------------------
# Table 3 as "estimate (low, high)" strings
stc_format_table <- function(results_tab, outcome_time = NULL,
                             time_unit = "months", digits = 3) {
  fmt <- function(est, lo, hi) {
    sprintf(paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"),
            est, lo, hi)
  }
  surv_label <- if (is.null(outcome_time)) {
    "Survival difference (95% CI)"
  } else {
    paste0("Survival difference at ", outcome_time, " ", time_unit, " (95% CI)")
  }

  out <- data.frame(
    Method = results_tab$method,
    `Hazard ratio (95% CI)` = fmt(results_tab$HR, results_tab$HR_lower,
                                  results_tab$HR_upper),
    `RMST difference (95% CI)` = fmt(results_tab$RMST_diff, results_tab$RMST_lower,
                                     results_tab$RMST_upper),
    X = fmt(results_tab$Surv_diff, results_tab$Surv_lower, results_tab$Surv_upper),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  names(out)[3] <- paste0("RMST difference, ", time_unit, " (95% CI)")
  names(out)[4] <- surv_label
  out
}


# ------------------------------------------------------------------------------
# Table 1: covariate means in the IPD arm, the comparator (published) and the simulated population, with SMD
stc_baseline_table <- function(ipd_trial1, agd_trial2, covariates,
                               simulated_cov = NULL, digits = 3) {

  ipd_val <- vapply(covariates, function(v) mean(ipd_trial1[[v]], na.rm = TRUE),
                    numeric(1))

  pub_val <- vapply(covariates, function(v) {
    if (paste0(v, "_prob") %in% colnames(agd_trial2)) {
      as.numeric(agd_trial2[[paste0(v, "_prob")]][1])
    } else if (paste0(v, "_mean") %in% colnames(agd_trial2)) {
      as.numeric(agd_trial2[[paste0(v, "_mean")]][1])
    } else {
      NA_real_
    }
  }, numeric(1))

  out <- data.frame(
    Covariate      = covariates,
    IPD_arm        = round(ipd_val, digits),
    Comparator_pub = round(pub_val, digits),
    Difference     = round(pub_val - ipd_val, digits),
    stringsAsFactors = FALSE
  )

  if (!is.null(simulated_cov)) {
    sim_val <- vapply(covariates, function(v) {
      if (v %in% colnames(simulated_cov)) {
        mean(simulated_cov[[v]], na.rm = TRUE)
      } else {
        NA_real_
      }
    }, numeric(1))
    out$STC_simulated <- round(sim_val, digits)
    out$Sim_vs_pub <- round(sim_val - pub_val, digits)

    out$SMD <- round(stc_smd(ipd_trial1, simulated_cov, covariates), digits)
  }

  rownames(out) <- NULL
  out
}

# Standardised mean difference, IPD arm vs simulated comparator population (|SMD| > 0.1 = imbalanced)
stc_smd <- function(ipd_trial1, simulated_cov, covariates) {
  vapply(covariates, function(v) {
    x1 <- ipd_trial1[[v]]
    x2 <- simulated_cov[[v]]
    sp <- sqrt((var(x1, na.rm = TRUE) + var(x2, na.rm = TRUE)) / 2)
    if (!is.finite(sp) || sp == 0) return(NA_real_)
    (mean(x2, na.rm = TRUE) - mean(x1, na.rm = TRUE)) / sp
  }, numeric(1))
}


# ------------------------------------------------------------------------------
# Table 2: Cox model fitted to the IPD arm
stc_cox_table <- function(cox_model, digits = 3) {
  s <- summary(cox_model)
  cf <- s$coefficients
  ci <- s$conf.int

  out <- data.frame(
    Covariate = rownames(cf),
    log_HR    = round(cf[, "coef"], digits),
    SE        = round(cf[, "se(coef)"], digits),
    HR        = round(ci[, "exp(coef)"], digits),
    HR_lower  = round(ci[, "lower .95"], digits),
    HR_upper  = round(ci[, "upper .95"], digits),
    p_value   = signif(cf[, ncol(cf)], 3),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}


# ------------------------------------------------------------------------------
# Table 4: overlap, as MAIC effective sample size and SMD summary
stc_overlap_table <- function(ipd_trial1, simulated_cov, covariates) {

  ess <- try(calculate_maic_ess(ipd_trial1, simulated_cov, covariates),
             silent = TRUE)
  smd <- stc_smd(ipd_trial1, simulated_cov, covariates)

  out <- data.frame(
    Quantity = c("IPD arm sample size",
                 "Effective sample size (ESS) after reweighting to comparator",
                 "ESS as % of IPD arm",
                 "Max |SMD| across covariates",
                 "Covariates imbalanced (|SMD| > 0.1)"),
    Value = c(
      as.character(nrow(ipd_trial1)),
      if (inherits(ess, "try-error")) "not estimable" else sprintf("%.1f", ess$ess),
      if (inherits(ess, "try-error")) "not estimable" else sprintf("%.1f%%", ess$ess_percent),
      sprintf("%.3f", max(abs(smd), na.rm = TRUE)),
      paste0(sum(abs(smd) > 0.1, na.rm = TRUE), " of ", length(smd))
    ),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}


# ------------------------------------------------------------------------------
# KM figure: observed intervention, comparator, STC-standardised intervention
stc_km_plot <- function(ipd_trial1, stc_result, outcome_time,
                        label_intervention = "Intervention (observed IPD)",
                        label_comparator = "Comparator (published, reconstructed)",
                        label_stc = "Intervention (STC-standardised to comparator population)",
                        y_label = "Survival probability",
                        x_label = "Time (months)") {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    message("ggplot2 not installed -- skipping the Kaplan-Meier figure.")
    return(NULL)
  }

  km_df <- function(fit, label) {
    data.frame(time = c(0, fit$time), surv = c(1, fit$surv), group = label,
               stringsAsFactors = FALSE)
  }

  plot_df <- rbind(
    km_df(survfit(Surv(time, status) ~ 1, data = ipd_trial1), label_intervention),
    km_df(survfit(Surv(time, status) ~ 1, data = stc_result$pseudoIPD_trial2),
          label_comparator),
    km_df(survfit(Surv(time, status) ~ 1, data = stc_result$pseudoIPD_stc),
          label_stc)
  )
  plot_df$group <- factor(plot_df$group,
                          levels = c(label_intervention, label_comparator, label_stc))

  ggplot2::ggplot(plot_df, ggplot2::aes(x = time, y = surv, colour = group)) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::geom_vline(xintercept = outcome_time, linetype = "dashed",
                        colour = "grey50") +
    ggplot2::scale_y_continuous(limits = c(0, 1), name = y_label) +
    ggplot2::scale_x_continuous(name = x_label) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom",
                   legend.title = ggplot2::element_blank()) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3))
}

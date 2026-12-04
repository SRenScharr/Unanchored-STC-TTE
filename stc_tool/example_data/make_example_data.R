# ------------------------------------------------------------------------------
# make_example_data.R  --  generates the synthetic example data in this folder (already shipped; no real patient data)
# Setting imitates advanced colorectal cancer with OS in months; all numbers are invented.
# Model: Weibull PH, S(t | X, z) = exp(-scale * exp(eta) * t^shape), eta = X %*% beta + log(1 / HR_TRUE) * z, z = 1 for the comparator.
# True conditional HR (intervention vs comparator) = 0.78, no effect modification. The comparator population is more favourable, so the naive HR is ~0.95 and the STC HR ~0.77.

set.seed(20260909)

OUT <- if (file.exists("make_example_data.R")) "." else file.path("example_data")

# ---- generating parameters ---------------------------------------------------

N_INTERVENTION <- 400   # our trial arm, with IPD
N_COMPARATOR   <- 350   # published comparator arm

HR_TRUE <- 0.78         # intervention vs comparator, conditional on covariates

WEIB_SHAPE <- 1.3       # > 1: hazard rises with time
WEIB_SCALE <- 0.0188    # tuned so median OS is ~19 months in the intervention arm

# Covariate prevalences by arm; the comparator population is more favourable
PREV <- data.frame(
  covariate       = c("SEX_MALE", "ECOG_0_1", "PRIMARY_COLON",
                      "SINGLE_MET_SITE", "PRIOR_ADJ_CHEMO", "PRIOR_SURGERY",
                      "LIVER_ONLY_METS"),
  intervention    = c(0.65, 0.88, 0.67, 0.20, 0.15, 0.91, 0.18),
  comparator      = c(0.65, 0.97, 0.56, 0.50, 0.27, 0.87, 0.36),
  stringsAsFactors = FALSE
)

# Age is written out only as AGE_LE65 (a continuous AGE alongside it would be collinear)
AGE_MEAN <- c(intervention = 63, comparator = 59)
AGE_SD   <- 11

# LDH (U/L): the one continuous covariate, published as mean and SD
LDH_MEAN <- c(intervention = 255, comparator = 225)
LDH_SD   <- 60

# Covariate log HRs, same in both arms (prognostic, not effect modifiers)
BETA <- c(
  SEX_MALE        =  0.05,
  AGE_LE65        = -0.20,
  ECOG_0_1        = -0.60,
  PRIMARY_COLON   = -0.15,
  SINGLE_MET_SITE = -0.55,
  PRIOR_ADJ_CHEMO =  0.15,
  PRIOR_SURGERY   = -0.20,
  LDH             =  0.0030   # per U/L: +60 U/L (1 SD) multiplies hazard by ~1.20
)

# Follow-up
ADMIN_CENSOR_INTERVENTION <- 54    # months: our trial's database lock
DROPOUT_MAX_INTERVENTION  <- 90    # months: uniform loss to follow-up
COMPARATOR_CURVE_MAX_FU   <- 24    # months: how far the published curve is drawn


# ---- latent correlation structure (continuous variables first) --------------

lat_vars <- c("AGE", "LDH", PREV$covariate)
R <- diag(length(lat_vars))
dimnames(R) <- list(lat_vars, lat_vars)

set_cor <- function(R, a, b, r) { R[a, b] <- r; R[b, a] <- r; R }
R <- set_cor(R, "AGE", "ECOG_0_1", -0.18)             # older -> worse PS
R <- set_cor(R, "AGE", "PRIOR_ADJ_CHEMO", -0.10)
R <- set_cor(R, "LDH", "ECOG_0_1", -0.25)             # higher LDH -> worse PS
R <- set_cor(R, "LDH", "SINGLE_MET_SITE", -0.30)      # higher LDH -> more sites
R <- set_cor(R, "SINGLE_MET_SITE", "LIVER_ONLY_METS", 0.55)
R <- set_cor(R, "PRIOR_ADJ_CHEMO", "PRIOR_SURGERY", 0.22)
R <- set_cor(R, "PRIMARY_COLON", "SINGLE_MET_SITE", 0.08)
R <- set_cor(R, "ECOG_0_1", "SINGLE_MET_SITE", 0.12)
R <- set_cor(R, "SEX_MALE", "PRIMARY_COLON", -0.06)

stopifnot(all(eigen(R, only.values = TRUE)$values > 0))   # positive definite


# ---- helpers -----------------------------------------------------------------

rmvnorm_base <- function(n, R) {
  L <- chol(R)
  matrix(rnorm(n * ncol(R)), n, ncol(R)) %*% L
}

sim_covariates <- function(n, arm) {
  Z <- rmvnorm_base(n, R)
  colnames(Z) <- lat_vars

  out <- data.frame(
    AGE = round(AGE_MEAN[[arm]] + AGE_SD * Z[, "AGE"])
  )
  out$AGE <- pmin(pmax(out$AGE, 22), 88)          # keep ages plausible
  out$AGE_LE65 <- as.integer(out$AGE <= 65)

  out$LDH <- round(LDH_MEAN[[arm]] + LDH_SD * Z[, "LDH"])
  out$LDH <- pmax(out$LDH, 80)                    # no implausible lab values

  for (v in PREV$covariate) {
    p <- PREV[[arm]][PREV$covariate == v]
    # threshold the latent normal so that P(X = 1) = p
    out[[v]] <- as.integer(Z[, v] > qnorm(1 - p))
  }
  out
}

# Weibull PH survival time: S(t) = exp(-scale_i * t^shape), scale_i = scale*exp(eta)
rweibull_ph <- function(n, shape, scale_i) {
  (-log(runif(n)) / scale_i)^(1 / shape)
}

sim_survival <- function(cov_df, treat_z) {
  # treat_z = 1 (comparator) multiplies the hazard by 1 / HR_TRUE
  eta <- as.vector(as.matrix(cov_df[, names(BETA), drop = FALSE]) %*% BETA) +
    log(1 / HR_TRUE) * treat_z
  rweibull_ph(nrow(cov_df), WEIB_SHAPE, WEIB_SCALE * exp(eta))
}


# ---- 1. Intervention arm: full IPD -------------------------------------------

cov_int <- sim_covariates(N_INTERVENTION, "intervention")
event_time_int <- sim_survival(cov_int, treat_z = 0)

dropout_int <- runif(N_INTERVENTION, 0, DROPOUT_MAX_INTERVENTION)
censor_time_int <- pmin(dropout_int, ADMIN_CENSOR_INTERVENTION)

os_months <- pmin(event_time_int, censor_time_int)
os_event  <- as.integer(event_time_int <= censor_time_int)

ipd <- data.frame(
  SUBJID = sprintf("SYN-%04d", seq_len(N_INTERVENTION)),
  ARM    = "Intervention (synthetic)",
  AGE_LE65         = cov_int$AGE_LE65,          # 1 = age <= 65
  LDH              = cov_int$LDH,               # U/L
  SEX_MALE         = cov_int$SEX_MALE,          # 1 = male
  ECOG_0_1         = cov_int$ECOG_0_1,          # 1 = ECOG 0-1, 0 = ECOG 2
  PRIMARY_COLON    = cov_int$PRIMARY_COLON,     # 1 = colon, 0 = rectal
  SINGLE_MET_SITE  = cov_int$SINGLE_MET_SITE,   # 1 = one metastatic site
  PRIOR_ADJ_CHEMO  = cov_int$PRIOR_ADJ_CHEMO,   # 1 = prior adjuvant chemotherapy
  PRIOR_SURGERY    = cov_int$PRIOR_SURGERY,     # 1 = prior surgery
  LIVER_ONLY_METS  = cov_int$LIVER_ONLY_METS,   # 1 = liver-only; not adjusted for (overlaps SINGLE_MET_SITE)
  OS_months = round(os_months, 4),
  OS_days   = round(os_months * 30.4375),       # unused; shows the days-to-months conversion
  OS_event  = os_event,                         # 1 = died, 0 = censored
  stringsAsFactors = FALSE
)

write.csv(ipd, file.path(OUT, "example_ipd_intervention.csv"), row.names = FALSE)


# ---- 2. Comparator arm: keep only what a paper reports (KM curve, covariate table, N)

cov_comp <- sim_covariates(N_COMPARATOR, "comparator")
event_time_comp <- sim_survival(cov_comp, treat_z = 1)

dropout_comp <- runif(N_COMPARATOR, 0, 80)
censor_time_comp <- pmin(dropout_comp, COMPARATOR_CURVE_MAX_FU)

comp_time   <- pmin(event_time_comp, censor_time_comp)
comp_status <- as.integer(event_time_comp <= censor_time_comp)

# (a) pseudo-IPD, as from Guyot reconstruction of the digitised curve (recommended input)
pseudo_ipd <- data.frame(
  time   = round(comp_time, 4),
  status = comp_status,
  treat  = 0
)
pseudo_ipd <- pseudo_ipd[order(pseudo_ipd$time), ]
write.csv(pseudo_ipd, file.path(OUT, "example_comparator_pseudo_ipd.csv"),
          row.names = FALSE)

# (b) the KM curve itself (alternative input)
library(survival)
km <- survfit(Surv(time, status) ~ 1, data = pseudo_ipd)
km_curve <- data.frame(
  time      = round(c(0, km$time), 4),
  surv_prob = round(c(1, km$surv), 6)
)
km_curve <- km_curve[!duplicated(km_curve$time), ]
write.csv(km_curve, file.path(OUT, "example_comparator_km_digitised.csv"),
          row.names = FALSE)

# (c) published covariate table, rounded as a paper would report it
comp_pub <- data.frame(
  STUDY = "Comparator study (synthetic)",
  N     = N_COMPARATOR,
  SEX_MALE        = round(mean(cov_comp$SEX_MALE), 2),
  AGE_LE65        = round(mean(cov_comp$AGE_LE65), 2),
  ECOG_0_1        = round(mean(cov_comp$ECOG_0_1), 2),
  PRIMARY_COLON   = round(mean(cov_comp$PRIMARY_COLON), 2),
  SINGLE_MET_SITE = round(mean(cov_comp$SINGLE_MET_SITE), 2),
  PRIOR_ADJ_CHEMO = round(mean(cov_comp$PRIOR_ADJ_CHEMO), 2),
  PRIOR_SURGERY   = round(mean(cov_comp$PRIOR_SURGERY), 2),
  LIVER_ONLY_METS = round(mean(cov_comp$LIVER_ONLY_METS), 2),
  LDH           = round(mean(cov_comp$LDH), 1),
  LDH_sd          = round(sd(cov_comp$LDH), 1),
  stringsAsFactors = FALSE
)
write.csv(comp_pub, file.path(OUT, "example_comparator_covariates.csv"),
          row.names = FALSE)

# 03_run_analysis.R  --  edit the settings below, then run from the stc_tool folder: Rscript R/03_run_analysis.R
# install.packages(c("survival", "copula", "ggplot2"))

ROOT <- "."   # path to the stc_tool folder
source(file.path(ROOT, "R", "01_stc_functions.R"))
source(file.path(ROOT, "R", "02_results_tables.R"))

# ---- settings ----------------------------------------------------------------
DATA_DIR             <- file.path(ROOT, "example_data")   # "your_data" holds templates for your own three files
FILE_IPD             <- file.path(DATA_DIR, "example_ipd_intervention.csv")
FILE_COMPARATOR      <- file.path(DATA_DIR, "example_comparator_pseudo_ipd.csv")
FILE_COMPARATOR_COVS <- file.path(DATA_DIR, "example_comparator_covariates.csv")
OUT_DIR              <- file.path(ROOT, "output")

COMPARATOR_INPUT <- "pseudo_ipd"   # "pseudo_ipd" (time, status) or "km_curve" (time, surv_prob)
COMPARATOR_N     <- NULL           # published arm size; required for "km_curve"

TIME_VAR   <- "OS_months"          # same time scale as the comparator curve
STATUS_VAR <- "OS_event"           # 1 = event, 0 = censored
TIME_UNIT  <- "months"             # label for tables and figure

COVARIATES <- c("SEX_MALE", "AGE_LE65", "ECOG_0_1", "PRIMARY_COLON",   
                "SINGLE_MET_SITE", "PRIOR_ADJ_CHEMO", "PRIOR_SURGERY")

OUTCOME_TIME     <- 24      
N_BOOT           <- 1000    # 50 while setting up
USE_BOOTSTRAP_SE <- TRUE
SEED             <- 12345
INCLUDE_NAIVE    <- TRUE
# ---- end of settings ---------------------------------------------------------


dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)

ipd_raw <- read.csv(FILE_IPD, stringsAsFactors = FALSE)
.is_binary <- vapply(COVARIATES, function(v) all(ipd_raw[[v]][!is.na(ipd_raw[[v]])] %in% c(0, 1)),
                     logical(1))
COVARIATES_ORDERED <- c(COVARIATES[!.is_binary], COVARIATES[.is_binary])

ipd_trial1 <- data.frame(
  time   = as.numeric(ipd_raw[[TIME_VAR]]),
  status = as.numeric(ipd_raw[[STATUS_VAR]]),
  treat  = 1,
  ipd_raw[, COVARIATES_ORDERED, drop = FALSE]
)

comp_raw <- read.csv(FILE_COMPARATOR, stringsAsFactors = FALSE)

if (COMPARATOR_INPUT == "pseudo_ipd") {
  agd_trial2 <- aggregate_trial2_km(data.frame(
    time = as.numeric(comp_raw$time), status = as.numeric(comp_raw$status), treat = 0))
  if (!is.null(COMPARATOR_N)) agd_trial2$n_total <- COMPARATOR_N
} else {
  agd_trial2 <- data.frame(time = as.numeric(comp_raw$time),
                           surv_prob = as.numeric(comp_raw$surv_prob),
                           n_total = COMPARATOR_N)
  agd_trial2 <- agd_trial2[order(agd_trial2$time), ]
}

comp_cov <- read.csv(FILE_COMPARATOR_COVS, stringsAsFactors = FALSE)

for (v in COVARIATES) {
  if (all(ipd_trial1[[v]][!is.na(ipd_trial1[[v]])] %in% c(0, 1))) {
    agd_trial2[[paste0(v, "_prob")]] <- as.numeric(comp_cov[[v]][1])
  } else {
    agd_trial2[[paste0(v, "_mean")]] <- as.numeric(comp_cov[[v]][1])
    agd_trial2[[paste0(v, "_sd")]]   <- as.numeric(comp_cov[[paste0(v, "_sd")]][1])
  }
}

if (is.null(OUTCOME_TIME)) OUTCOME_TIME <- floor(max(agd_trial2$time, na.rm = TRUE))

message("Running STC",
        if (USE_BOOTSTRAP_SE) paste0(" (", N_BOOT, " bootstrap replicates)") else "",
        " ...")

stc_result <- conduct_stc_tte(
  ipd_trial1       = ipd_trial1,
  agd_trial2       = agd_trial2,
  time_pred        = sort(unique(c(0, agd_trial2$time[is.finite(agd_trial2$time)]))),
  cor_mat_target   = cor(ipd_trial1[, COVARIATES_ORDERED, drop = FALSE]),
  outcome_time     = OUTCOME_TIME,
  n_boot_stc       = N_BOOT,
  use_bootstrap_se = USE_BOOTSTRAP_SE
)

naive_result <- if (INCLUDE_NAIVE) {
  stc_naive_comparison(ipd_trial1, stc_result$pseudoIPD_trial2, OUTCOME_TIME)
} else NULL

table1_baseline <- stc_baseline_table(ipd_trial1, agd_trial2, COVARIATES_ORDERED,
                                      simulated_cov = stc_result$simulated_cov)
table2_cox      <- stc_cox_table(stc_result$cox_model)
table3_numbers  <- stc_results_table(stc_result, naive_result)
table3_results  <- stc_format_table(table3_numbers, OUTCOME_TIME, TIME_UNIT)
table4_overlap  <- stc_overlap_table(ipd_trial1, stc_result$simulated_cov,
                                     COVARIATES_ORDERED)

write.csv(table1_baseline, file.path(OUT_DIR, "table1_baseline.csv"), row.names = FALSE)
write.csv(table2_cox,      file.path(OUT_DIR, "table2_outcome_model.csv"), row.names = FALSE)
write.csv(table3_results,  file.path(OUT_DIR, "table3_results.csv"), row.names = FALSE)
write.csv(table4_overlap,  file.path(OUT_DIR, "table4_overlap.csv"), row.names = FALSE)

p <- stc_km_plot(ipd_trial1, stc_result, OUTCOME_TIME,
                 x_label = paste0("Time (", TIME_UNIT, ")"))
if (!is.null(p)) {
  ggplot2::ggsave(file.path(OUT_DIR, "km_curves.png"), p, width = 9, height = 6, dpi = 300)
}

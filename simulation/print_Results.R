rm(list = ls())

args_file <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_file, value = TRUE)
if (length(file_arg) > 0) {
  script_dir_run <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  script_dir_run <- getwd()
}
setwd(script_dir_run)

source("0_simulation_parameters.R")
source("3_Output_functions.R")

result_files <- c(
  "fixed_truth_summary.csv",
  "stc_results.csv",
  "bias_results.csv",
  "unadjusted_results.csv",
  "performance_metrics.csv",
  "unadjusted_metrics.csv",
  "performance_metrics_all_methods.csv",
  "results_comparison.csv",
  "censoring_summary.csv",
  "summary_metrics.csv"
)

existing_files <- result_files[file.exists(file.path(output_dir, result_files))]
for (nm in existing_files) {
  cat("\n---", nm, "---\n")
  dat <- read.csv(file.path(output_dir, nm))
  print(utils::head(dat, 10))
}

if (length(existing_files) == 0) {
  cat("No result CSVs found yet. Run Run.R first.\n")
}

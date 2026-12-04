rm(list = ls())

args_file <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_file, value = TRUE)
if (length(file_arg) > 0) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  script_dir <- getwd()
}
setwd(script_dir)

library(ggplot2)
#########################################################################

results_root <- Sys.getenv("STC_RESULTS_ROOT", unset = file.path(script_dir, "results"))
fig_dir <- file.path(results_root, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

parse_scenario <- function(path) {
  scenario_dir <- basename(dirname(path))
  parts <- strsplit(scenario_dir, "_")[[1]]

  suffix_str <- if (length(parts) > 7) paste(parts[8:length(parts)], collapse = "_") else ""
  hr_level <- if (grepl("HR0.8", suffix_str)) "HR~0.8" else "HR~current"
  em_level <- if (grepl("noEM", suffix_str)) "noEM" else if (grepl("smallEM", suffix_str)) "smallEM" else "largeEM"

  data.frame(
    scenario_dir = scenario_dir,
    scenario_id = as.integer(sub("^scenario_", "", paste(parts[1], parts[2], sep = "_"))),
    N = sub("^N", "", parts[3]),
    overlap = parts[4],
    censoring = sub("^cens", "", parts[5]),
    admin = paste0(sub("^admin", "", parts[6]), "/", parts[7]),
    hr_level = hr_level,
    em_level = em_level,
    stringsAsFactors = FALSE
  )
}

read_metrics <- function(run_type) {
  metric_files <- list.files(
    file.path(results_root, run_type),
    pattern = "^performance_metrics\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(metric_files) == 0) {
    return(data.frame())
  }

  all_metrics <- do.call(rbind, lapply(metric_files, function(path) {
    metrics <- read.csv(path, stringsAsFactors = FALSE)
    truth_file <- file.path(dirname(path), "fixed_truth_summary.csv")
    hr_true <- if (file.exists(truth_file)) {
      read.csv(truth_file, stringsAsFactors = FALSE)$hr_true[1]
    } else {
      NA_real_
    }
    cbind(parse_scenario(path), run_type = run_type, hr_true = hr_true, metrics)
  }))

  all_metrics$scenario_id <- as.integer(all_metrics$scenario_id)
  all_metrics <- all_metrics[order(all_metrics$scenario_id, all_metrics$endpoint), ]
  all_metrics$scenario_label <- with(
    all_metrics,
    paste0("N=", N, " | ", overlap, " | C=", censoring, " | A=", admin)
  )
  all_metrics$scenario_label <- factor(
    all_metrics$scenario_label,
    levels = unique(all_metrics$scenario_label[order(all_metrics$scenario_id)])
  )
  all_metrics$endpoint <- factor(all_metrics$endpoint, levels = c("HR", "RMST_diff", "Survival_diff"))
  all_metrics
}

plot_endpoint_bias <- function(plot_data, endpoint_name, y_label, file_stub, run_types_to_keep, title = "") {
  endpoint_data <- plot_data[plot_data$endpoint == endpoint_name, ]
  endpoint_data$run_type <- sub("_10yr$", "", endpoint_data$run_type)
  endpoint_data <- endpoint_data[endpoint_data$run_type %in% run_types_to_keep, ]
  endpoint_data$situation <- with(
    endpoint_data,
    paste0("Overlap (", ifelse(overlap == "good", "large", "small"), ")\n",
           "n = ", N)
  )
  endpoint_data$situation <- factor(
    endpoint_data$situation,
    levels = c("Overlap (large)\nn = 200",
               "Overlap (small)\nn = 200",
               "Overlap (large)\nn = 1000",
               "Overlap (small)\nn = 1000")
  )
  endpoint_data$admin <- factor(
    endpoint_data$admin,
    levels = c("3/3", "5/3", "10/3"),
    labels = c("IPD 3 years\nAgD 3 years",
               "IPD 5 years\nAgD 3 years",
               "IPD 10 years\nAgD 3 years")
  )
  endpoint_data$censoring_label <- factor(
    endpoint_data$censoring,
    levels = c("20pct", "5pct"),
    labels = c("Uniform censoring 20%", "Uniform censoring 5%")
  )
  endpoint_data$run_type <- factor(
    endpoint_data$run_type,
    levels = c("boot1000", "no_boot"),
    labels = c("Bootstrap", "No bootstrap")
  )
  endpoint_data <- endpoint_data[order(endpoint_data$situation,
                                       endpoint_data$admin,
                                       endpoint_data$censoring_label,
                                       endpoint_data$run_type), ]

  p <- ggplot(endpoint_data, aes(x = censoring_label, y = bias, color = run_type)) +
    geom_linerange(aes(ymin = bias - 1.96 * bias_mcse,
                       ymax = bias + 1.96 * bias_mcse),
                   linewidth = 0.8,
                   position = position_dodge(width = 0.5)) +
    geom_point(size = 1.8, position = position_dodge(width = 0.5)) +
    geom_hline(yintercept = 0, linetype = 2) +
    facet_grid(admin ~ situation) +
    coord_flip() +
    scale_color_manual(
      "Run",
      values = c("No bootstrap" = "orange", "Bootstrap" = "skyblue"),
      breaks = c("No bootstrap", "Bootstrap")
    ) +
    labs(x = "", y = y_label, title = title) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.title.position = "plot",
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(size = 8),
      axis.title = element_text(size = 10, face = "bold"),
      strip.background = element_rect(fill = "lightgrey"),
      strip.text = element_text(face = "bold"),
      strip.text.y = element_text(angle = 270),
      panel.spacing = unit(0.45, "lines")
    )

  ggsave(file.path(fig_dir, paste0(file_stub, ".tiff")), p, width = 10, height = 5.8, dpi = 300)
  ggsave(file.path(fig_dir, paste0(file_stub, ".pdf")), p, width = 10, height = 5.8)
}

plot_endpoint_coverage <- function(plot_data, endpoint_name, file_stub, run_types_to_keep, title = "") {
  endpoint_data <- plot_data[plot_data$endpoint == endpoint_name, ]
  endpoint_data$run_type <- sub("_10yr$", "", endpoint_data$run_type)
  endpoint_data <- endpoint_data[endpoint_data$run_type %in% run_types_to_keep, ]
  endpoint_data$situation <- with(
    endpoint_data,
    paste0("Overlap (", ifelse(overlap == "good", "large", "small"), ")\n",
           "n = ", N)
  )
  endpoint_data$situation <- factor(
    endpoint_data$situation,
    levels = c("Overlap (large)\nn = 200",
               "Overlap (small)\nn = 200",
               "Overlap (large)\nn = 1000",
               "Overlap (small)\nn = 1000")
  )
  endpoint_data$admin <- factor(
    endpoint_data$admin,
    levels = c("3/3", "5/3", "10/3"),
    labels = c("IPD 3 years\nAgD 3 years",
               "IPD 5 years\nAgD 3 years",
               "IPD 10 years\nAgD 3 years")
  )
  endpoint_data$censoring_label <- factor(
    endpoint_data$censoring,
    levels = c("20pct", "5pct"),
    labels = c("Uniform censoring 20%", "Uniform censoring 5%")
  )
  endpoint_data$run_type <- factor(
    endpoint_data$run_type,
    levels = c("boot1000", "no_boot"),
    labels = c("Bootstrap", "No bootstrap")
  )

  p <- ggplot(endpoint_data, aes(x = censoring_label, y = coverage, color = run_type)) +
    geom_linerange(aes(ymin = coverage - 1.96 * coverage_mcse,
                       ymax = coverage + 1.96 * coverage_mcse),
                   linewidth = 0.8,
                   position = position_dodge(width = 0.5)) +
    geom_point(size = 1.8, position = position_dodge(width = 0.5)) +
    geom_hline(yintercept = 0.95, linetype = 2) +
    scale_y_continuous(breaks = c(0.75, 0.80, 0.85, 0.90, 0.95, 1.00)) +
    facet_grid(admin ~ situation) +
    coord_flip(ylim = c(0.75, 1.00)) +
    scale_color_manual(
      "Run",
      values = c("No bootstrap" = "orange", "Bootstrap" = "skyblue"),
      breaks = c("No bootstrap", "Bootstrap")
    ) +
    labs(x = "", y = "Coverage", title = title) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.title.position = "plot",
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(size = 8),
      axis.title = element_text(size = 10, face = "bold"),
      strip.background = element_rect(fill = "lightgrey"),
      strip.text = element_text(face = "bold"),
      strip.text.y = element_text(angle = 270),
      panel.spacing = unit(0.45, "lines")
    )

  ggsave(file.path(fig_dir, paste0(file_stub, ".tiff")), p, width = 10, height = 5.8, dpi = 300)
  ggsave(file.path(fig_dir, paste0(file_stub, ".pdf")), p, width = 10, height = 5.8)
}

plot_all_bias <- function(plot_data, file_stub, title = "") {
  pd <- plot_data

  pd$situation <- with(pd,
    paste0("Overlap (", ifelse(overlap == "good", "large", "small"), ")\nn = ", N)
  )
  pd$situation <- factor(pd$situation,
    levels = c("Overlap (large)\nn = 200",
               "Overlap (small)\nn = 200",
               "Overlap (large)\nn = 1000",
               "Overlap (small)\nn = 1000")
  )
  pd$admin <- factor(pd$admin,
    levels = c("3/3", "5/3", "10/3"),
    labels = c("IPD 3yr / AgD 3yr", "IPD 5yr / AgD 3yr", "IPD 10yr / AgD 3yr")
  )
  pd$run_type <- sub("_10yr$", "", pd$run_type)
  pd$run_type <- factor(pd$run_type,
    levels = c("no_boot", "boot1000"),
    labels = c("No bootstrap", "Bootstrap")
  )
  pd$endpoint <- factor(pd$endpoint,
    levels = c("HR", "RMST_diff", "Survival_diff"),
    labels = c("HR", "RMST diff", "Survival prob diff")
  )

  # Bias is a property of the point estimate, which is the same in the bootstrap and no-bootstrap runs (bootstrap only changes the SE), so the two runs give identical bias for every endpoint. Keep one run only.
  pd <- pd[pd$run_type == "No bootstrap", ]

  # Build a single row-label: censoring group + endpoint
  cens_short <- ifelse(pd$censoring == "5pct", "C=5%", "C=20%")
  ep_short   <- c("HR" = "HR", "RMST diff" = "RMST", "Survival prob diff" = "Surv")[
    as.character(pd$endpoint)]
  pd$x_group <- paste0(cens_short, " | ", ep_short)

  # Factor levels: first = bottom of plot, last = top (coord_flip)
  # Desired top-to-bottom: C=5% HR, RMST, Surv
  #                        [separator]
  #                        C=20% HR, RMST, Surv
  row_levels <- c(
    "C=20% | Surv", "C=20% | RMST", "C=20% | HR",
    "C=5% | Surv",  "C=5% | RMST",  "C=5% | HR"
  )
  pd$x_group <- factor(pd$x_group, levels = row_levels)

  endpoint_colors <- c(
    "HR"                 = "#C0392B",
    "RMST diff"          = "#2980B9",
    "Survival prob diff" = "#27AE60"
  )

  # Place the censoring label at the middle row of each 3-item group
  x_labels <- setNames(rep("", length(row_levels)), row_levels)
  x_labels["C=5% | RMST"]  <- "Uniform censoring 5%"
  x_labels["C=20% | RMST"] <- "Uniform censoring 20%"

  p <- ggplot(pd, aes(x = x_group, y = bias, color = endpoint)) +
    geom_linerange(
      aes(ymin = bias - 1.96 * bias_mcse, ymax = bias + 1.96 * bias_mcse),
      linewidth = 0.7
    ) +
    geom_point(size = 2.2, shape = 16) +
    # dotted separator between the two censoring groups (between levels 3 and 4)
    geom_vline(xintercept = 3.5, color = "grey50", linetype = "dotted", linewidth = 0.6) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey30") +
    facet_grid(admin ~ situation) +
    coord_flip() +
    scale_x_discrete(labels = x_labels) +
    scale_color_manual("Endpoint", values = endpoint_colors) +
    labs(x = "", y = "Bias", title = title) +
    theme_bw() +
    theme(
      plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.title.position = "plot",
      axis.text.y  = element_text(size = 8, angle = 90, hjust = 0.5, vjust = 0.5),
      axis.text.x  = element_text(size = 8),
      axis.title   = element_text(size = 10, face = "bold"),
      strip.background = element_rect(fill = "lightgrey"),
      strip.text   = element_text(face = "bold", size = 9),
      strip.text.y = element_text(angle = 270),
      panel.spacing = unit(0.5, "lines"),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.text  = element_text(size = 9),
      legend.title = element_text(size = 9, face = "bold"),
      legend.key.size = unit(0.5, "cm"),
      plot.margin = margin(6, 6, 6, 6)
    )

  ggsave(file.path(fig_dir, paste0(file_stub, ".tiff")), p, width = 11, height = 8.5, dpi = 300)
  ggsave(file.path(fig_dir, paste0(file_stub, ".pdf")),  p, width = 11, height = 8.5)
}

plot_all_coverage <- function(plot_data, file_stub, title = "") {
  pd <- plot_data

  pd$situation <- with(pd,
    paste0("Overlap (", ifelse(overlap == "good", "large", "small"), ")\nn = ", N)
  )
  pd$situation <- factor(pd$situation,
    levels = c("Overlap (large)\nn = 200",
               "Overlap (small)\nn = 200",
               "Overlap (large)\nn = 1000",
               "Overlap (small)\nn = 1000")
  )
  pd$admin <- factor(pd$admin,
    levels = c("3/3", "5/3", "10/3"),
    labels = c("IPD 3yr / AgD 3yr", "IPD 5yr / AgD 3yr", "IPD 10yr / AgD 3yr")
  )
  pd$run_type <- sub("_10yr$", "", pd$run_type)
  pd$run_type <- factor(pd$run_type,
    levels = c("no_boot", "boot1000"),
    labels = c("No bootstrap", "Bootstrap")
  )
  pd$endpoint <- factor(pd$endpoint,
    levels = c("HR", "RMST_diff", "Survival_diff"),
    labels = c("HR", "RMST diff", "Survival prob diff")
  )

  pd <- pd[!(pd$endpoint == "HR" & pd$run_type == "Bootstrap"), ]

  cens_short <- ifelse(pd$censoring == "5pct", "C=5%", "C=20%")
  ep_short   <- c("HR" = "HR", "RMST diff" = "RMST", "Survival prob diff" = "Surv")[
    as.character(pd$endpoint)]
  run_short  <- c("No bootstrap" = "no", "Bootstrap" = "boot")[
    as.character(pd$run_type)]

  pd$x_group <- ifelse(
    pd$endpoint == "HR",
    paste0(cens_short, " | HR"),
    paste0(cens_short, " | ", ep_short, " (", run_short, ")")
  )

  row_levels <- c(
    "C=20% | Surv (boot)", "C=20% | Surv (no)",
    "C=20% | RMST (boot)", "C=20% | RMST (no)",
    "C=20% | HR",
    "C=5% | Surv (boot)",  "C=5% | Surv (no)",
    "C=5% | RMST (boot)",  "C=5% | RMST (no)",
    "C=5% | HR"
  )
  pd$x_group <- factor(pd$x_group, levels = row_levels)

  endpoint_colors <- c(
    "HR"                 = "#C0392B",
    "RMST diff"          = "#2980B9",
    "Survival prob diff" = "#27AE60"
  )
  endpoint_shapes <- c("No bootstrap" = 16, "Bootstrap" = 17)

  x_labels <- setNames(rep("", length(row_levels)), row_levels)
  x_labels["C=5% | RMST (boot)"]  <- "Uniform censoring 5%"
  x_labels["C=20% | RMST (boot)"] <- "Uniform censoring 20%"

  p <- ggplot(pd, aes(x = x_group, y = coverage, color = endpoint, shape = run_type)) +
    geom_linerange(
      aes(ymin = coverage - 1.96 * coverage_mcse,
          ymax = coverage + 1.96 * coverage_mcse),
      linewidth = 0.7
    ) +
    geom_point(size = 2.2) +
    geom_vline(xintercept = 5.5, color = "grey50", linetype = "dotted", linewidth = 0.6) +
    geom_hline(yintercept = 0.95, linetype = 2, color = "grey30") +
    facet_grid(admin ~ situation) +
    coord_flip(ylim = c(0.75, 1.00)) +
    scale_y_continuous(breaks = c(0.75, 0.80, 0.85, 0.90, 0.95, 1.00)) +
    scale_x_discrete(labels = x_labels) +
    scale_color_manual("Endpoint", values = endpoint_colors) +
    scale_shape_manual("Run", values = endpoint_shapes) +
    labs(x = "", y = "Coverage", title = title) +
    theme_bw() +
    theme(
      plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.title.position = "plot",
      axis.text.y  = element_text(size = 8, angle = 90, hjust = 0.5, vjust = 0.5),
      axis.text.x  = element_text(size = 8),
      axis.title   = element_text(size = 10, face = "bold"),
      strip.background = element_rect(fill = "lightgrey"),
      strip.text   = element_text(face = "bold", size = 9),
      strip.text.y = element_text(angle = 270),
      panel.spacing = unit(0.5, "lines"),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.text  = element_text(size = 9),
      legend.title = element_text(size = 9, face = "bold"),
      legend.key.size = unit(0.5, "cm"),
      plot.margin = margin(6, 6, 6, 6)
    )

  ggsave(file.path(fig_dir, paste0(file_stub, ".tiff")), p, width = 11, height = 8.5, dpi = 300)
  ggsave(file.path(fig_dir, paste0(file_stub, ".pdf")),  p, width = 11, height = 8.5)
}

# For each endpoint we keep a single "primary" run for the SE comparison: the marginal HR is obtained directly from the Cox model (no bootstrap is used for its SE), while the RMST and survival-probability differences use the bootstrap standard error. This matches the SE source described in Section 3.2/3.4 and avoids plotting a spurious run_type contrast for a quantity (empirical vs model SE) that isn't about bootstrap vs no-bootstrap.
primary_run_for_endpoint <- c(
  "HR" = "no_boot",
  "RMST_diff" = "boot1000",
  "Survival_diff" = "boot1000"
)

plot_all_se <- function(plot_data, file_stub, title = "") {
  pd <- plot_data
  pd$run_type <- sub("_10yr$", "", pd$run_type)

  keep <- mapply(function(ep, rt) rt == primary_run_for_endpoint[ep],
                  as.character(pd$endpoint), as.character(pd$run_type))
  pd <- pd[keep, ]

  pd$situation <- with(pd,
    paste0("Overlap (", ifelse(overlap == "good", "large", "small"), ")\nn = ", N)
  )
  pd$situation <- factor(pd$situation,
    levels = c("Overlap (large)\nn = 200",
               "Overlap (small)\nn = 200",
               "Overlap (large)\nn = 1000",
               "Overlap (small)\nn = 1000")
  )
  pd$admin <- factor(pd$admin,
    levels = c("3/3", "5/3", "10/3"),
    labels = c("IPD 3yr / AgD 3yr", "IPD 5yr / AgD 3yr", "IPD 10yr / AgD 3yr")
  )
  pd$endpoint <- factor(pd$endpoint,
    levels = c("HR", "RMST_diff", "Survival_diff"),
    labels = c("HR", "RMST diff", "Survival prob diff")
  )

  # Reshape wide (emp_se, mod_se) to long (se_type, se_value, se_mcse) so empirical and model SE can be plotted as two series per row.
  pd_emp <- data.frame(pd, se_type = "Empirical", se_value = pd$emp_se, se_mcse = pd$emp_se_mcse)
  pd_mod <- data.frame(pd, se_type = "Model", se_value = pd$mod_se, se_mcse = pd$mod_se_mcse)
  pd_long <- rbind(pd_emp, pd_mod)
  pd_long$se_type <- factor(pd_long$se_type, levels = c("Empirical", "Model"))

  cens_short <- ifelse(pd_long$censoring == "5pct", "C=5%", "C=20%")
  ep_short   <- c("HR" = "HR", "RMST diff" = "RMST", "Survival prob diff" = "Surv")[
    as.character(pd_long$endpoint)]
  pd_long$x_group <- paste0(cens_short, " | ", ep_short)

  row_levels <- c(
    "C=20% | Surv", "C=20% | RMST", "C=20% | HR",
    "C=5% | Surv",  "C=5% | RMST",  "C=5% | HR"
  )
  pd_long$x_group <- factor(pd_long$x_group, levels = row_levels)

  se_type_colors <- c("Empirical" = "orange", "Model" = "skyblue")
  se_type_shapes <- c("Empirical" = 16, "Model" = 17)

  x_labels <- setNames(rep("", length(row_levels)), row_levels)
  x_labels["C=5% | RMST"]  <- "Uniform censoring 5%"
  x_labels["C=20% | RMST"] <- "Uniform censoring 20%"

  p <- ggplot(pd_long, aes(x = x_group, y = se_value, color = se_type, shape = se_type)) +
    geom_linerange(
      aes(ymin = se_value - 1.96 * se_mcse, ymax = se_value + 1.96 * se_mcse),
      linewidth = 0.7,
      position = position_dodge(width = 0.5)
    ) +
    geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
    geom_vline(xintercept = 3.5, color = "grey50", linetype = "dotted", linewidth = 0.6) +
    facet_grid(admin ~ situation) +
    coord_flip() +
    scale_x_discrete(labels = x_labels) +
    scale_color_manual("Standard error", values = se_type_colors) +
    scale_shape_manual("Standard error", values = se_type_shapes) +
    labs(x = "", y = "Standard error", title = title) +
    theme_bw() +
    theme(
      plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.title.position = "plot",
      axis.text.y  = element_text(size = 8, angle = 90, hjust = 0.5, vjust = 0.5),
      axis.text.x  = element_text(size = 8),
      axis.title   = element_text(size = 10, face = "bold"),
      strip.background = element_rect(fill = "lightgrey"),
      strip.text   = element_text(face = "bold", size = 9),
      strip.text.y = element_text(angle = 270),
      panel.spacing = unit(0.5, "lines"),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.text  = element_text(size = 9),
      legend.title = element_text(size = 9, face = "bold"),
      legend.key.size = unit(0.5, "cm"),
      plot.margin = margin(6, 6, 6, 6)
    )

  ggsave(file.path(fig_dir, paste0(file_stub, ".tiff")), p, width = 11, height = 8.5, dpi = 300)
  ggsave(file.path(fig_dir, paste0(file_stub, ".pdf")),  p, width = 11, height = 8.5)
}

run_types <- c("boot1000", "no_boot")
all_plot_data <- do.call(rbind, lapply(run_types, read_metrics))
write.csv(all_plot_data, file.path(fig_dir, "plotting_metrics_all.csv"), row.names = FALSE)

em_labels  <- c(largeEM = "Large EM (beta=-0.3)",
                smallEM = "Small EM (beta=-0.1)",
                noEM    = "No EM (beta=0)")
hr_labels  <- c("HR~current" = "HR current", "HR~0.8" = "HR~0.8")

em_title_map <- c(
  largeEM = "Large effect modifier (beta = -0.3)",
  smallEM = "Small effect modifier (beta = -0.1)",
  noEM    = "No effect modifier (beta = 0)"
)
hr_title_map <- c(
  "HR~current" = "HR ~ current",
  "HR~0.8"     = "HR ~ 0.8"
)

if (nrow(all_plot_data) > 0) {
  for (hr in names(hr_labels)) {
    for (em in names(em_labels)) {
      combo_data <- all_plot_data[all_plot_data$hr_level == hr & all_plot_data$em_level == em, ]
      if (nrow(combo_data) == 0) next

      stub <- paste0("_", gsub("[^a-zA-Z0-9]", "", hr), "_", em)
      hr_vals  <- combo_data$hr_true[!duplicated(combo_data$scenario_id)]
      hr_mean  <- sprintf("%.2f", mean(hr_vals, na.rm = TRUE))
      hr_label <- paste0("HR ~ ", hr_mean)
      tag  <- paste0(em_title_map[em], "  |  ", hr_label)

      plot_all_bias(combo_data, paste0("bias_all_endpoints", stub),
                    title = paste0("Bias - all endpoints  |  ", tag))
      plot_all_coverage(combo_data, paste0("coverage_all_endpoints", stub),
                        title = paste0("Coverage - all endpoints  |  ", tag))
      plot_all_se(combo_data, paste0("se_all_endpoints", stub),
                  title = paste0("Empirical vs model SE - all endpoints  |  ", tag))

      plot_endpoint_bias(
        plot_data = combo_data, endpoint_name = "HR",
        y_label = "Bias in HR",
        file_stub = paste0("bias_hr_no_boot", stub),
        run_types_to_keep = "no_boot",
        title = paste0("Bias in HR (no bootstrap)  |  ", tag)
      )
      plot_endpoint_bias(
        plot_data = combo_data, endpoint_name = "Survival_diff",
        y_label = "Bias in survival probability difference",
        file_stub = paste0("bias_survival_prob_diff_boot_vs_no_boot", stub),
        run_types_to_keep = c("no_boot", "boot1000"),
        title = paste0("Bias in survival probability difference  |  ", tag)
      )
      plot_endpoint_bias(
        plot_data = combo_data, endpoint_name = "RMST_diff",
        y_label = "Bias in RMST difference",
        file_stub = paste0("bias_rmst_diff_boot_vs_no_boot", stub),
        run_types_to_keep = c("no_boot", "boot1000"),
        title = paste0("Bias in RMST difference  |  ", tag)
      )
      plot_endpoint_coverage(
        plot_data = combo_data, endpoint_name = "HR",
        file_stub = paste0("coverage_hr_no_boot", stub),
        run_types_to_keep = "no_boot",
        title = paste0("Coverage - HR (no bootstrap)  |  ", tag)
      )
      plot_endpoint_coverage(
        plot_data = combo_data, endpoint_name = "Survival_diff",
        file_stub = paste0("coverage_survival_prob_diff_boot_vs_no_boot", stub),
        run_types_to_keep = c("no_boot", "boot1000"),
        title = paste0("Coverage - survival probability difference  |  ", tag)
      )
      plot_endpoint_coverage(
        plot_data = combo_data, endpoint_name = "RMST_diff",
        file_stub = paste0("coverage_rmst_diff_boot_vs_no_boot", stub),
        run_types_to_keep = c("no_boot", "boot1000"),
        title = paste0("Coverage - RMST difference  |  ", tag)
      )
    }
  }
}


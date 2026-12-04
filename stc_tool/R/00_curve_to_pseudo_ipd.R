# ------------------------------------------------------------------------------
# 00_curve_to_pseudo_ipd.R  --  digitised KM curve -> comparator pseudo-IPD (FILE_COMPARATOR in 03_run_analysis.R)
# Input: the published curve digitised (e.g. WebPlotDigitizer) as a two-column CSV

# install.packages("IPDfromKM")
library(IPDfromKM)

# edit this block ---------------------------------------------------------

FILE_DIGITISED <- "your_data/digitised_points.csv"   # columns: time, survival
HAS_HEADER     <- FALSE
N_PUBLISHED    <- 362         # published arm size
FILE_OUT       <- "your_data/comparator_pseudo_ipd.csv"

TIME_RANGE <- c(0.1, 26)      # plot area, drops axis labels and stray points
SURV_RANGE <- c(0.01, 1)

RISK_TIMES   <- NULL          # numbers at risk, if published, e.g. c(0, 6, 12, 18, 24)
RISK_N       <- NULL          # e.g. c(362, 290, 190, 95, 30)
TOTAL_EVENTS <- NULL          # total events, if published

# end of edits ------------------------------------------------------------


raw <- read.csv(FILE_DIGITISED, header = HAS_HEADER)[, 1:2]
colnames(raw) <- c("time", "surv")
plot(raw$time, raw$surv, xlab = "time", ylab = "survival",
     main = "digitised points, raw")

# Clean: plot area only, one point per time, survival non-increasing
km <- raw[raw$time >= TIME_RANGE[1] & raw$time <= TIME_RANGE[2] &
          raw$surv >= SURV_RANGE[1] & raw$surv <= SURV_RANGE[2], ]
km <- unique(km)
km <- km[order(km$time), ]
km <- km[!duplicated(km$time), ]
km$surv <- cummin(km$surv)

plot(km$time, km$surv, type = "s", xlab = "time", ylab = "survival",
     main = "cleaned -- compare this against the published figure")

cat("digitised points:", nrow(raw), "-> cleaned:", nrow(km),
    "| time", round(min(km$time), 2), "to", round(max(km$time), 2),
    "| survival", round(max(km$surv), 3), "to", round(min(km$surv), 3), "\n")

# Guyot reconstruction
prep <- IPDfromKM::preprocess(
  dat        = data.frame(time = km$time, surv = km$surv),
  trisk      = RISK_TIMES,
  nrisk      = RISK_N,
  totalpts   = if (is.null(RISK_N)) N_PUBLISHED else NULL,
  maxy       = 1
)

pseudo <- IPDfromKM::getIPD(prep = prep, armID = 0, tot.events = TOTAL_EVENTS)

plot(pseudo)   # reconstructed and digitised curves should overlap
print(summary(pseudo))

out <- pseudo$IPD[, c("time", "status")]
write.csv(out, FILE_OUT, row.names = FALSE)

cat("\nwrote", nrow(out), "rows to", FILE_OUT,
    "|", sum(out$status), "events,", sum(out$status == 0), "censored\n")

###############################################################################
# Lucky Latitudes and Human Population Expansion -- analysis code
#
# Author : Michael P. Young
# Thesis : Young, M. P. (2026). Lucky Latitudes and Human Population Expansion
#          (M.S. thesis, Archaeology and Cultural Resource Management,
#          Utah State University, Logan, Utah).
# Data   : p3k14c global radiocarbon database (Bird et al. 2022). Downloaded
#          automatically on first run and saved as RawP3Kc14.csv (see
#          "Get the p3k14c data" below and README.md).
#
# HOW TO RUN
#   1. Put this script in its own folder (the data are downloaded there).
#   2. In RStudio: Session > Set Working Directory > To Source File Location
#      (or open the folder as an RStudio project).
#   3. Install the packages listed in README.md, then run the script top to
#      bottom. All output folders are created automatically.
#
# WHAT EACH PART PRODUCES (thesis figure/table numbers in brackets)
#   Part I   : data/KDEs, data/Sumbin, data/Percapita, data/Percapita200,
#              data/Percapita2, Plots/Part1 (diagnostic SPD/KDE plots)
#   Part II  : FinalSIFigs/ (per-region growth and 3-panel figures),
#              FinalSIFigs/steps_over_zero.csv
#   Part III : FinalSIFigs/FacetedFigures/ [Figures 4.1-4.4];
#              lucky_latitudes_map.png/.pdf [Figure 3.1]
#   Part IV  : ResultsTables/*.csv and Table3_NetGrowth.xlsx
#   Part V   : ResultsTables/Chapter4_Tables.docx [Tables 3.1, 4.1, 4.2]
#
###############################################################################
# P3K regional SPD / KDE / per-capita growth analysis
#
#   KDEs are RUN on 15,000-2,000 cal BP (TIME_RANGE) so the bandwidth smoothing
#   has data on both sides, then TRIMMED to 12,000-4,000 cal BP (TRIM_RANGE)
#   to remove edge effects from sampling bias. Everything downstream (30- and
#   200-year sums, per-capita growth, envelopes, figures, tables) uses only
#   the trimmed window.
#
#   Part I  : For each of the 12 latitude x hemisphere-side regions, calibrate
#             dates, bin, build SPD, simulate KDEs, TRIM, sum into 30- and
#             200-year bins, compute per-capita growth, and write to disk.
#             Then aggregate the 200-year simulated KDE sums of all regions
#             into one file (data/Percapita2/AllCasesFoodPro200sims2.csv).
#   Part II : 90% envelope of per-capita growth, KDE summaries, and the
#             stacked 3-panel SI figures for each region.
#   Part III: Graph per-capita growth, separate by hemisphere, free Y-axis on
#             per-capita growth rate figures
#   Part IV : Tables for observed growth rates and accompanying statistics
#             (mean, median, standard deviation, maximum and minimum)
#   Part V  : Formatted Word versions of the results tables
#
# Run from the folder that contains RawP3Kc14.csv (or edit DATA_FILE below).
###############################################################################


# =============================================================================
# 0) SETUP
# =============================================================================
library(rcarbon)
library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(ggplot2)
library(cowplot)
library(zoo)       # rollapply

# Working directory: set it to the folder containing this script (see HOW TO
# RUN above). All file paths below are relative.
getwd()

# ---- User settings ----------------------------------------------------------
DATA_FILE   <- "RawP3Kc14.csv"
N_SIM       <- 200            # number of simulated KDEs (columns V1..V<N_SIM>)
BW          <- 50             # KDE bandwidth (years)
BIN_H       <- 100            # binPrep clustering height (years)
TIME_RANGE  <- c(15000, 2000) # calBP the KDEs are RUN over, oldest -> youngest
TRIM_RANGE  <- c(12000, 4000) # calBP window KEPT for all analysis (edge-effect trim)
MIN_DATES   <- 500             # skip a region if it has fewer dates than this ######adjusted from 30
AGE_PAD     <- c(1000, 17000) # only calibrate dates with raw 14C age in this range
# (speed-up; dates outside cannot affect the window)
MAX_ERROR   <- Inf            # e.g. set to 200 to drop very imprecise dates
USE_RECORDED_CURVE <- TRUE   # FALSE = intcal20 for all dates (as in original code)
# TRUE  = use the 'calib' column (intcal20 / shcal20)
N_CORES     <- 1             # cores passed to calibrate()
SEED        <- 1234           # reproducible KDE simulations

stopifnot(TRIM_RANGE[1] <= TIME_RANGE[1], TRIM_RANGE[2] >= TIME_RANGE[2],
          TRIM_RANGE[1] > TRIM_RANGE[2])

# Reversed time axis limited to the trimmed window; reused by every figure
x_rev <- scale_x_reverse(limits = TRIM_RANGE)

# Optional override for testing, e.g. Sys.setenv(P3K_REGIONS = "WestSHL,WestNHL")
test_regions <- Sys.getenv("P3K_REGIONS")

# ---- Output directories -------------------------------------------------------
dirs <- c("data/KDEs", "data/Sumbin", "data/Percapita", "data/Percapita200",
          "data/Percapita2", "Plots/Part1", "FinalSIFigs")
for (d in dirs) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

set.seed(SEED)

# =============================================================================
# PART I
# =============================================================================

# ---- Get the p3k14c data -------------------------------------------------------
# The radiocarbon data are not stored with this code. If RawP3Kc14.csv is not
# already in the working folder, this block downloads the open-access p3k14c
# database (Bird et al. 2022) through its official R package and prepares it
# as used in the thesis:
#   - renames Lat / Long to Latitude / Longitude
#   - adds a 'calib' column: "shcal20" for dates at or south of the equator
#     (Latitude <= 0) and "intcal20" for all others
P3K_VERSION <- "2025.07"   # p3k14c release tag on GitHub (people3k/p3k14c)

if (!file.exists(DATA_FILE)) {
  message("Downloading p3k14c (version ", P3K_VERSION, ") ...")
  if (!requireNamespace("p3k14c", quietly = TRUE)) {
    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
    remotes::install_github(paste0("people3k/p3k14c@", P3K_VERSION))
  }
  p3k <- as.data.frame(p3k14c::p3k14c_data)
  names(p3k)[names(p3k) == "Lat"]  <- "Latitude"
  names(p3k)[names(p3k) == "Long"] <- "Longitude"
  p3k$calib <- ifelse(p3k$Latitude <= 0, "shcal20", "intcal20")
  write.csv(p3k, DATA_FILE, row.names = FALSE)
  rm(p3k)
}

# Check that the data match the file used in the thesis (175,408 dates).
# If this stops, the downloaded version differs from the thesis data; try
# another P3K_VERSION tag (delete RawP3Kc14.csv first so it downloads again).
local({
  chk <- read.csv(DATA_FILE, stringsAsFactors = FALSE)
  got <- c(dates     = nrow(chk),
           sum_age   = sum(chk$Age),
           sum_error = sum(chk$Error),
           shcal20   = sum(chk$calib == "shcal20"),
           sum_lat   = round(sum(chk$Latitude), 2))
  want <- c(dates = 175408, sum_age = 800143944, sum_error = 15765874,
            shcal20 = 13962, sum_lat = 6791178.41)
  if (!isTRUE(all.equal(got, want, tolerance = 1e-8))) {
    print(rbind(got = got, thesis = want))
    stop("Radiocarbon data do not match the thesis data (see table above).")
  }
  message("Data check passed: matches the thesis data (175,408 dates).")
})

# ---- Load p3K data ------------------------------------------------------------
P3K <- read.csv(DATA_FILE, header = TRUE, stringsAsFactors = FALSE)
head(P3K)
colnames(P3K)

# binPrep() returns NA bins for any date whose SiteID is NA (about 70% of this
# file), and those dates would be lost. Build a usable site key instead:
# the SiteID if present, otherwise a key built from the rounded coordinates.
# (binPrep also forbids underscores in site IDs, so they are replaced.)
P3K$SiteKey <- ifelse(
  is.na(P3K$SiteID) | P3K$SiteID == "",
  paste0("xy:", round(P3K$Longitude, 2), ":", round(P3K$Latitude, 2)),
  as.character(P3K$SiteID))
P3K$SiteKey <- gsub("_", "-", P3K$SiteKey)

# Drop unusable rows
P3K <- subset(P3K, !is.na(Age) & !is.na(Error) & !is.na(Latitude) & !is.na(Longitude) &
                Error <= MAX_ERROR & Age >= AGE_PAD[1] & Age <= AGE_PAD[2])

# ---- Region definitions (12 regions) -------------------------------------------
# Boundaries are lower-inclusive so no date falls in a gap exactly on a boundary.
# Longitude -20 splits "West" (< -20) from "East" (>= -20).
regions_list <- list(
  # Lucky latitudes
  WestNLL = subset(P3K, Latitude >= 25  & Latitude < 45  & Longitude <  -20),
  EastNLL = subset(P3K, Latitude >= 25  & Latitude < 45  & Longitude >= -20),
  EastSLL = subset(P3K, Latitude <= -25 & Latitude > -45 & Longitude >= -20),
  WestSLL = subset(P3K, Latitude <= -25 & Latitude > -45 & Longitude <  -20),
  # Tropics
  WestNTR = subset(P3K, Latitude >= 0   & Latitude < 25  & Longitude <  -20),
  EastNTR = subset(P3K, Latitude >= 0   & Latitude < 25  & Longitude >= -20),
  EastSTR = subset(P3K, Latitude <  0   & Latitude > -25 & Longitude >= -20),
  WestSTR = subset(P3K, Latitude <  0   & Latitude > -25 & Longitude <  -20),
  # High latitudes
  EastNHL = subset(P3K, Latitude >= 45  & Latitude < 70  & Longitude >= -20),
  WestNHL = subset(P3K, Latitude >= 45  & Latitude < 70  & Longitude <  -20),
  EastSHL = subset(P3K, Latitude <= -45 & Latitude > -70 & Longitude >= -20),
  WestSHL = subset(P3K, Latitude <= -45 & Latitude > -70 & Longitude <  -20)
)

# region_id2: WestNLL = Northwest Lucky Latitudes, EastNLL = Northeast Lucky Latitudes,
# EastSLL = Southeast Lucky Latitudes, WestSLL = Southwest Lucky Latitudes,
# WestNTR = Northwest Tropics, EastNTR = Northeast Tropics, WestSTR = Southwest Tropics,
# EastSTR = Southeast Tropics, EastNHL = Northeast High Latitudes,
# EastSHL = Southeast High Latitudes, WestSHL = Southwest High Latitudes,
# WestNHL = Northwest High Latitudes.

if (nzchar(test_regions)) {
  regions_list <- regions_list[strsplit(test_regions, ",")[[1]]]
}

cat("\nDates per region (after filtering):\n")
print(sapply(regions_list, nrow))


# ---- Time-step labels derived from the TRIMMED grid ---------------------------
# After trimming, the 1-year grid runs TRIM_RANGE[1] ... TRIM_RANGE[2]
# (12000 ... 4000 = 8001 rows). rollapply(align = "right", by = k):
#   30-yr  windows -> 11970, 11940, ... , 4020   (266 steps)
#   200-yr windows -> 11800, 11600, ... , 4000   (40 steps)
# Because 15000 - 12000 = 3000 is a multiple of both 30 and 200, these bins
# line up exactly with the bins from the untrimmed 15000-2000 run.
n_grid <- TRIM_RANGE[1] - TRIM_RANGE[2] + 1
cal30  <- seq(TRIM_RANGE[1] - 30,  by = -30,  length.out = floor(n_grid / 30))
cal200 <- seq(TRIM_RANGE[1] - 200, by = -200, length.out = floor(n_grid / 200))

# Period labels: (5000,8000] Mid Holocene, (8000,11700] Early Holocene,
# >11700 Pleistocene. Dates <= 5000 calBP get NA (the original intent).
# NOTE: the trimmed window now ends at 4000, so steps between 5000 and 4000
# will have PeriodID = NA. Add a "Late Holocene" level here if you need it.
add_period <- function(df) {
  df$PeriodID <- cut(df$calBP,
                     breaks = c(5000, 8000, 11700, Inf),
                     labels = c("Mid. Holocene", "Early Holocene", "Pleistocene"))
  df
}

# Per-capita growth = LN(MKDE at t+1 / MKDE at t), computed on oldest-to-youngest
add_percap <- function(sums) {
  d2 <- arrange(as.data.frame(sums), calBP)
  d2 <- mutate(d2, PerCap = log(lag(MKDE) / MKDE))
  add_period(d2)
}

# Number of dates per region whose median calibrated age is inside the window
# (filled in by run_region; used for Table 4.1)
window_n <- list()

# ---- Function that runs the whole Part I workflow for one region ---------------
run_region <- function(rid, dat) {
  
  message("\n=== ", rid, ": ", nrow(dat), " dates ===")
  t0 <- Sys.time()
  
  # --- Calibrate the radiocarbon ages ---
  curve <- if (USE_RECORDED_CURVE) tolower(dat$calib) else "intcal20"
  cptcal <- calibrate(x = dat$Age, errors = dat$Error, calCurves = curve,
                      normalised = FALSE, ncores = N_CORES, verbose = FALSE)
  boxbins <- binPrep(sites = dat$SiteKey, ages = dat$Age, h = BIN_H)
  message("  ", length(unique(boxbins)), " bins")
  
  # Dates with median calibrated age inside the trimmed window (for Table 4.1)
  med <- medCal(cptcal)
  window_n[[rid]] <<- sum(med <= TRIM_RANGE[1] & med >= TRIM_RANGE[2], na.rm = TRUE)
  
  # --- SPD (run on full TIME_RANGE) ---
  spd.fc <- spd(cptcal, bins = boxbins, runm = 200, timeRange = TIME_RANGE,
                verbose = FALSE)
  PrDens <- spd.fc$grid$PrDens
  calBP  <- spd.fc$grid$calBP
  
  # --- KDEs (run on full TIME_RANGE) ---
  randates <- sampleDates(cptcal, bins = boxbins, nsim = N_SIM, verbose = FALSE)
  D.ckde   <- ckde(randates, timeRange = TIME_RANGE, bw = BW, normalised = FALSE)
  
  # Diagnostic plots to file. The KDE panel shows the full run with the trim
  # window marked by red dashed lines; the SPD panel shows the trimmed window.
  pdf(file.path("Plots/Part1", paste0(rid, "_SPD_KDE.pdf")), width = 8, height = 10)
  par(mfrow = c(2, 1))
  plot(spd.fc, runm = 150, xlim = TRIM_RANGE, type = "simple")
  title(main = paste("SPD (trimmed) -", rid))
  plot(D.ckde, type = "multiline")
  abline(v = TRIM_RANGE, col = "red", lty = 2)
  title(main = paste("KDEs (red = trim window) -", rid))
  dev.off()
  
  # Matrix of KDEs as a data frame (columns V1..V<N_SIM>)
  Check <- as.data.frame(D.ckde$res.matrix)
  stopifnot(nrow(Check) == length(calBP), calBP[1] > calBP[length(calBP)])
  
  # ---- TRIM to TRIM_RANGE (done AFTER the KDEs are run) ----
  keep   <- calBP <= TRIM_RANGE[1] & calBP >= TRIM_RANGE[2]
  Check  <- Check[keep, , drop = FALSE]
  PrDens <- PrDens[keep]
  calBP  <- calBP[keep]
  message("  trimmed to ", max(calBP), "-", min(calBP), " calBP (", length(calBP), " rows)")
  if (anyNA(Check)) warning(rid, ": NAs remain inside the trimmed window; set to 0")
  
  # Any NAs left become zeros so the frames can be summed
  Check2 <- replace(Check, is.na(Check), 0)
  MKDE   <- rowMeans(Check2)
  lo     <- apply(Check2, 1, quantile, probs = 0.05)
  hi     <- apply(Check2, 1, quantile, probs = 0.95)
  
  # Cbind SPD and KDEs, mean KDE, percentiles and write (trimmed)
  dd <- cbind(calBP, PrDens, Check, MKDE, hi, lo)
  write.table(dd, file = file.path("data/KDEs", paste0(rid, "KDE50bin2.csv")),
              sep = ",", col.names = NA)
  
  # Columns to sum = the simulated KDEs only
  dd2c <- Check2
  
  # --- Sum into 30-year generation time steps ---
  out50 <- rollapply(dd2c, 30, sum, by = 30, by.column = TRUE, align = "right")
  out50 <- as.data.frame(out50)
  stopifnot(nrow(out50) == length(cal30))
  MKDE  <- rowMeans(out50)
  lo    <- apply(out50, 1, quantile, probs = 0.10)
  hi    <- apply(out50, 1, quantile, probs = 0.90)
  sums30 <- cbind(calBP = cal30, MKDE, hi, lo, out50)
  write.table(sums30, file = file.path("data/Sumbin", paste0(rid, "Sumbin2.csv")),
              sep = ",", col.names = NA)
  
  # --- Sum into 200-year bins ---
  out200 <- rollapply(dd2c, 200, sum, by = 200, by.column = TRUE, align = "right")
  out200 <- as.data.frame(out200)
  stopifnot(nrow(out200) == length(cal200))
  MKDE   <- rowMeans(out200)
  sums200 <- cbind(calBP = cal200, MKDE, out200)
  write.table(sums200, file = file.path("data/Sumbin", paste0(rid, "Sumbin200.csv")),
              sep = ",", col.names = NA)
  
  # --- Per-capita growth, 200-year bins ---
  pc200 <- add_percap(sums200)
  write.table(pc200, file = file.path("data/Percapita200", paste0(rid, "PerCap200.csv")),
              sep = ",", col.names = NA)
  
  # --- Per-capita growth, 30-year steps ---
  pc30 <- add_percap(sums30)
  write.table(pc30, file = file.path("data/Percapita", paste0(rid, "PerCap2.csv")),
              sep = ",", col.names = NA)
  
  message("  done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  
  # Return the 200-year simulated sums with the region label (used for Part II)
  cbind(region_id2 = rid, calBP = cal200, out200, stringsAsFactors = FALSE)
}

# ---- Run all regions -------------------------------------------------------------
all_sims <- list()
skipped  <- character()

for (rid in names(regions_list)) {
  dat <- regions_list[[rid]]
  if (nrow(dat) < MIN_DATES) {
    message("\n*** Skipping ", rid, ": only ", nrow(dat), " dates (MIN_DATES = ", MIN_DATES, ")")
    skipped <- c(skipped, rid)
    next
  }
  res <- tryCatch(run_region(rid, dat), error = function(e) {
    message("*** ", rid, " FAILED: ", conditionMessage(e)); NULL })
  if (is.null(res)) skipped <- c(skipped, rid) else all_sims[[rid]] <- res
}

# ---- Aggregate all regions into one file for Part II ------------------------------
# One row per region x 200-year time step; columns region_id2, calBP, V1..V<N_SIM>
AllCases <- bind_rows(all_sims)
write.csv(AllCases, "data/Percapita2/AllCasesFoodPro200sims2.csv", row.names = FALSE)
message("\nPart I complete. Regions written: ", paste(unique(AllCases$region_id2), collapse = ", "))
if (length(skipped)) message("Regions skipped (too few dates or failed): ", paste(skipped, collapse = ", "))


# =============================================================================
# PART II  --  90% envelope of per-capita growth and SI figures
# =============================================================================

# ---------------------------------------------------------------------
# 1) Load data (and enforce the trimmed window as a safety net, in case an
#    older untrimmed file is ever read here)
# ---------------------------------------------------------------------
growth <- read.csv("data/Percapita2/AllCasesFoodPro200sims2.csv")
growth <- subset(growth, calBP <= TRIM_RANGE[1] & calBP >= TRIM_RANGE[2])

# Identify the population columns (V1-V200)
pop_cols <- grep("^V[0-9]+$", names(growth), value = TRUE)
n_sims   <- length(pop_cols)

# ---------------------------------------------------------------------
# 2) Helper: per-simulation growth matrix for a region
#    g = log(V[t+1] / V[t]) for each simulation column, oldest -> youngest
# ---------------------------------------------------------------------
compute_region_gmatrix <- function(df_region, pop_cols, arrange_ascending = FALSE) {
  if (arrange_ascending) {
    df_region <- df_region %>% arrange(calBP)
  } else {
    df_region <- df_region %>% arrange(desc(calBP))  # oldest -> youngest
  }
  
  mat   <- as.matrix(df_region[, pop_cols])
  ntime <- nrow(mat)
  nsim  <- ncol(mat)
  if (ntime < 2) stop("Region has fewer than 2 time points.")
  
  g_mat <- matrix(NA_real_, nrow = ntime - 1, ncol = nsim)
  for (j in seq_len(nsim)) {
    vec <- as.numeric(mat[, j])
    g_j <- log(vec[-1] / vec[-ntime])
    g_j[!is.finite(g_j)] <- NA_real_      # Inf (x/0), -Inf (0/x) and NaN (0/0)
    g_mat[, j] <- g_j
  }
  
  calBP_g <- df_region$calBP[-ntime]       # earlier time stamp for each g row
  list(calBP_g = calBP_g, g_mat = g_mat)
}

# ---------------------------------------------------------------------
# 3) Summarize g_mat across sims: mean, 10% and 90%
# ---------------------------------------------------------------------
summarize_gmatrix <- function(calBP_g, g_mat) {
  mean_g <- rowMeans(g_mat, na.rm = TRUE)
  lo10   <- apply(g_mat, 1, quantile, probs = 0.10, na.rm = TRUE, names = FALSE)
  hi90   <- apply(g_mat, 1, quantile, probs = 0.90, na.rm = TRUE, names = FALSE)
  tibble(calBP = calBP_g, mean_g = mean_g, lo10 = lo10, hi90 = hi90)
}

# ---------------------------------------------------------------------
# 4) Process all regions -> growth_summary (region_id2, calBP, mean_g, lo10, hi90)
# ---------------------------------------------------------------------
regions <- unique(growth$region_id2)

growth_summary <- map_dfr(regions, function(rid) {
  df_region  <- filter(growth, region_id2 == rid)
  gm         <- compute_region_gmatrix(df_region, pop_cols, arrange_ascending = FALSE)
  summary_df <- summarize_gmatrix(gm$calBP_g, gm$g_mat)
  summary_df %>% mutate(region_id2 = rid) %>% dplyr::select(region_id2, everything())
})
# rowMeans of an all-NA row gives NaN; make those NA for plotting
growth_summary <- growth_summary %>%
  mutate(across(c(mean_g, lo10, hi90), ~ ifelse(is.finite(.x), .x, NA_real_)))

# ---------------------------------------------------------------------
# 5) Plot theme
# ---------------------------------------------------------------------
my_theme <- theme_bw() +
  theme(
    axis.text.x  = element_text(size = 28, colour = "black"),
    axis.text.y  = element_text(size = 28, colour = "black"),
    axis.title.x = element_text(size = 24),
    axis.title.y = element_text(size = 24),
    plot.title   = element_text(size = 22, face = "bold"),
    legend.title = element_text(size = 20),
    legend.text  = element_text(size = 18)
  )

# ---------------------------------------------------------------------
# 6) Plot each region's growth individually (ribbon = 10%-90% across sims)
#    Saved to FinalSIFigs/GrowthOnly/ (a script has no interactive device)
# ---------------------------------------------------------------------
out_dir <- "FinalSIFigs"
if (!dir.exists(out_dir)) dir.create(out_dir)
if (!dir.exists(file.path(out_dir, "GrowthOnly"))) dir.create(file.path(out_dir, "GrowthOnly"))

for (reg in unique(growth_summary$region_id2)) {
  df <- filter(growth_summary, region_id2 == reg)
  
  p <- ggplot(df, aes(x = calBP)) +
    geom_ribbon(aes(ymin = lo10, ymax = hi90), fill = "gray70", alpha = 0.4) +
    geom_line(aes(y = mean_g), color = "black", linewidth = 0.8) +
    x_rev +
    labs(title = paste("Per-capita growth over time -", reg),
         x = "Years calBP",
         y = paste("Mean per capita growth of", n_sims, "KDEs")) +
    my_theme +
    geom_hline(yintercept = 0)
  
  ggsave(file.path(out_dir, "GrowthOnly", paste0("Growth_", reg, ".pdf")),
         plot = p, width = 12, height = 7, units = "in")
}

# ---------------------------------------------------------------------
# 7) For each region: count time steps where the whole 10-90% envelope is > 0
#    (lo10 > 0), then the average number of such steps across regions.
# ---------------------------------------------------------------------
steps_over_zero <- growth_summary %>%
  group_by(region_id2) %>%
  summarise(
    n_positive_steps = sum(lo10 > 0, na.rm = TRUE),
    total_steps      = n(),
    frac_positive    = n_positive_steps / total_steps,
    .groups = "drop"
  )

print(steps_over_zero)
cat("\nAverage number of time steps with lo10 > 0 across regions:",
    round(mean(steps_over_zero$n_positive_steps), 2), "\n")
write.csv(steps_over_zero, file.path(out_dir, "steps_over_zero.csv"), row.names = FALSE)

view (steps_over_zero)

# ============================================================
# 8) KDE summary (mean, 10%, 90% envelope) for each region
# ============================================================
kde_summary <- map_dfr(regions, function(rid) {
  df_region <- filter(growth, region_id2 == rid) %>%
    arrange(desc(calBP))   # same ordering as growth_summary
  
  mat <- as.matrix(df_region[, pop_cols])
  
  tibble(
    region_id2 = rid,
    calBP      = df_region$calBP,
    mean_kde   = rowMeans(mat, na.rm = TRUE),
    lo10_kde   = apply(mat, 1, quantile, probs = 0.10, na.rm = TRUE),
    hi90_kde   = apply(mat, 1, quantile, probs = 0.90, na.rm = TRUE)
  )
})

# ============================================================
# 9) Merge KDE summary with growth_summary
#    (growth_summary lacks the last time step because of g)
# ============================================================
combined_df <- growth_summary %>%
  left_join(kde_summary, by = c("region_id2", "calBP"))

# ============================================================
# 10) Stacked 3-panel PDF for each region
# ============================================================
for (reg in regions) {
  
  df <- filter(combined_df, region_id2 == reg)
  
  # (A) KDE over time
  pA <- ggplot(df, aes(x = calBP)) +
    geom_ribbon(aes(ymin = lo10_kde, ymax = hi90_kde), fill = "gray70", alpha = 0.4) +
    geom_line(aes(y = mean_kde), linewidth = 0.8) +
    x_rev +
    labs(title = paste("(A) Mean KDE -", reg), x = "Years calBP", y = "Mean KDE") +
    my_theme
  
  # (B) Per-capita growth over time
  pB <- ggplot(df, aes(x = calBP)) +
    geom_ribbon(aes(ymin = lo10, ymax = hi90), fill = "gray70", alpha = 0.4) +
    geom_line(aes(y = mean_g), linewidth = 0.8) +
    x_rev +
    geom_hline(yintercept = 0) +
    labs(title = paste("(B) Mean Per-capita Growth -", reg), x = "Years calBP", y = "Mean g") +
    my_theme
  
  # (C) g vs KDE (envelope in g, pointwise by time)
  pC <- ggplot(df, aes(x = mean_kde, y = mean_g)) +
    # geom_ribbon(aes(x = mean_kde, ymin = lo10, ymax = hi90), fill = "gray70", alpha = 0.4) +
    geom_path(linewidth = 0.95) +
    labs(title = paste("(C) Growth vs. KDE -", reg), x = "Mean KDE", y = "Mean g") +
    my_theme
  
  final_plot <- plot_grid(pA, pB, pC, ncol = 1, align = "v", axis = "l")
  
  pdf_file <- file.path(out_dir, paste0("Region_", reg, "_.pdf"))
  ggsave(pdf_file, plot = final_plot, width = 9, height = 14, units = "in")
  message("Saved: ", pdf_file)
}

message("\nAll done.")


# ============================================================
# PART III - FACETED FIGURES 
# Northern and Southern Hemisphere separated
# Thesis Figures 4.1-4.4 and the latitude-band map (Figure 3.1)
# ============================================================

# Create folder for comparative figures
facet_dir <- file.path(out_dir, "FacetedFigures")

if (!dir.exists(facet_dir)) {
  dir.create(facet_dir, recursive = TRUE)
}

# ============================================================
# 1. SEPARATE REGIONS BY HEMISPHERE
# ============================================================

north_order <- c(
  "WestNHL", "EastNHL",
  "WestNLL", "EastNLL",
  "WestNTR", "EastNTR"
)

south_order <- c(
  "WestSHL", "EastSHL",
  "WestSLL", "EastSLL",
  "WestSTR", "EastSTR"
)

# Use existing data without changing calculations
north_df <- combined_df[
  as.character(combined_df$region_id2) %in% north_order,
]

south_df <- combined_df[
  as.character(combined_df$region_id2) %in% south_order,
]

# Apply regional ordering
north_df$region_id2 <- factor(
  as.character(north_df$region_id2),
  levels = north_order
)

south_df$region_id2 <- factor(
  as.character(south_df$region_id2),
  levels = south_order
)

# Panel labels for the hemisphere figures (full names; N/S dropped because
# each figure is already separated by hemisphere)
facet_labels <- c(
  WestNHL = "Western High Latitudes",   EastNHL = "Eastern High Latitudes",
  WestNLL = "Western Lucky Latitudes",  EastNLL = "Eastern Lucky Latitudes",
  WestNTR = "Western Tropic Latitudes", EastNTR = "Eastern Tropic Latitudes",
  WestSHL = "Western High Latitudes",   EastSHL = "Eastern High Latitudes",
  WestSLL = "Western Lucky Latitudes",  EastSLL = "Eastern Lucky Latitudes",
  WestSTR = "Western Tropic Latitudes", EastSTR = "Eastern Tropic Latitudes"
)


# ============================================================
# 2. SHARED GRAPH SETTINGS  (original 11 x 10 in size)
# ============================================================

FIG_W <- 11     # inches (original size)
FIG_H <- 10     # inches (original size)

# Clean print theme layered on top of my_theme (small type, light grid, thin border)
facet_style <- theme(
  text             = element_text(family = "serif"),
  # my_theme sets axis.text.x / .y and axis.title.x / .y individually, so these
  # must be set individually too (a generic axis.text would be overridden).
  axis.text.x      = element_text(size = 13, color = "black"),
  axis.text.y      = element_text(size = 13, color = "black"),
  axis.title.x     = element_text(size = 13),
  axis.title.y     = element_text(size = 13),
  strip.text       = element_text(size = 9, face = "bold", hjust = 0),
  strip.background = element_blank(),
  panel.background = element_blank(),
  panel.border     = element_rect(color = "gray30", fill = NA, linewidth = 0.4),
  panel.grid.major = element_line(color = "gray88", linewidth = 0.25),
  panel.grid.minor = element_blank(),
  panel.spacing    = unit(0.9, "lines"),
  axis.ticks       = element_line(color = "gray30", linewidth = 0.3),
  plot.title       = element_text(size = 15, face = "bold", hjust = 0.5),  # hemisphere title
  plot.margin      = margin(4, 8, 4, 4)
)

line_width   <- 0.6
ribbon_alpha <- 0.45
ribbon_fill  <- "gray55"

# Time axis: reversed, trimmed window, default ticks (as originally)
x_fig <- scale_x_reverse(limits = TRIM_RANGE)

# Direct label for the envelope, printed once (first panel of each figure, top-left).
# Adjust x / y / hjust / vjust if it collides with the curve in your data.
envelope_label <- function(df) {
  data.frame(
    region_id2 = factor(levels(df$region_id2)[1], levels = levels(df$region_id2)),
    calBP = TRIM_RANGE[1],
    lab   = "Line = mean; shading = 10th–90th percentile"
  )
}
add_envelope_label <- function(df) {
  geom_text(
    data = envelope_label(df), aes(x = calBP, y = Inf, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 1.4, size = 3.6,
    family = "serif", color = "gray25"
  )
}

# Save PDF, SVG and a 300-dpi PNG at the thesis size
save_facet <- function(plot, filename) {
  for (ext in c("pdf", "svg", "png")) {
    ggsave(
      filename = file.path(facet_dir, paste0(filename, ".", ext)),
      plot = plot, width = FIG_W, height = FIG_H, units = "in",
      dpi = 300, bg = "white"
    )
  }
}

# ============================================================
# MEAN KDE - Figures 4.1 & 4.2
# ============================================================

make_facet_A <- function(df, hemisphere) {
  ggplot(df, aes(x = calBP)) +
    geom_ribbon(aes(ymin = lo10_kde, ymax = hi90_kde),
                fill = ribbon_fill, alpha = ribbon_alpha) +
    geom_line(aes(y = mean_kde), linewidth = line_width, color = "black") +
    add_envelope_label(df) +
    x_fig +
    facet_wrap(~ region_id2, ncol = 2,
               labeller = labeller(region_id2 = facet_labels), drop = FALSE) +
    labs(title = paste0(hemisphere, " Hemisphere"), x = "Years cal BP", y = "Mean KDE") +
    my_theme +
    facet_style
}

facet_A_north <- make_facet_A(north_df, "Northern")
facet_A_south <- make_facet_A(south_df, "Southern")

save_facet(facet_A_north, "MeanKDE_NorthernHemisphere")
save_facet(facet_A_south, "MeanKDE_SouthernHemisphere")

# ============================================================
# MEAN PER-CAPITA GROWTH - Figures 4.3 & 4.4
# ============================================================

make_facet_B <- function(df, hemisphere) {
  ggplot(df, aes(x = calBP)) +
    geom_ribbon(aes(ymin = lo10, ymax = hi90),
                fill = ribbon_fill, alpha = ribbon_alpha) +
    geom_line(aes(y = mean_g), linewidth = line_width, color = "black") +
    geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed", color = "gray40") +
    add_envelope_label(df) +
    x_fig +
    facet_wrap(~ region_id2, ncol = 2, scales = "free_y",
               labeller = labeller(region_id2 = facet_labels), drop = FALSE) +
    labs(title = paste0(hemisphere, " Hemisphere"), x = "Years cal BP", y = "Mean per-capita growth rate") +
    my_theme +
    facet_style
}

facet_B_north <- make_facet_B(north_df, "Northern")
facet_B_south <- make_facet_B(south_df, "Southern")

save_facet(facet_B_north, "DemographicGrowth_NorthernHemisphere")
save_facet(facet_B_south, "DemographicGrowth_SouthernHemisphere")

# ============================================================
# FINISHED
# ============================================================

message("\nSix comparative figures (PDF, SVG, PNG) saved to: ", facet_dir)


#=============================================================================
# Lucky Latitudes: radiocarbon-date distribution + latitude zones (thesis Figure 3.1)
# -----------------------------------------------------------------------------
# - Equal-area Eckert IV map (same family of projection as your original)
# - ~175k radiocarbon dates are aggregated into equal-area hexagons, so the
#   figure stays small (a few thousand polygons instead of 175k points)
# - Latitude zones: High (45-70), Lucky (25-45), Tropical (0-25), both hemispheres
#
# Needs: ggplot2 (>= 3.5), data.table, sf, rnaturalearth, rnaturalearthdata, hexbin, ragg
#   install.packages(c("ggplot2","data.table","sf","rnaturalearth","rnaturalearthdata","hexbin","ragg"))
# =============================================================================

library(ggplot2)
library(data.table)
library(sf)
library(rnaturalearth)

# ---- 1. SETTINGS -------------------------------------------------------------
csv_path   <- "RawP3Kc14.csv"
out_png    <- "lucky_latitudes_map.png"
out_pdf    <- "lucky_latitudes_map.pdf"

# What do the hexagons show?
#   "count"  = number of radiocarbon dates per hexagon (log scale)  <- density
#   "median" = median radiocarbon age (14C yr BP) per hexagon
fill_metric <- "count"

hex_width_km <- 200      # bigger = smaller file / coarser map
fig_width_in <- 13
fig_height_in <- 7.4
dpi          <- 300      # lower (e.g. 200) for smaller PNG

# Colors
col_ocean     <- "#F3F6F8"
band_cols     <- c(High     = "#7FB7E6",   # blue
                   Lucky    = "#F4C542",   # gold
                   Tropical = "#6CC08B")   # green
band_alpha    <- 0.42

eck4 <- "+proj=eck4 +lon_0=0 +datum=WGS84 +units=m +no_defs"

# ---- 2. DATA -----------------------------------------------------------------
# Only read the three columns we need (keeps memory + time low)
dt <- fread(csv_path, select = c("Age", "Longitude", "Latitude"))
dt <- dt[is.finite(Age) & is.finite(Longitude) & is.finite(Latitude) &
           abs(Latitude) <= 90 & abs(Longitude) <= 180]

# Project once to Eckert IV (equal-area, so equal-size hexes = equal-area cells)
pts <- st_as_sf(dt, coords = c("Longitude", "Latitude"), crs = 4326)
xy  <- st_coordinates(st_transform(pts, eck4))
dt[, `:=`(x = xy[, 1], y = xy[, 2])]
rm(pts, xy)

# ---- 3. MAP GEOMETRY ---------------------------------------------------------
# helper: lon/lat polygon with straight parallels + densified meridian edges
lonlat_band <- function(lat_min, lat_max, n = 181) {
  lons_bottom <- seq(-179.999, 179.999, length.out = n)
  lats_right  <- seq(lat_min, lat_max, length.out = 50)
  m <- rbind(
    cbind(lons_bottom, lat_min),
    cbind(179.999, lats_right),
    cbind(rev(lons_bottom), lat_max),
    cbind(-179.999, rev(lats_right))
  )
  m <- rbind(m, m[1, ])
  st_polygon(list(m))
}

parallel <- function(lat, n = 361) {
  st_linestring(cbind(seq(-179.999, 179.999, length.out = n), lat))
}

to_eck <- function(geoms) st_transform(st_sfc(geoms, crs = 4326), eck4)

# globe outline
ocean <- st_sf(geometry = to_eck(list(lonlat_band(-90, 90))))

# zone tint polygons
bands <- data.frame(
  zone = c("Tropical", "Tropical", "Lucky", "Lucky", "High", "High"),
  lo   = c(0, -25, 25, -45, 45, -70),
  hi   = c(25, 0, 45, -25, 70, -45)
)
bands_sf <- st_sf(
  col = unname(band_cols[bands$zone]),
  geometry = to_eck(Map(lonlat_band, bands$lo, bands$hi))
)

# land / country outlines (low-res Natural Earth = tiny file)
world <- ne_countries(scale = 110, returnclass = "sf")
world <- st_transform(st_make_valid(world[, "geometry"]), eck4)

# parallels
major_lat <- c(-45, -25, 25, 45)          # the lucky-latitude boundaries
minor_lat <- c(-70, 0, 70)                # equator and high-latitude limits
lines_major <- st_sf(geometry = to_eck(lapply(major_lat, parallel)))
lines_minor <- st_sf(geometry = to_eck(lapply(minor_lat, parallel)))

# faint 10-degree graticule
grat <- st_graticule(lon = seq(-180, 180, 30), lat = seq(-80, 80, 20),
                     ndiscr = 200, crs = 4326)
grat <- st_transform(grat$geometry, eck4)

# latitude tick labels on the left edge
tick_lat <- c(-70, -45, -25, 0, 25, 45, 70)
tick_xy  <- st_coordinates(to_eck(lapply(tick_lat, function(l) st_point(c(-179.999, l)))))
ticks <- data.frame(
  x = tick_xy[, 1] - 150000, y = tick_xy[, 2],
  lab = paste0(abs(tick_lat), "\u00B0", ifelse(tick_lat > 0, "N", ifelse(tick_lat < 0, "S", "")))
)

# zone labels placed over open ocean
zone_lab <- data.frame(
  zone = c("High", "Lucky", "Tropical", "Tropical", "Lucky", "High"),
  lon  = c(-172, -150, -150, -128, -128, -128),
  lat  = c(  58,   35,   12,  -12,  -35,  -57),
  txt  = c("High latitudes\n45\u201370\u00B0 N", "LUCKY LATITUDES\n25\u201345\u00B0 N",
           "Tropical latitudes\n0\u201325\u00B0 N", "Tropical latitudes\n0\u201325\u00B0 S",
           "LUCKY LATITUDES\n25\u201345\u00B0 S",  "High latitudes\n45\u201370\u00B0 S")
)
zl_xy <- st_coordinates(to_eck(Map(function(a, b) st_point(c(a, b)), zone_lab$lon, zone_lab$lat)))
zone_lab$x <- zl_xy[, 1]; zone_lab$y <- zl_xy[, 2]
zone_lab$col  <- unname(band_cols[zone_lab$zone])
zone_lab$face <- ifelse(zone_lab$zone == "Lucky", "bold", "plain")

# ---- 4. FILL SCALE -----------------------------------------------------------
hex_w <- hex_width_km * 1000

if (fill_metric == "count") {
  hex_layer <- geom_hex(data = dt, aes(x, y), binwidth = c(hex_w, hex_w),
                        colour = NA)
  fill_scale <- scale_fill_viridis_c(
    option = "rocket", direction = -1, begin = 0.08, end = 0.95,
    transform = "log10", breaks = c(1, 10, 100, 1000, 10000),
    labels = scales::label_comma(), name = "Radiocarbon dates per hexagon (log scale)"
  )
} else {
  hex_layer <- stat_summary_hex(data = dt, aes(x, y, z = Age), fun = median,
                                binwidth = c(hex_w, hex_w), colour = NA)
  fill_scale <- scale_fill_viridis_c(
    option = "rocket", direction = -1, begin = 0.08, end = 0.95,
    limits = c(0, 20000), oob = scales::squish,
    breaks = seq(0, 20000, 5000), labels = scales::label_comma(),
    name = expression("Median radiocarbon age (" * {}^14 * "C yr BP)")
  )
}

# ---- 5. PLOT -----------------------------------------------------------------
p <- ggplot() +
  geom_sf(data = ocean, fill = col_ocean, colour = NA) +
  geom_sf(data = bands_sf, aes(fill = I(col)), alpha = band_alpha, colour = NA) +
  geom_sf(data = grat, colour = "white", linewidth = 0.15, alpha = 0.6) +
  geom_sf(data = world, fill = scales::alpha("white", 0.55),
          colour = "grey45", linewidth = 0.10) +
  hex_layer +
  fill_scale +
  # zone boundaries: white halo under dark line so they read on any background
  geom_sf(data = lines_minor, colour = "white", linewidth = 1.0) +
  geom_sf(data = lines_minor, colour = "grey20", linewidth = 0.35, linetype = "22") +
  geom_sf(data = lines_major, colour = "white", linewidth = 1.8) +
  geom_sf(data = lines_major, colour = "black", linewidth = 0.75) +
  geom_sf(data = ocean, fill = NA, colour = "grey30", linewidth = 0.4) +
  # labels
  geom_label(data = zone_lab,
             aes(x, y, label = txt, fill = I(col), fontface = face),
             size = 3.1, lineheight = 0.95, colour = "black",
             label.size = 0.25, label.padding = unit(0.28, "lines")) +
  geom_text(data = ticks, aes(x, y, label = lab), hjust = 1, size = 2.9,
            colour = "grey20") +
  coord_sf(crs = eck4, default_crs = eck4, expand = FALSE, clip = "off") +
  labs(
    title    = "Radiocarbon dates and the Lucky Latitudes",
    subtitle = "Distribution of ~175,000 radiocarbon dates across high, lucky (25\u201345\u00B0), and tropical latitude bands",
    caption  = "Eckert IV equal-area projection; hexagons \u2248 200 km across.  Latitude bands: Mike Young (2026)."
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle   = element_text(size = 10, hjust = 0.5, colour = "grey25",
                                   margin = margin(b = 8)),
    plot.caption    = element_text(size = 8, colour = "grey35", hjust = 0.5,
                                   margin = margin(t = 6)),
    legend.position = "bottom",
    legend.title    = element_text(size = 9, vjust = 0.85),
    legend.text     = element_text(size = 8),
    legend.key.width  = unit(2.6, "cm"),
    legend.key.height = unit(0.32, "cm"),
    plot.margin     = margin(8, 12, 8, 24),
    plot.background = element_rect(fill = "white", colour = NA)
  )

# ---- 6. SAVE -----------------------------------------------------------------
# PNG: agg device gives clean antialiasing and compact files
ggsave(out_png, p, width = fig_width_in, height = fig_height_in, dpi = dpi,
       device = ragg::agg_png, bg = "white")

# PDF: vector, but still small because the data are binned hexagons
ggsave(out_pdf, p, width = fig_width_in, height = fig_height_in,
       device = cairo_pdf)

# Optional: lossless PNG squeeze if pngquant/oxipng is installed (ignored if not)
if (nzchar(Sys.which("oxipng"))) {
  system2("oxipng", c("-o", "4", "--strip", "safe", shQuote(out_png)))
} else if (nzchar(Sys.which("pngquant"))) {
  system2("pngquant", c("--force", "--skip-if-larger", "--quality=80-95",
                        "--output", shQuote(out_png), shQuote(out_png)))
}

message("PNG: ", round(file.size(out_png) / 1024), " KB | PDF: ",
        round(file.size(out_pdf) / 1024), " KB")





# ============================================================
# PART IV - RESULTS TABLES 
# ============================================================

library(dplyr)

# Create folder for results tables
table_dir <- "ResultsTables"

if (!dir.exists(table_dir)) {
  dir.create(table_dir, recursive = TRUE)
}

# Geographic category identifiers
ll_regions <- c("WestNLL", "EastNLL",
                "WestSLL", "EastSLL")

tr_regions <- c("WestNTR", "EastNTR",
                "WestSTR", "EastSTR")

hl_regions <- c("WestNHL", "EastNHL",
                "WestSHL", "EastSHL")

# Function to classify regions
get_latitude <- function(region) {
  case_when(
    region %in% ll_regions ~ "Lucky Latitudes",
    region %in% tr_regions ~ "Tropics",
    region %in% hl_regions ~ "High Latitudes",
    TRUE ~ NA_character_
  )
}

# ============================================================
# TABLE 3.1 - Regional radiocarbon sample sizes
#   Radiocarbon_Dates   = all dates in the region (raw 14C age filter only)
#   Dates_in_Window     = dates whose median calibrated age falls inside
#                         TRIM_RANGE (12,000-4,000 cal BP)
# ============================================================

table1 <- data.frame(
  Region = names(regions_list),
  Radiocarbon_Dates = sapply(regions_list, nrow)
) %>%
  mutate(
    Latitude_Category = get_latitude(Region),
    Percentage_of_Total =
      round(100 * Radiocarbon_Dates /
              sum(Radiocarbon_Dates), 2),
    Dates_in_Window = unname(unlist(window_n)[Region])
  ) %>%
  select(
    Latitude_Category,
    Region,
    Radiocarbon_Dates,
    Percentage_of_Total,
    Dates_in_Window
  ) %>%
  arrange(Latitude_Category, Region)

write.csv(
  table1,
  file.path(table_dir, "Table1_RegionalSampleSizes.csv"),
  row.names = FALSE
)

print(table1)


# ====================================================================
# TABLE 4.1 - Frequency of positive growth - intervals and proportion
# ====================================================================


table2 <- growth_summary %>%
  group_by(region_id2) %>%
  summarise(
    Positive_Intervals = sum(lo10 > 0, na.rm = TRUE),
    Valid_Intervals = sum(is.finite(lo10)),
    Percentage_Positive = ifelse(
      Valid_Intervals > 0,
      round(100 * Positive_Intervals / Valid_Intervals, 2),
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Latitude_Category = get_latitude(region_id2)
  ) %>%
  select(
    Latitude_Category,
    Region = region_id2,
    Positive_Intervals,
    Valid_Intervals,
    Percentage_Positive
  ) %>%
  arrange(Latitude_Category, Region)

write.csv(
  table2,
  file.path(table_dir, "Table2_PositiveGrowthFrequency.csv"),
  row.names = FALSE
)

print(table2)


# ========================================================================
# TABLE 4.2 - NET per-capita growth: mean, median, standard deviation,
#             minimum and maximum across ALL intervals in the window
#   No 90% envelope filter: every 200-year interval with a finite mean growth
#   rate is used, so negative (decline) and positive (growth) intervals both
#   contribute to the net result.
# ========================================================================


table3 <- growth_summary %>%
  group_by(region_id2) %>%
  summarise(
    Valid_Intervals = sum(is.finite(mean_g)),
    
    Mean_Growth = if (all(is.na(mean_g))) NA_real_
    else mean(mean_g, na.rm = TRUE),
    
    Median_Growth = if (all(is.na(mean_g))) NA_real_
    else median(mean_g, na.rm = TRUE),
    
    SD_Growth = if (sum(is.finite(mean_g)) < 2) NA_real_
    else sd(mean_g, na.rm = TRUE),
    
    Minimum_Growth = if (all(is.na(mean_g))) NA_real_
    else min(mean_g, na.rm = TRUE),
    
    Maximum_Growth = if (all(is.na(mean_g))) NA_real_
    else max(mean_g, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  mutate(
    Latitude_Category = get_latitude(region_id2)
  ) %>%
  select(
    Latitude_Category,
    Region = region_id2,
    Valid_Intervals,
    Mean_Growth,
    Median_Growth,
    SD_Growth,
    Minimum_Growth,
    Maximum_Growth
  ) %>%
  arrange(Latitude_Category, Region)

write.csv(
  table3,
  file.path(table_dir, "Table3_GrowthMagnitude.csv"),
  row.names = FALSE
)
View(table3)
print(table3)

writexl::write_xlsx(table3, file.path(table_dir, "Table3_NetGrowth.xlsx"))
message("\nAll three results tables saved to: ", table_dir)


# ============================================================
# PART V - JOURNAL-READY WORD TABLES (thesis Tables 3.1, 4.1, 4.2), SAA STYLE
#   Note: the .docx labels them 4.1-4.3; they were renumbered in the thesis.
#   Builds all three tables from table1..table3 (Part IV) and
#   writes them to one editable .docx:  ResultsTables/Chapter4_Tables.docx
# ============================================================

for (pkg in c("flextable", "officer")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(flextable)
library(officer)

# ---- Formatting settings (edit to match your thesis template) ---------------
FONT       <- "Times New Roman"
FONT_SIZE  <- 10        # table body size (pt)
DEC_GROWTH <- 3         # decimals for growth values
DEC_PCT    <- 1         # decimals for percentages
PAGE_BREAK_BETWEEN_TABLES <- TRUE
TABLE_WIDTH_IN <- 6.0   # USU text width in inches
WORD_FILE  <- file.path(table_dir, "Chapter4_Tables.docx")

# ---- Labels and ordering ----------------------------------------------------
region_order <- c("WestNLL", "EastNLL", "WestSLL", "EastSLL",
                  "WestNTR", "EastNTR", "WestSTR", "EastSTR",
                  "WestNHL", "EastNHL", "WestSHL", "EastSHL")

region_labels <- c(
  WestNLL = "Northwest Lucky Latitudes", EastNLL = "Northeast Lucky Latitudes",
  WestSLL = "Southwest Lucky Latitudes", EastSLL = "Southeast Lucky Latitudes",
  WestNTR = "Northwest Tropics",         EastNTR = "Northeast Tropics",
  WestSTR = "Southwest Tropics",         EastSTR = "Southeast Tropics",
  WestNHL = "Northwest High Latitudes",  EastNHL = "Northeast High Latitudes",
  WestSHL = "Southwest High Latitudes",  EastSHL = "Southeast High Latitudes"
)

DASH <- "—"   # em dash for "no value" (SAA style)
fmt_num <- function(x, d) {
  out <- rep(DASH, length(x)); ok <- is.finite(x)
  out[ok] <- formatC(x[ok], format = "f", digits = d, big.mark = ","); out
}
fmt_int <- function(x) {
  out <- rep(DASH, length(x)); ok <- is.finite(x)
  out[ok] <- formatC(x[ok], format = "d", big.mark = ","); out
}
fmt_k <- function(x) trimws(format(x, big.mark = ",", scientific = FALSE))

window_txt <- paste0(fmt_k(TRIM_RANGE[1]), "–", fmt_k(TRIM_RANGE[2]), " cal BP")

# ---- Common skeleton: all 12 regions in a fixed order -------------------------
base <- tibble(Region = region_order,
               Latitude_Category = get_latitude(region_order))

# =============================================================================
# Display data frames
#   Column headings: significant words capitalized, no abbreviations (SAA).
#   Stub headings (first columns): sentence-style capitalization.
# =============================================================================

# ---- Table 4.1 ----
t1 <- base %>%
  left_join(select(table1, Region, Radiocarbon_Dates, Percentage_of_Total,
                   Dates_in_Window), by = "Region")
d1 <- data.frame(
  cat = t1$Latitude_Category,
  reg = unname(region_labels[t1$Region]),
  n   = fmt_int(t1$Radiocarbon_Dates),
  pct = fmt_num(t1$Percentage_of_Total, DEC_PCT),
  win = fmt_int(t1$Dates_in_Window),
  stringsAsFactors = FALSE)
d1 <- rbind(d1, data.frame(
  cat = "", reg = "Total",
  n   = fmt_int(sum(t1$Radiocarbon_Dates, na.rm = TRUE)),
  pct = fmt_num(100, DEC_PCT),
  win = fmt_int(sum(t1$Dates_in_Window, na.rm = TRUE)),
  stringsAsFactors = FALSE))
labels1 <- c(cat = "Latitude category", reg = "Region",
             n = "Number of Radiocarbon Dates", pct = "Percentage of Total",
             win = "Number of Dates in Window")

# ---- Table 4.2 ----
t2 <- base %>%
  left_join(select(table2, Region, Positive_Intervals, Valid_Intervals,
                   Percentage_Positive), by = "Region")
d2 <- data.frame(
  cat = t2$Latitude_Category,
  reg = unname(region_labels[t2$Region]),
  pos = fmt_int(t2$Positive_Intervals),
  val = fmt_int(t2$Valid_Intervals),
  pct = fmt_num(t2$Percentage_Positive, DEC_PCT),
  stringsAsFactors = FALSE)
labels2 <- c(cat = "Latitude category", reg = "Region",
             pos = "Positive Intervals", val = "Valid Intervals",
             pct = "Percentage Positive")

# ---- Table 4.3 (net growth, all intervals; all 12 regions listed) ----
t3 <- base %>%
  left_join(select(table3, Region, Valid_Intervals, Mean_Growth, Median_Growth,
                   SD_Growth, Minimum_Growth, Maximum_Growth), by = "Region") %>%
  mutate(Valid_Intervals = ifelse(is.na(Valid_Intervals), 0L, Valid_Intervals))
d3 <- data.frame(
  cat  = t3$Latitude_Category,
  reg  = unname(region_labels[t3$Region]),
  val  = fmt_int(t3$Valid_Intervals),
  mean = fmt_num(t3$Mean_Growth,    DEC_GROWTH),
  med  = fmt_num(t3$Median_Growth,  DEC_GROWTH),
  sd   = fmt_num(t3$SD_Growth,      DEC_GROWTH),
  min  = fmt_num(t3$Minimum_Growth, DEC_GROWTH),
  max  = fmt_num(t3$Maximum_Growth, DEC_GROWTH),
  stringsAsFactors = FALSE)
labels3 <- c(cat = "Latitude category", reg = "Region",
             val = "Intervals", mean = "Mean", med = "Median",
             sd = "Standard Deviation", min = "Minimum", max = "Maximum")

# =============================================================================
# Table styling (SAA: rules above/below column headings and under last row only)
# =============================================================================
make_ft <- function(df, labels, merge_cat = FALSE, left_cols = 1, spanner = NULL) {
  
  ft <- flextable(df)
  ft <- set_header_labels(ft, values = as.list(labels))
  if (!is.null(spanner)) {
    ft <- add_header_row(ft, values = spanner$values, colwidths = spanner$colwidths)
  }
  
  ft <- border_remove(ft)
  ft <- font(ft, fontname = FONT, part = "all")
  ft <- fontsize(ft, size = FONT_SIZE, part = "all")
  ft <- color(ft, color = "black", part = "all")
  ft <- bold(ft, bold = FALSE, part = "all")     # SAA examples use plain headings
  ft <- padding(ft, padding.top = 2, padding.bottom = 2, part = "all")
  ft <- valign(ft, valign = "bottom", part = "header")
  ft <- valign(ft, valign = "center", part = "body")
  
  right_cols <- setdiff(seq_along(df), left_cols)
  ft <- align(ft, j = left_cols,  align = "left",   part = "all")
  ft <- align(ft, j = right_cols, align = "center", part = "all")
  
  if (merge_cat) {
    ft <- merge_v(ft, j = 1, part = "body")
    ft <- valign(ft, j = 1, valign = "top", part = "body")
  }
  
  rule <- fp_border(color = "black", width = 1)
  ft <- hline_top(ft, border = rule, part = "header")      # above column headings
  if (!is.null(spanner)) {
    ft <- hline(ft, i = 1, j = spanner$j, border = rule, part = "header")  # under spanning heads
  }
  ft <- hline_bottom(ft, border = rule, part = "header")   # below column headings
  ft <- hline_bottom(ft, border = rule, part = "body")     # under the last row
  
  ft <- autofit(ft)
  ft <- fit_to_width(ft, max_width = TABLE_WIDTH_IN)
  ft
}

ft1 <- make_ft(d1, labels1, merge_cat = TRUE, left_cols = 1:2)
ft2 <- make_ft(d2, labels2, merge_cat = TRUE, left_cols = 1:2)
ft3 <- make_ft(d3, labels3, merge_cat = TRUE, left_cols = 1:2,
               spanner = list(values = c("", "Per-Capita Growth Rate"),
                              colwidths = c(3, 5), j = 4:8))

# =============================================================================
# Notes (written below each table; abbreviations are spelled out here)
# =============================================================================
note1 <- paste0(
  "Dates are radiocarbon determinations with uncalibrated ages of ", fmt_k(AGE_PAD[1]), "–",
  fmt_k(AGE_PAD[2]), " radiocarbon years BP. Dates in window are those with a median ",
  "calibrated age within ", window_txt, ".")

note2 <- paste0(
  "Positive intervals are 200-year intervals in which the 10th percentile of per-capita ",
  "growth across ", n_sims, " simulated kernel density estimates exceeded zero. Valid ",
  "intervals are intervals with a computable growth estimate. Analysis window: ",
  window_txt, ".")

note3 <- paste0(
  "Net per-capita growth rate is the natural log of the kernel density estimate (KDE) at the ",
  "next time step divided by the KDE at the current time step, calculated for 200-year ",
  "intervals, and is summarized across all intervals in the analysis window (positive and ",
  "negative values alike); intervals are not restricted to those whose 90% envelope excludes ",
  "zero. Values are means across ", n_sims, " simulated KDEs for each interval. Intervals ",
  "is the number of 200-year intervals summarized. Analysis window: ", window_txt, ".")

# =============================================================================
# Assemble the Word document
# =============================================================================
txt_title <- fp_text(font.family = FONT, font.size = FONT_SIZE + 2)
txt_note  <- fp_text(font.family = FONT, font.size = FONT_SIZE)

# One centered title line above the table: "Table N. Title In Headline Case."
add_table <- function(doc, number, title, ft, note, page_break = TRUE) {
  keep <- fp_par(text.align = "center", keep_with_next = TRUE)
  doc <- body_add_fpar(doc, fpar(ftext(paste0(number, ". ", title, "."), txt_title),
                                 fp_p = keep))
  doc <- body_add_flextable(doc, ft, align = "center")
  doc <- body_add_fpar(doc, fpar(ftext(paste0("Note: ", note), txt_note),
                                 fp_p = fp_par(text.align = "left")))
  if (page_break) doc <- body_add_break(doc)
  doc
}

pb <- PAGE_BREAK_BETWEEN_TABLES
doc <- read_docx()
doc <- add_table(doc, "Table 4.1", "Radiocarbon Sample Sizes by Region", ft1, note1, pb)
doc <- add_table(doc, "Table 4.2", "Frequency of Positive Per-Capita Growth by Region", ft2, note2, pb)
doc <- add_table(doc, "Table 4.3", "Net Per-Capita Growth Rate by Region", ft3, note3, FALSE)

print(doc, target = WORD_FILE)
message("\nWord tables saved to: ", normalizePath(WORD_FILE, mustWork = FALSE))
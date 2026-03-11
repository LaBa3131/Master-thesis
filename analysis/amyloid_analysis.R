############################################
# PILOTPROJEKT: Amyloid-Belastung (%Area)
# Ziel:
# Einlesen aller Behandlungen aus einer Excel-Datei,
# Mittelung von 20 technischen Replikaten pro Behandlung
# und deskriptiver Vergleich der Amyloid-Belastung
############################################

# Pakete laden
library(tidyverse)
library(readxl)

# Excel-Datei (Dateinamen ggf. anpassen)
setwd("~/Library/CloudStorage/OneDrive-Uppsalauniversitet/Master thesis")
file <- "E2 exp. Abeta GPER.xlsx"

# Alle Sheets einlesen und Treatment hinzufügen
sheets <- excel_sheets(file)
skip_sheets <- c("Results", "Summary", "Overlap with Receptor")
sheets <- sheets[!(sheets %in% skip_sheets)]
print("Sheet names found:")
print(sheets)

data <- map_df(sheets, function(sheet) {
  df <- read_excel(file, sheet = sheet, .name_repair = "unique_quiet")
  
  # Standardize CS Date column name (handle variations)
  cs_date_candidates <- c("CS Date", "Cs Date", "CS_Date", "Date", "cs date", "cs_date")
  cs_date_col <- intersect(cs_date_candidates, names(df))[1]
  if (!is.na(cs_date_col)) {
    df <- df %>%
      rename(CS_Date = all_of(cs_date_col))
  }
  
  df %>%
    mutate(Treatment = str_trim(sheet))
})

# Enforce plotting order (keep all treatments, order the known ones)
treatment_order <- c(
  "2d + Abeta",
  "2d 100 nM E2 + Abeta",
  "2d+4 + Abeta",
  "2d+4 100 nM E2 + Abeta"
)

# Diagnostic: show which treatments are present/missing
print("Unique treatments in data:")
print(unique(data$Treatment))
print("Treatments expected but not found:")
print(setdiff(treatment_order, unique(data$Treatment)))

data <- data %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order)) %>%
  filter(!is.na(Treatment))

# Rename %Area or Percent_Area to an R-friendly column
if ("%Area" %in% names(data)) {
  data <- data %>% rename(Percent.Area = `%Area`)
} else if ("Percent_Area" %in% names(data)) {
  data <- data %>% rename(Percent.Area = Percent_Area)
} else if ("Percent.Area" %in% names(data)) {
  # Already correctly named
} else {
  warning("No percent area column found. Available columns: ", paste(names(data), collapse = ", "))
}

# Standardize background-corrected intensity column name if present
if ("Mean_intensity_BG_corrected" %in% names(data)) {
  data <- data %>% rename(Mean_intensity_corrected = Mean_intensity_BG_corrected)
}

# Add support for DAPI-normalized values (new macro output - primary metric for cross-experiment)
if ("Mean_DAPI_normalized" %in% names(data)) {
  has_dapi_normalized <- TRUE
} else {
  has_dapi_normalized <- FALSE
}

# Add support for Percent_Clustering (new macro output)
if ("Percent_Clustering" %in% names(data)) {
  has_clustering <- TRUE
} else {
  has_clustering <- FALSE
}

# Filter out rows marked as outliers if Outliers column exists
if ("Outliers" %in% names(data)) {
  cat("\nFiltering outliers based on Outliers column...\n")
  data <- data %>%
    filter(is.na(Outliers) | Outliers == "" | Outliers == 0)
} else if ("Outli" %in% names(data)) {
  cat("\nFiltering outliers based on Outli column...\n")
  data <- data %>%
    filter(is.na(Outli) | Outli == "" | Outli == 0)
}

# Add CS_Date column - use real column if it exists, otherwise create a dummy
has_cs_date <- "CS_Date" %in% names(data)
if (has_cs_date) {
  data <- data %>%
    mutate(CS_Date = as.factor(CS_Date))
} else {
  data <- data %>%
    mutate(CS_Date = as.factor(rep("All", nrow(.))))
}

# Qualitätskontrolle
summary(data$Percent.Area)

# Pilot-Auswertung:
# 20 Bilder = technische Replikate → 1 Wert pro Behandlung
pilot_summary <- data %>%
  group_by(Treatment) %>%
  summarise(
    Mean_PercentArea = mean(Percent.Area),
    SD = sd(Percent.Area),
    N_images = n(),
    .groups = "drop"
  )

print(pilot_summary)

# Plot (descriptive)
ggplot(pilot_summary,
       aes(x = Treatment, y = Mean_PercentArea)) +
  geom_col(fill = "gray75", width = 0.6) +
  geom_errorbar(
    aes(
      ymin = Mean_PercentArea - SD,
      ymax = Mean_PercentArea + SD
    ),
    width = 0.2
  ) +
  ylab("Amyloid burden (% area)") +
  xlab("") +
  theme_classic(base_size = 14)

# OPTIONAL: show individual images (illustrative only)
ggplot(data,
       aes(x = Treatment, y = Percent.Area, color = CS_Date)) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.6) +
  ylab("Amyloid burden (% area)") +
  xlab("") +
  scale_color_viridis_d(name = "CS Date") +
  theme_classic(base_size = 14) +
  theme(legend.position = "right")

# IMPORTANT:
# No statistics (pilot, n = 1 section per treatment)

############################################
# Extension: %Area per nucleus
# + Scatter cell count vs. amyloid per cell
############################################

# Ensure a cell-count column exists (tolerates common spellings)
cell_candidates <- c("Cell_Count", "cell number", "Cell number", "cell_number", "Cells", "cells", "N_cells", "Count", "count", "N", "n", "Nuclei", "nuclei")
cell_col <- intersect(cell_candidates, names(data))[1]
if (is.na(cell_col)) {
  cat("\nAvailable columns in data:\n")
  print(names(data))
  stop("Cell count column is missing. Please check available columns above and update cell_candidates if needed.")
}
cat("\nUsing cell count column:", cell_col, "\n")

# Compute %Area per nucleus (avoid division by zero)
# Check if CS_Date column exists (already standardized during data loading)
has_cs_date <- "CS_Date" %in% names(data)

data_normalized <- data %>%
  rename(Cells = all_of(cell_col)) %>%
  mutate(
    # Percent.Area is already a percentage; divide by cell count only
    PercentArea_per_cell = if_else(Cells > 0, Percent.Area / Cells, NA_real_)
  )

# Add CS_Date column - use real column if it exists, otherwise create a dummy
if (has_cs_date) {
  data_normalized <- data_normalized %>%
    mutate(CS_Date = as.factor(CS_Date))
} else {
  data_normalized <- data_normalized %>%
    mutate(CS_Date = as.factor(rep("All", nrow(.))))
}

# Remove any rows with NA in critical columns
data_normalized <- data_normalized %>%
  filter(!is.na(PercentArea_per_cell) & !is.na(Cells))

# -------- filter outliers (optional) --------
# Remove extreme outliers using IQR method (points beyond 1.5*IQR from Q1/Q3)
filter_outliers <- function(x) {
  q1 <- quantile(x, 0.25, na.rm = TRUE)
  q3 <- quantile(x, 0.75, na.rm = TRUE)
  iqr <- q3 - q1
  lower_bound <- q1 - 1.5 * iqr
  upper_bound <- q3 + 1.5 * iqr
  x >= lower_bound & x <= upper_bound
}

cat("\n=== Before outlier filtering ===")
cat("\nTotal rows:", nrow(data_normalized))
cat("\nRows per treatment:")
print(table(data_normalized$Treatment))

data_normalized <- data_normalized %>%
  mutate(keep_PercentArea = filter_outliers(PercentArea_per_cell)) %>%
  filter(keep_PercentArea) %>%
  select(-keep_PercentArea)

cat("\n=== After outlier filtering ===")
cat("\nTotal rows:", nrow(data_normalized))
cat("\nRows per treatment:")
print(table(data_normalized$Treatment))
cat("\n")

# Helper: bootstrap CI for the median (returns c(low, high))
median_ci <- function(x, reps = 2000, conf = 0.95) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(c(NA_real_, NA_real_))
  q <- (1 - conf) / 2
  boots <- replicate(reps, median(sample(x, length(x), replace = TRUE)))
  quantile(boots, c(q, 1 - q), na.rm = TRUE)
}

# Pilot summary (per nucleus)
pilot_summary_cells <- data_normalized %>%
  group_by(Treatment) %>%
  summarise(
    N_images = n(),
    N_cells_total = sum(Cells, na.rm = TRUE),
    Mean_PercentArea_per_cell = mean(PercentArea_per_cell, na.rm = TRUE),
    SD_PercentArea_per_cell = sd(PercentArea_per_cell, na.rm = TRUE),
    .groups = "drop"
  )

print(pilot_summary_cells)

# Median + IQR + bootstrap 95% CI (recommended for bounded/skewed % data)
pilot_summary_cells_median <- data_normalized %>%
  group_by(Treatment) %>%
  summarise(
    N_images = n(),
    Median_PercentArea_per_cell = median(PercentArea_per_cell, na.rm = TRUE),
    Q1 = quantile(PercentArea_per_cell, 0.25, na.rm = TRUE),
    Q3 = quantile(PercentArea_per_cell, 0.75, na.rm = TRUE),
    CI = list(median_ci(PercentArea_per_cell)),
    CI_low = map_dbl(CI, 1),
    CI_high = map_dbl(CI, 2),
    .groups = "drop"
  ) %>%
  select(-CI)

# Plot 1: %Area per cell (main result)
plot_percent_area_mean <- ggplot(pilot_summary_cells,
       aes(x = Treatment, y = Mean_PercentArea_per_cell)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(
    aes(
      ymin = Mean_PercentArea_per_cell - SD_PercentArea_per_cell,
      ymax = Mean_PercentArea_per_cell + SD_PercentArea_per_cell
    ),
    width = 0.2
  ) +
  ylab("Amyloid burden (% area per cell)") +
  xlab("") +
  theme_classic(base_size = 14)

# Plot 1b (preferred): median + IQR + bootstrap 95% CI with raw points
plot_percent_area_main <- ggplot() +
  geom_jitter(data = data_normalized,
              aes(x = Treatment, y = PercentArea_per_cell, color = CS_Date),
              width = 0.15, size = 2, alpha = 0.7) +
  geom_linerange(data = pilot_summary_cells_median,
                 aes(x = Treatment, ymin = Q1, ymax = Q3),
                 linewidth = 1.1, color = "black") +
  geom_pointrange(data = pilot_summary_cells_median,
                  aes(x = Treatment,
                      y = Median_PercentArea_per_cell,
                      ymin = CI_low,
                      ymax = CI_high),
                  shape = 21, fill = "white", size = 0.8, stroke = 0.8,
                  color = "black") +
  ylab("Amyloid burden (% area per cell)") +
  xlab("") +
  scale_color_viridis_d(name = "CS Date") +
  theme_classic(base_size = 14) +
  theme(legend.position = "right")

# Plot 2: cell count vs. amyloid per cell (confounder check)
plot_percent_area_vs_cells <- ggplot(data_normalized,
       aes(x = Cells, y = PercentArea_per_cell, color = Treatment)) +
  geom_point(size = 2.5, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, alpha = 0.5) +
  facet_wrap(~ Treatment, scales = "free") +
  ylab("Amyloid burden (% area per cell)") +
  xlab("Nuclei per image") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

############################################
# Extension: Integrated Signal analysis per nucleus
############################################

# Use background-corrected mean intensity if available, otherwise fall back to IntDen/Cells
if ("Mean_intensity_corrected" %in% names(data_normalized)) {
  cat("\nBackground-corrected intensity detected - using for integrated signal analysis\n")
  signal_label <- "Mean_intensity_BG_corrected (per cell)"
  data_normalized <- data_normalized %>%
    mutate(Signal_per_cell = Mean_intensity_corrected)
} else {
  # Ensure IntDen column exists (tolerates common spellings)
  intden_candidates <- c("IntDen", "RawIntDen", "IntegratedDensity")
  intden_col <- intersect(intden_candidates, names(data))[1]
  if (is.na(intden_col)) {
    cat("\nAvailable columns in data:\n")
    print(names(data))
    stop("Neither background-corrected intensity nor IntDen column found. Please check available columns.")
  }
  cat("\nUsing IntDen column:", intden_col, "\n")
  signal_label <- "Integrated density per cell (IntDen/Cells)"
  data_normalized <- data_normalized %>%
    mutate(Signal_per_cell = if_else(Cells > 0, .data[[intden_col]] / Cells, NA_real_))
}

# Filter outliers for integrated signal
cat("\n=== Before signal outlier filtering ===")
cat("\nTotal rows:", nrow(data_normalized))

data_normalized <- data_normalized %>%
  mutate(
    keep_Signal = filter_outliers(Signal_per_cell)
  ) %>%
  filter(keep_Signal) %>%
  select(-keep_Signal)

cat("\n=== After signal outlier filtering ===")
cat("\nTotal rows:", nrow(data_normalized))
cat("\n")

# Summary statistics for integrated signal per nucleus
pilot_summary_signal <- data_normalized %>%
  group_by(Treatment) %>%
  summarise(
    N_images = n(),
    N_cells_total = sum(Cells, na.rm = TRUE),
    Mean_Signal_per_cell = mean(Signal_per_cell, na.rm = TRUE),
    SD_Signal_per_cell = sd(Signal_per_cell, na.rm = TRUE),
    .groups = "drop"
  )

print(pilot_summary_signal)

# Median + IQR + bootstrap 95% CI for integrated signal
pilot_summary_signal_median <- data_normalized %>%
  group_by(Treatment) %>%
  summarise(
    N_images = n(),
    Median_Signal_per_cell = median(Signal_per_cell, na.rm = TRUE),
    Q1 = quantile(Signal_per_cell, 0.25, na.rm = TRUE),
    Q3 = quantile(Signal_per_cell, 0.75, na.rm = TRUE),
    CI = list(median_ci(Signal_per_cell)),
    CI_low = map_dbl(CI, 1),
    CI_high = map_dbl(CI, 2),
    .groups = "drop"
  ) %>%
  select(-CI)

# Plot: Integrated signal per nucleus (mean + SD)
plot_signal_mean <- ggplot(pilot_summary_signal,
       aes(x = Treatment, y = Mean_Signal_per_cell)) +
  geom_col(fill = "darkorange", width = 0.6) +
  geom_errorbar(
    aes(
      ymin = Mean_Signal_per_cell - SD_Signal_per_cell,
      ymax = Mean_Signal_per_cell + SD_Signal_per_cell
    ),
    width = 0.2
  ) +
  ylab(signal_label) +
  xlab("") +
  theme_classic(base_size = 14)

# Plot: Integrated signal per nucleus (median + IQR + bootstrap 95% CI with raw points)
plot_signal_main <- ggplot() +
  geom_jitter(data = data_normalized,
              aes(x = Treatment, y = Signal_per_cell, color = CS_Date),
              width = 0.15, size = 2, alpha = 0.7) +
  geom_linerange(data = pilot_summary_signal_median,
                 aes(x = Treatment, ymin = Q1, ymax = Q3),
                 linewidth = 1.1, color = "black") +
  geom_pointrange(data = pilot_summary_signal_median,
                  aes(x = Treatment,
                      y = Median_Signal_per_cell,
                      ymin = CI_low,
                      ymax = CI_high),
                  shape = 21, fill = "white", size = 0.8, stroke = 0.8,
                  color = "black") +
  ylab(signal_label) +
  xlab("") +
  scale_color_viridis_d(name = "CS Date") +
  theme_classic(base_size = 14) +
  theme(legend.position = "right")

# Plot: cell count vs. integrated signal per cell (confounder check)
plot_signal_vs_cells <- ggplot(data_normalized,
       aes(x = Cells, y = Signal_per_cell, color = Treatment)) +
  geom_point(size = 2.5, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, alpha = 0.5) +
  facet_wrap(~ Treatment, scales = "free") +
  ylab(signal_label) +
  xlab("Nuclei per image") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

############################################
# Extension: Primary Metric (DAPI-normalized) for cross-experiment comparison
############################################

if (has_dapi_normalized) {
  cat("\n=== PRIMARY METRIC FOR CROSS-EXPERIMENT COMPARISON ===")
  cat("\nMean_DAPI_normalized is recommended for comparing amyloid levels across different timepoints/experiments.\n")

  data_normalized <- data_normalized %>% mutate(Primary_Metric = Mean_DAPI_normalized)
  primary_summary <- data_normalized %>%
    group_by(Treatment) %>%
    summarise(
      N_images = n(),
      Mean_DAPI_normalized = mean(Primary_Metric, na.rm = TRUE),
      SD_DAPI_normalized = sd(Primary_Metric, na.rm = TRUE),
      .groups = "drop"
    )
  print(primary_summary)

  plot_primary_metric <- ggplot(data_normalized,
                                aes(x = Treatment, y = Primary_Metric, color = CS_Date)) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
    geom_col(data = primary_summary,
             aes(x = Treatment, y = Mean_DAPI_normalized),
             fill = "gray60", alpha = 0.3, width = 0.6, inherit.aes = FALSE) +
    geom_errorbar(data = primary_summary,
                  aes(x = Treatment,
                      ymin = Mean_DAPI_normalized - SD_DAPI_normalized,
                      ymax = Mean_DAPI_normalized + SD_DAPI_normalized),
                  width = 0.2, inherit.aes = FALSE) +
    ylab("Amyloid (Mean_DAPI_normalized)") +
    xlab("") +
    scale_color_viridis_d(name = "CS Date") +
    theme_classic(base_size = 14) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1),
          legend.position = "right")
}

# Primary outputs (amyloid burden + intensity)
print(plot_percent_area_main)
print(plot_signal_main)

# Optional supporting plots
print(plot_percent_area_mean)
print(plot_percent_area_vs_cells)
print(plot_signal_mean)
print(plot_signal_vs_cells)
if (exists("plot_primary_metric")) print(plot_primary_metric)


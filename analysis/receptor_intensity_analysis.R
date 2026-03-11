# Combined amyloid/receptor analysis with percent area and intensity per cell
# - Reads all .xlsx files in the base directory (multiple workbooks, multiple sheets)
# - Expects columns: %Area, IntDen, Mean, Area, RawIntDen, MinThr, MaxThr, cell number
# - Computes per-cell percent area and per-cell integrated density
# - Produces summaries and plots using median/IQR + bootstrap 95% CI (recommended)

library(tidyverse)
library(readxl)

# -------- paths and files --------
setwd("~/Library/CloudStorage/OneDrive-Uppsalauniversitet/Master thesis")
# Specify which Excel files to read (adjust filenames as needed)
excel_files <- c("E2 exp. Receptor GPER.xlsx")  # Add more files like: c("file1.xlsx", "file2.xlsx")

# Define treatment order (extend as needed)
treatment_order <- c(
  "3d",
  "3d + Abeta",
  "3d+4",
  "3d+4 + Abeta",
  "3d 500 nM E2",
  "3d 500 nM E2 + Abeta",
  "3d+4 500 nM E2",
  "3d+4 500 nM E2 + Abeta",
  "3d 100 nM Fulvestrant",
  "3d 100 nM Fulvestrant + Abeta",
  "3d+4 100 nM Fulvestrant",
  "3d+4 100 nM Fulvestrant +Abeta",
  "3d 1 µM Fulvestrant",
  "3d 1 µM Fulvestrant + Abeta",
  "3d+4 1 µM Fulvestrant",
  "3d+4 1 µM Fulvestrant +Abeta",
  "3d 1 µM G-15",
  "3d 1 µM G-15 + Abeta",
  "3d+4 1 µM G-15",
  "3d+4 1 µM G-15 + Abeta",
  "3d 10 µM G-15",
  "3d 10 µM G-15 + Abeta",
  "3d+4 10 µM G-15",
  "3d+4 10 µM G-15 + Abeta"
)

# -------- helpers --------
median_ci <- function(x, reps = 2000, conf = 0.95) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(c(NA_real_, NA_real_))
  q <- (1 - conf) / 2
  boots <- replicate(reps, median(sample(x, length(x), replace = TRUE)))
  quantile(boots, c(q, 1 - q), na.rm = TRUE)
}

# Standardize cell-count column names
cell_candidates <- c("Cell_Count", "cell number", "Cell number", "cell_number", "Cells", "cells", "N_cells", "Count", "count", "N", "n", "Nuclei", "nuclei")

# -------- load all files/sheets --------
read_one_file <- function(f) {
  sheets <- excel_sheets(f)
  # Skip sheets named "Results" (ImageJ output) and other non-data sheets
  skip_sheets <- c("Results", "Summary")
  sheets <- sheets[!(sheets %in% skip_sheets)]

  sheet_data <- map(sheets, function(sh) {
    df <- read_excel(f, sheet = sh, .name_repair = "unique_quiet")
    df <- df %>%
      mutate(
        across(any_of(c("Label", "Target_Protein", "Image_ID", "Cell_ID")), as.character),
        across(any_of(c("CS Date", "Cs Date", "CS_Date", "Date", "cs date", "cs_date")), as.character)
      )
    
    # Print available columns for debugging
    cat("\nSheet:", sh, "\nAvailable columns:", paste(names(df), collapse = ", "), "\n")
    
    cell_col <- intersect(cell_candidates, names(df))[1]
    if (is.na(cell_col)) {
      if ("Cell_ID" %in% names(df)) {
        df_renamed <- df %>% mutate(Cells = 1)
      } else {
        warning(paste("Skipping", basename(f), "sheet", sh, "- missing cell count column. Available columns:", paste(names(df), collapse = ", ")))
        return(NULL)
      }
    } else {
      df_renamed <- df %>%
        rename(Cells = all_of(cell_col))
    }
    
    # Handle %Area, Percent_Area, and Percent.Area column names
    if ("%Area" %in% names(df_renamed)) {
      df_renamed <- df_renamed %>% rename(Percent.Area = `%Area`)
    } else if ("Percent_Area" %in% names(df_renamed)) {
      df_renamed <- df_renamed %>% rename(Percent.Area = Percent_Area)
    } else if ("Percent.Area" %in% names(df_renamed)) {
      # Already named correctly
    } else {
      warning(paste("Sheet", sh, "- no percent area column found"))
    }
    
    # Handle new macro outputs: Mean_intensity_BG_corrected, Mean_DAPI_normalized, Percent_Clustering
    # These are optional and will be used if present
    if ("Mean_intensity_BG_corrected" %in% names(df_renamed)) {
      df_renamed <- df_renamed %>% rename(Mean_intensity_corrected = Mean_intensity_BG_corrected)
    }
    
    # Filter out rows marked as outliers if Outliers column exists
    if ("Outliers" %in% names(df_renamed) || "Outli" %in% names(df_renamed)) {
      outlier_col <- if("Outliers" %in% names(df_renamed)) "Outliers" else "Outli"
      df_renamed <- df_renamed %>%
        filter(is.na(.data[[outlier_col]]) | .data[[outlier_col]] == "" | .data[[outlier_col]] == 0)
    }
    
    # Standardize CS Date column name (handle variations)
    cs_date_candidates <- c("CS Date", "Cs Date", "CS_Date", "Date", "cs date", "cs_date")
    cs_date_col <- intersect(cs_date_candidates, names(df_renamed))[1]
    if (!is.na(cs_date_col)) {
      df_renamed <- df_renamed %>%
        rename(CS_Date = all_of(cs_date_col))
    }
    
    df_renamed %>%
      mutate(
        Treatment = str_trim(sh),
        SourceFile = basename(f)
      )
  })

  sheet_data <- compact(sheet_data)
  if (length(sheet_data) == 0) return(tibble())

  # Harmonize mixed text/logical columns across sheets before row-binding
  char_cols <- sheet_data %>%
    map(~ names(.x)[vapply(.x, is.character, logical(1))]) %>%
    unlist(use.names = FALSE) %>%
    unique()

  map_df(sheet_data, ~ mutate(.x, across(any_of(char_cols), as.character)))
}

data_raw <- map_df(excel_files, read_one_file)

# Keep only expected treatments (warn on others)
unknown_treatments <- setdiff(unique(data_raw$Treatment), treatment_order)
if (length(unknown_treatments) > 0) {
  warning("Unexpected treatments present: ", paste(unknown_treatments, collapse = ", "))
  treatment_order <- c(treatment_order, setdiff(unknown_treatments, treatment_order))
}

data <- data_raw %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

# -------- per-cell metrics --------
# Check if macro already calculated per-cell values
has_precalc_intden <- "IntDen_per_cell" %in% names(data)
has_cs_date <- "CS_Date" %in% names(data)

if (has_precalc_intden) {
  cat("\nUsing pre-calculated per-cell values from macro\n")
  data_normalized <- data %>%
    rename(
      PercentArea_per_cell = Mean_per_cell,
      IntDen_per_cell_macro = IntDen_per_cell
    ) %>%
    mutate(
      # Recalculate when raw % area is available; otherwise keep macro-provided values
      PercentArea_per_cell = if_else(!is.na(Percent.Area) & Cells > 0,
                                     Percent.Area / Cells,
                                     PercentArea_per_cell),
      IntDen_per_cell = if_else(Cells > 0, IntDen / Cells, NA_real_),
      Mean_intensity = Mean
    )
} else {
  cat("\nCalculating per-cell values from raw data\n")
  data_normalized <- data %>%
    mutate(
      PercentArea_per_cell = if_else(Cells > 0, Percent.Area / Cells, NA_real_),
      IntDen_per_cell = if_else(Cells > 0, IntDen / Cells, NA_real_),
      Mean_intensity = Mean
    )
}

# Primary expression metric: always use background-corrected mean intensity
if (!("Mean_intensity_corrected" %in% names(data_normalized))) {
  stop("Mean_intensity_BG_corrected is required for primary analysis. Please regenerate data with the per-cell macro output column Mean_intensity_BG_corrected.")
}

data_normalized <- data_normalized %>%
  mutate(Primary_Metric = Mean_intensity_corrected)

# Optional QC-only DAPI-normalized metric (not used as primary)
has_dapi_qc <- "Mean_DAPI_normalized" %in% names(data_normalized)
if (has_dapi_qc) {
  cat("\nDAPI-normalized values detected (QC-only, not used as primary expression metric)\n")
}

if ("Percent_Clustering" %in% names(data_normalized)) {
  cat("Percent clustering detected (indicates punctate signal distribution)\n")
  has_clustering <- TRUE
} else {
  has_clustering <- FALSE
}

# Unified intensity metric for expression analysis
data_normalized <- data_normalized %>%
  mutate(Intensity_per_cell = Mean_intensity_corrected)

# Add CS_Date column - use real column if it exists, otherwise create a dummy
if (has_cs_date) {
  data_normalized <- data_normalized %>%
    mutate(CS_Date = as.factor(CS_Date))
} else {
  data_normalized <- data_normalized %>%
    mutate(CS_Date = as.factor(rep("All", nrow(.))))
}

# Remove any rows with NA in critical columns before outlier filtering
cat("\n=== Checking for NA values ===")
cat("\nRows with NA in PercentArea_per_cell:", sum(is.na(data_normalized$PercentArea_per_cell)))
cat("\nRows with NA in IntDen_per_cell:", sum(is.na(data_normalized$IntDen_per_cell)))
cat("\nRows with NA in Cells:", sum(is.na(data_normalized$Cells)))
cat("\nRows with NA in CS_Date:", sum(is.na(data_normalized$CS_Date)))
cat("\n")

data_normalized <- data_normalized %>%
  filter(!is.na(Intensity_per_cell) & !is.na(Cells))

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
  mutate(
    keep_IntDen = filter_outliers(IntDen_per_cell),
    keep_PercentArea = is.na(PercentArea_per_cell) | filter_outliers(PercentArea_per_cell),
    keep_Primary = is.na(Primary_Metric) | filter_outliers(Primary_Metric)
  ) %>%
  # Exclude extreme outliers from all analyses
  filter(keep_IntDen & keep_PercentArea & keep_Primary) %>%
  select(-keep_IntDen, -keep_PercentArea, -keep_Primary)

cat("\n=== After outlier filtering ===")
cat("\nTotal rows:", nrow(data_normalized))
cat("\nRows per treatment:")
print(table(data_normalized$Treatment))
cat("\n")

# Data for plotting (same as data_normalized, no further filtering needed)
data_plot <- data_normalized

# -------- summaries --------
pilot_summary_cells <- data_normalized %>%
  group_by(Treatment) %>%
  summarise(
    N_images = n(),
    N_cells_total = sum(Cells, na.rm = TRUE),
    Mean_PercentArea_per_cell = mean(PercentArea_per_cell, na.rm = TRUE),
    SD_PercentArea_per_cell = sd(PercentArea_per_cell, na.rm = TRUE),
    Mean_Intensity_per_cell = mean(Intensity_per_cell, na.rm = TRUE),
    SD_Intensity_per_cell = sd(Intensity_per_cell, na.rm = TRUE),
    Mean_Primary_Metric = mean(Primary_Metric, na.rm = TRUE),
    SD_Primary_Metric = sd(Primary_Metric, na.rm = TRUE),
    .groups = "drop"
  )

pilot_summary_cells_median <- data_normalized %>%
  group_by(Treatment) %>%
  summarise(
    N_images = n(),
    Median_PercentArea_per_cell = median(PercentArea_per_cell, na.rm = TRUE),
    Q1_PercentArea = quantile(PercentArea_per_cell, 0.25, na.rm = TRUE),
    Q3_PercentArea = quantile(PercentArea_per_cell, 0.75, na.rm = TRUE),
    CI_PercentArea = list(median_ci(PercentArea_per_cell)),
    CI_PercentArea_low = map_dbl(CI_PercentArea, 1),
    CI_PercentArea_high = map_dbl(CI_PercentArea, 2),
    Median_Intensity_per_cell = median(Intensity_per_cell, na.rm = TRUE),
    Q1_Intensity = quantile(Intensity_per_cell, 0.25, na.rm = TRUE),
    Q3_Intensity = quantile(Intensity_per_cell, 0.75, na.rm = TRUE),
    CI_Intensity = list(median_ci(Intensity_per_cell)),
    CI_Intensity_low = map_dbl(CI_Intensity, 1),
    CI_Intensity_high = map_dbl(CI_Intensity, 2),
    Median_Primary_Metric = median(Primary_Metric, na.rm = TRUE),
    Q1_Primary = quantile(Primary_Metric, 0.25, na.rm = TRUE),
    Q3_Primary = quantile(Primary_Metric, 0.75, na.rm = TRUE),
    CI_Primary = list(median_ci(Primary_Metric)),
    CI_Primary_low = map_dbl(CI_Primary, 1),
    CI_Primary_high = map_dbl(CI_Primary, 2),
    .groups = "drop"
  ) %>%
  select(-CI_PercentArea, -CI_Intensity, -CI_Primary)

# -------- plots --------
# Labels for primary result metrics
intensity_label <- "Mean_intensity_BG_corrected (per cell)"

# Percent area per nucleus (median/IQR + CI) with raw points (outliers excluded)
plot_percent_area <- ggplot() +
  geom_jitter(data = data_plot,
              aes(x = Treatment, y = PercentArea_per_cell, color = CS_Date),
              width = 0.15, size = 2, alpha = 0.7) +
  geom_linerange(data = pilot_summary_cells_median,
                 aes(x = Treatment, ymin = Q1_PercentArea, ymax = Q3_PercentArea),
                 linewidth = 1.1, color = "black") +
  geom_pointrange(data = pilot_summary_cells_median,
                  aes(x = Treatment,
                      y = Median_PercentArea_per_cell,
                      ymin = CI_PercentArea_low,
                      ymax = CI_PercentArea_high),
                  shape = 21, fill = "white", size = 0.8, stroke = 0.8,
                  color = "black") +
  ylab("% area per nucleus") +
  xlab("") +
  scale_color_viridis_d(name = "CS Date") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1),
        legend.position = "right")

# Intensity per nucleus (median/IQR + CI) with raw points (outliers excluded)
plot_intensity <- ggplot() +
  geom_jitter(data = data_plot,
              aes(x = Treatment, y = Intensity_per_cell, color = CS_Date),
              width = 0.15, size = 2, alpha = 0.7) +
  geom_linerange(data = pilot_summary_cells_median,
                 aes(x = Treatment, ymin = Q1_Intensity, ymax = Q3_Intensity),
                 linewidth = 1.1, color = "black") +
  geom_pointrange(data = pilot_summary_cells_median,
                  aes(x = Treatment,
                      y = Median_Intensity_per_cell,
                      ymin = CI_Intensity_low,
                      ymax = CI_Intensity_high),
                  shape = 21, fill = "white", size = 0.8, stroke = 0.8,
                  color = "black") +
  ylab(intensity_label) +
  xlab("") +
  scale_color_viridis_d(name = "CS Date") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1),
        legend.position = "right")
# Primary metric plot (expression)
metric_label <- "Mean_intensity_BG_corrected (primary expression metric)"

plot_primary_metric <- ggplot() +
  geom_jitter(data = data_plot,
              aes(x = Treatment, y = Primary_Metric, color = CS_Date),
              width = 0.15, size = 2, alpha = 0.7) +
  geom_linerange(data = pilot_summary_cells_median,
                 aes(x = Treatment, ymin = Q1_Primary, ymax = Q3_Primary),
                 linewidth = 1.1, color = "black") +
  geom_pointrange(data = pilot_summary_cells_median,
                  aes(x = Treatment,
                      y = Median_Primary_Metric,
                      ymin = CI_Primary_low,
                      ymax = CI_Primary_high),
                  shape = 21, fill = "white", size = 0.8, stroke = 0.8,
                  color = "black") +
  ylab(metric_label) +
  xlab("") +
  scale_color_viridis_d(name = "CS Date") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1),
        legend.position = "right")

if (has_dapi_qc) {
  plot_dapi_qc <- ggplot(data_plot,
                         aes(x = Treatment, y = Mean_DAPI_normalized, color = CS_Date)) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
    ylab("Mean_DAPI_normalized (QC only)") +
    xlab("") +
    scale_color_viridis_d(name = "CS Date") +
    theme_classic(base_size = 14) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1),
          legend.position = "right")
}

# Bar charts with median and bootstrap CI
plot_percent_area_bar <- ggplot(pilot_summary_cells_median,
                                aes(x = Treatment, y = Median_PercentArea_per_cell)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(aes(ymin = CI_PercentArea_low, ymax = CI_PercentArea_high),
                width = 0.2, color = "black") +
  ylab("% area per nucleus (median)") +
  xlab("") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

plot_intensity_bar <- ggplot(pilot_summary_cells_median,
                             aes(x = Treatment, y = Median_Intensity_per_cell)) +
  geom_col(fill = "gray70", color = "gray40", width = 0.6) +
  geom_errorbar(aes(ymin = CI_Intensity_low, ymax = CI_Intensity_high),
                width = 0.2, color = "black") +
  ylab(intensity_label) +
  xlab("") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

plot_primary_metric_bar <- ggplot(pilot_summary_cells_median,
                                  aes(x = Treatment, y = Median_Primary_Metric)) +
  geom_col(fill = "gray50", color = "gray25", width = 0.6) +
  geom_errorbar(aes(ymin = CI_Primary_low, ymax = CI_Primary_high),
                width = 0.2, color = "black") +
  ylab(metric_label) +
  xlab("") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

# Confounder check: cell count vs. intensity per cell (outliers excluded)
plot_cells_vs_intensity <- ggplot(data_plot,
       aes(x = Cells, y = Intensity_per_cell, color = Treatment)) +
  geom_point(size = 2.5, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, alpha = 0.5) +
  facet_wrap(~ Treatment, scales = "free") +
  ylab(intensity_label) +
  xlab("Nuclei per image") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

# Print summaries and plots when sourced
print(pilot_summary_cells)
print(pilot_summary_cells_median)
# Primary result plots
print(plot_intensity)
print(plot_primary_metric)
print(plot_intensity_bar)
print(plot_primary_metric_bar)

# Optional diagnostics
print(plot_percent_area)
print(plot_percent_area_bar)
print(plot_cells_vs_intensity)
if (exists("plot_dapi_qc")) print(plot_dapi_qc)

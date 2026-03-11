# Colocalization analysis: Amyloid vs Estrogen Receptor overlap
# - Reads amyloid and receptor Excel files
# - Aligns data by treatment
# - Computes Pearson correlation and overlap metrics
# - Produces scatter plots and summary statistics

library(tidyverse)
library(readxl)

# -------- setup --------
setwd("~/Library/CloudStorage/OneDrive-Uppsalauniversitet/Master thesis")

# Check available files
all_files <- list.files(".", pattern = "\\.xlsx$")
print("Available Excel files in directory:")
print(all_files)

# Specify files (update these filenames if they differ)
amyloid_file <- "E2 exp. Abeta GPER.xlsx"
receptor_file <- "E2 exp. Receptor GPER.xlsx"

# Verify files exist
if (!file.exists(amyloid_file)) stop(paste("Amyloid file not found:", amyloid_file))
if (!file.exists(receptor_file)) stop(paste("Receptor file not found:", receptor_file))

# Standardize cell-count column names
cell_candidates <- c("Cell_Count", "cell number", "Cell number", "cell_number", "Cells", "cells", "N_cells", "Count", "count", "N", "n", "Nuclei", "nuclei")

# -------- load and prepare data --------
read_and_prep <- function(f, channel_name) {
  sheets <- excel_sheets(f)
  skip_sheets <- c("Results", "Summary")
  sheets <- sheets[!(sheets %in% skip_sheets)]

  sheet_data <- map(sheets, function(sh) {
    df <- read_excel(f, sheet = sh, .name_repair = "unique_quiet")
    df <- df %>%
      mutate(
        across(any_of(c("Label", "Target_Protein", "Image_ID", "Cell_ID", "Outline_Threshold", "Morphology_Threshold")), as.character),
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
      df_renamed <- df_renamed %>% rename(PercentArea = `%Area`)
    } else if ("Percent_Area" %in% names(df_renamed)) {
      df_renamed <- df_renamed %>% rename(PercentArea = Percent_Area)
    } else if ("Percent.Area" %in% names(df_renamed)) {
      df_renamed <- df_renamed %>% rename(PercentArea = Percent.Area)
    } else {
      df_renamed <- df_renamed %>% mutate(PercentArea = NA_real_)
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
    
    # Handle new macro outputs: Mean_intensity_BG_corrected, Mean_DAPI_normalized, Percent_Clustering
    if ("Mean_intensity_BG_corrected" %in% names(df_renamed)) {
      df_renamed <- df_renamed %>% rename(Mean_intensity_corrected = Mean_intensity_BG_corrected)
    }
    
    # Get list of columns to select (handle both old and new macro outputs)
    cols_to_select <- c("PercentArea", "IntDen", "Mean", "Cells", "Treatment", "Channel", "Image_ID")
    optional_cols <- c("Mean_intensity_corrected", "Mean_DAPI_normalized", "Percent_Clustering")
    avail_optional <- intersect(optional_cols, names(df_renamed))
    cols_to_select <- c(cols_to_select, avail_optional)

    if (!("IntDen" %in% names(df_renamed))) df_renamed <- df_renamed %>% mutate(IntDen = NA_real_)
    if (!("Mean" %in% names(df_renamed))) df_renamed <- df_renamed %>% mutate(Mean = NA_real_)
    
    df_renamed %>%
      mutate(
        Treatment = str_trim(sh),
        Channel = channel_name
      ) %>%
      # Use Image_ID from data if available, otherwise create sequential ID
      mutate(Image_ID = if("Image_ID" %in% names(.)) as.numeric(Image_ID) else row_number()) %>%
      select(any_of(cols_to_select))
  })

  sheet_data <- compact(sheet_data)
  if (length(sheet_data) == 0) return(tibble())

  char_cols <- sheet_data %>%
    map(~ names(.x)[vapply(.x, is.character, logical(1))]) %>%
    unlist(use.names = FALSE) %>%
    unique()

  map_df(sheet_data, ~ mutate(.x, across(any_of(char_cols), as.character)))
}

amyloid <- read_and_prep(amyloid_file, "Amyloid")
receptor <- read_and_prep(receptor_file, "Receptor_ERalpha")

# -------- align data --------
# Merge by treatment and image number (assumes same image order in both files)
colocalized <- amyloid %>%
  rename_with(~ paste0("Amyloid_", .), -c(Treatment, Image_ID)) %>%
  inner_join(
    receptor %>%
      rename_with(~ paste0("Receptor_", .), -c(Treatment, Image_ID)),
    by = c("Treatment", "Image_ID")
  )

if (!("Amyloid_Mean_intensity_corrected" %in% names(colocalized))) colocalized$Amyloid_Mean_intensity_corrected <- NA_real_
if (!("Receptor_Mean_intensity_corrected" %in% names(colocalized))) colocalized$Receptor_Mean_intensity_corrected <- NA_real_

colocalized <- colocalized %>%
  # Compute per-cell normalized metrics
  # Prefer background-corrected intensity if available, otherwise use IntDen
  mutate(
    Amyloid_per_cell = if_else(Amyloid_Cells > 0, Amyloid_PercentArea / Amyloid_Cells, NA_real_),
    Receptor_per_cell = if_else(Receptor_Cells > 0, Receptor_PercentArea / Receptor_Cells, NA_real_),
    # Use corrected intensity if available
    Amyloid_Intensity_metric = coalesce(Amyloid_Mean_intensity_corrected, Amyloid_IntDen),
    Receptor_Intensity_metric = coalesce(Receptor_Mean_intensity_corrected, Receptor_IntDen),
    Amyloid_Intensity_per_cell = if_else(Amyloid_Cells > 0, Amyloid_Intensity_metric / Amyloid_Cells, NA_real_),
    Receptor_Intensity_per_cell = if_else(Receptor_Cells > 0, Receptor_Intensity_metric / Receptor_Cells, NA_real_)
  )

if (nrow(colocalized) == 0) {
  stop("No overlapping Treatment + Image_ID pairs found between amyloid and receptor files. Check that both workbooks contain matching sheet names and image IDs.")
}

# -------- filter outliers --------
filter_outliers <- function(x) {
  q1 <- quantile(x, 0.25, na.rm = TRUE)
  q3 <- quantile(x, 0.75, na.rm = TRUE)
  iqr <- q3 - q1
  lower_bound <- q1 - 1.5 * iqr
  upper_bound <- q3 + 1.5 * iqr
  x >= lower_bound & x <= upper_bound
}

cat("\n=== Before outlier filtering ===")
cat("\nTotal rows:", nrow(colocalized))
cat("\nRows per treatment:")
print(table(colocalized$Treatment))

colocalized <- colocalized %>%
  mutate(
    keep_Amyloid = filter_outliers(Amyloid_Intensity_per_cell),
    keep_Receptor = filter_outliers(Receptor_Intensity_per_cell)
  ) %>%
  filter(keep_Amyloid & keep_Receptor) %>%
  select(-keep_Amyloid, -keep_Receptor)

cat("\n=== After outlier filtering ===")
cat("\nTotal rows:", nrow(colocalized))
cat("\nRows per treatment:")
print(table(colocalized$Treatment))
cat("\n")

# -------- correlation analysis --------
correlation_summary <- colocalized %>%
  group_by(Treatment) %>%
  summarise(
    N_images = n(),
    # Intensity per cell correlations (background-corrected if available)
    Corr_Intensity = cor(Amyloid_Intensity_per_cell, Receptor_Intensity_per_cell, use = "complete.obs"),
    # %Area per cell correlations
    Corr_PercentArea = cor(Amyloid_per_cell, Receptor_per_cell, use = "complete.obs"),
    # Manders' overlap coefficient (fraction of signal overlap)
    # M1 = fraction of Amyloid that colocalizes with Receptor
    Manders_M1 = {
      amyl <- Amyloid_Intensity_per_cell[is.finite(Amyloid_Intensity_per_cell) & is.finite(Receptor_Intensity_per_cell)]
      recep <- Receptor_Intensity_per_cell[is.finite(Amyloid_Intensity_per_cell) & is.finite(Receptor_Intensity_per_cell)]
      sum(amyl[recep > quantile(recep, 0.25, na.rm = TRUE)]) / sum(amyl)
    },
    # M2 = fraction of Receptor that colocalizes with Amyloid
    Manders_M2 = {
      amyl <- Amyloid_Intensity_per_cell[is.finite(Amyloid_Intensity_per_cell) & is.finite(Receptor_Intensity_per_cell)]
      recep <- Receptor_Intensity_per_cell[is.finite(Amyloid_Intensity_per_cell) & is.finite(Receptor_Intensity_per_cell)]
      sum(recep[amyl > quantile(amyl, 0.25, na.rm = TRUE)]) / sum(recep)
    },
    .groups = "drop"
  )

print("=== Correlation & Manders' Overlap Summary ===")
print(correlation_summary)

# -------- scatter plots --------
# Prepare annotation data with statistics for each treatment
stats_for_plots <- colocalized %>%
  group_by(Treatment) %>%
  summarise(
    Corr_Intensity = cor(Amyloid_Intensity_per_cell, Receptor_Intensity_per_cell, use = "complete.obs"),
    Corr_PercentArea = cor(Amyloid_per_cell, Receptor_per_cell, use = "complete.obs"),
    N = n(),
    # Manders for intensity
    Manders_M1_text = {
      amyl <- Amyloid_Intensity_per_cell[is.finite(Amyloid_Intensity_per_cell) & is.finite(Receptor_Intensity_per_cell)]
      recep <- Receptor_Intensity_per_cell[is.finite(Amyloid_Intensity_per_cell) & is.finite(Receptor_Intensity_per_cell)]
      round(sum(amyl[recep > quantile(recep, 0.25, na.rm = TRUE)]) / sum(amyl), 3)
    },
    Manders_M2_text = {
      amyl <- Amyloid_Intensity_per_cell[is.finite(Amyloid_Intensity_per_cell) & is.finite(Receptor_Intensity_per_cell)]
      recep <- Receptor_Intensity_per_cell[is.finite(Amyloid_Intensity_per_cell) & is.finite(Receptor_Intensity_per_cell)]
      round(sum(recep[amyl > quantile(amyl, 0.25, na.rm = TRUE)]) / sum(recep), 3)
    },
    .groups = "drop"
  )

# Prepare Manders data for visualization (long format)
manders_plot_data <- stats_for_plots %>%
  select(Treatment, Manders_M1_text, Manders_M2_text) %>%
  rename(M1 = Manders_M1_text, M2 = Manders_M2_text) %>%
  pivot_longer(cols = c(M1, M2), names_to = "Coefficient", values_to = "Value")

# Manders coefficient visualization
plot_manders <- ggplot(manders_plot_data,
       aes(x = Treatment, y = Value, fill = Coefficient)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_text(aes(label = round(Value, 3)),
            position = position_dodge(width = 0.7),
            vjust = -0.3, size = 3.5) +
  ylab("Manders Coefficient (0-1)") +
  xlab("") +
  ylim(0, 1) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 20, hjust = 1))

# Plot 1: Intensity per cell correlation with Manders coefficients
plot_coloc_intensity <- ggplot(colocalized,
       aes(x = Amyloid_Intensity_per_cell, y = Receptor_Intensity_per_cell, color = Treatment)) +
  geom_point(size = 2.5, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2) +
  facet_wrap(~ Treatment, scales = "free") +
  # Add statistics as text
  geom_text(data = stats_for_plots,
            aes(x = -Inf, y = Inf, label = paste0("r = ", round(Corr_Intensity, 3), 
                                                     "\nM1 = ", Manders_M1_text,
                                                     "\nM2 = ", Manders_M2_text,
                                                     "\nN = ", N)),
            vjust = 1.1, hjust = -0.05, size = 3.5, color = "black", parse = FALSE) +
  xlab("Amyloid (Intensity per nucleus)") +
  ylab("ER-alpha (Intensity per nucleus)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

# Plot 2: %Area per cell correlation
plot_coloc_area <- ggplot(colocalized,
       aes(x = Amyloid_per_cell, y = Receptor_per_cell, color = Treatment)) +
  geom_point(size = 2.5, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2) +
  facet_wrap(~ Treatment, scales = "free") +
  # Add correlation and N as text
  geom_text(data = stats_for_plots,
            aes(x = -Inf, y = Inf, label = paste0("r = ", round(Corr_PercentArea, 3), 
                                                     "\nN = ", N)),
            vjust = 1.1, hjust = -0.05, size = 3.5, color = "black", parse = FALSE) +
  xlab("Amyloid (% area per nucleus)") +
  ylab("ER-alpha (% area per nucleus)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

# Plot 3: Overall correlation (all treatments combined)
overall_stats <- data.frame(
  Corr_Intensity = cor(colocalized$Amyloid_Intensity_per_cell,
                       colocalized$Receptor_Intensity_per_cell,
                       use = "complete.obs"),
  N = nrow(colocalized)
)

plot_coloc_overall <- ggplot(colocalized,
       aes(x = Amyloid_Intensity_per_cell, y = Receptor_Intensity_per_cell, color = Treatment)) +
  geom_point(size = 2.5, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, aes(group = 1), color = "black") +
  # Add overall statistics
  geom_text(data = overall_stats,
            aes(x = -Inf, y = Inf, label = paste0("Overall r = ", round(Corr_Intensity, 3),
                                                     "\nN = ", N)),
            vjust = 1.1, hjust = -0.05, size = 4, color = "black", parse = FALSE, inherit.aes = FALSE) +
  xlab("Amyloid (Intensity per nucleus)") +
  ylab("ER-alpha (Intensity per nucleus)") +
  theme_classic(base_size = 12)

# Print plots
print(plot_coloc_intensity)
print(plot_coloc_area)
print(plot_coloc_overall)
print(plot_manders)

# -------- summary statistics --------
cat("\n=== Overall Colocalization Statistics ===\n")
overall_corr_intensity <- cor(colocalized$Amyloid_Intensity_per_cell,
                              colocalized$Receptor_Intensity_per_cell,
                              use = "complete.obs")
overall_corr_area <- cor(colocalized$Amyloid_per_cell,
                         colocalized$Receptor_per_cell,
                         use = "complete.obs")
cat("Pearson r (Intensity per cell):", round(overall_corr_intensity, 3), "\n")
cat("Pearson r (%Area per cell):", round(overall_corr_area, 3), "\n")
 

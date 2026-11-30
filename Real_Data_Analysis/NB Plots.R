############################################################
# PLOTTING-ONLY SCRIPT: DYNAMIC NEGATIVE BINOMIAL SAEM
# Uses existing CSV outputs. DOES NOT rerun SAEM.
# Displays plots in the RStudio Plots pane and saves PNGs.
############################################################

rm(list = ls())

# 1. Packages
required_packages <- c("ggplot2", "dplyr", "tidyr", "patchwork")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}
invisible(lapply(required_packages, library, character.only = TRUE))

# 2. Existing results folder (from your completed analysis)
OUTPUT_DIR <- file.path(path.expand("~"),
                        "Final_DATA_Dynamic_NB_SAEM_Results")

if (!dir.exists(OUTPUT_DIR)) {
  message("Default results folder not found: ", OUTPUT_DIR)
  message("Please select the Final_DATA_Dynamic_NB_SAEM_Results folder.")
  OUTPUT_DIR <- choose.dir(default = path.expand("~"),
                           caption = "Select Final_DATA_Dynamic_NB_SAEM_Results")
}
if (is.na(OUTPUT_DIR) || !dir.exists(OUTPUT_DIR)) {
  stop("Results folder was not selected. Set OUTPUT_DIR manually at the top.")
}

# 3. Read the four output files created by your completed NB-SAEM run
files_needed <- c(
  "NB_SAEM_Information_Criteria.csv",
  "NB_SAEM_Parameter_Estimates.csv",
  "NB_SAEM_Prediction_Accuracy.csv",
  "NB_SAEM_Predictions_All_Rates.csv"
)
missing_files <- files_needed[!file.exists(file.path(OUTPUT_DIR, files_needed))]
if (length(missing_files) > 0) {
  stop("These existing result files are missing from the selected folder:\n",
       paste(missing_files, collapse = "\n"))
}

IC_table <- read.csv(file.path(OUTPUT_DIR, files_needed[1]))
Parameter_table <- read.csv(file.path(OUTPUT_DIR, files_needed[2]))
Accuracy_table <- read.csv(file.path(OUTPUT_DIR, files_needed[3]))
Prediction_table <- read.csv(file.path(OUTPUT_DIR, files_needed[4]))

# 4. Validate essential columns
check_columns <- function(dat, cols, object_name) {
  absent <- setdiff(cols, names(dat))
  if (length(absent)) {
    stop(object_name, " is missing columns: ", paste(absent, collapse = ", "))
  }
}
check_columns(IC_table, c("Missing_Rate", "AIC", "BIC", "HQIC"), "IC_table")
check_columns(Parameter_table, c("Missing_Rate", "Parameter", "Estimate"),
              "Parameter_table")
check_columns(Accuracy_table, c("rate", "RMSE", "MAE", "ME"), "Accuracy_table")
check_columns(Prediction_table,
              c("Time", "Observed", "Observed_With_Missing", "Imputed",
                "Predicted_Mean", "Artificially_Missing", "Missing_Rate"),
              "Prediction_table")

# 5. Helpers
rate_levels <- sort(unique(c(IC_table$Missing_Rate,
                             Parameter_table$Missing_Rate,
                             Accuracy_table$rate,
                             Prediction_table$Missing_Rate)))
rate_labels <- paste0(round(rate_levels * 100), "%")

make_rate_factor <- function(x) {
  factor(paste0(round(x * 100), "%"), levels = rate_labels)
}
theme_paper <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    legend.position = "bottom",
    strip.text = element_text(face = "bold")
  )

PLOT_DIR <- file.path(OUTPUT_DIR, "NB_SAEM_Plots_RStudio")
if (!dir.exists(PLOT_DIR)) dir.create(PLOT_DIR, recursive = TRUE)

plot_counter <- 0L
show_save <- function(p, filename, width = 10, height = 6) {
  plot_counter <<- plot_counter + 1L
  print(p)  # Displays directly in RStudio Plots pane
  ggsave(filename = file.path(PLOT_DIR, filename), plot = p,
         width = width, height = height, dpi = 300, bg = "white")
}

# 6. Figure 1: Information criteria
ic_long <- IC_table |>
  mutate(Missing_Label = make_rate_factor(Missing_Rate)) |>
  pivot_longer(cols = c(AIC, BIC, HQIC),
               names_to = "Criterion", values_to = "Value")

fig1 <- ggplot(ic_long,
               aes(Missing_Label, Value, group = Criterion, colour = Criterion)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.8) +
  facet_wrap(~ Criterion, scales = "free_y") +
  labs(title = "Negative Binomial SAEM: Information Criteria",
       subtitle = "Missing completely at random (MCAR)",
       x = "Missingness rate", y = "Information criterion", colour = NULL) +
  theme_paper
show_save(fig1, "Figure_1_NB_Information_Criteria.png")

# 7. Figure 2: Parameter estimates across missingness rates
parameter_plot_data <- Parameter_table |>
  mutate(Missing_Label = make_rate_factor(Missing_Rate))
fig2 <- ggplot(parameter_plot_data,
               aes(Missing_Label, Estimate, group = Parameter, colour = Parameter)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.2) +
  facet_wrap(~ Parameter, scales = "free_y", ncol = 4) +
  labs(title = "Negative Binomial SAEM: Parameter Estimates",
       subtitle = "MCAR missingness",
       x = "Missingness rate", y = "Estimated value", colour = NULL) +
  theme_paper + theme(legend.position = "none")
show_save(fig2, "Figure_2_NB_Parameter_Estimates.png", 11, 7)

# 8. Figure 3: Observed versus predicted counts for EVERY missingness rate
# One combined faceted figure, with one panel for each rate (0%, 5%, 10%, 20%).
# The original response series is shown in every panel; the predicted conditional
# mean is overlaid, and SAEM imputations are marked only at missing positions.

pred_all_rates <- Prediction_table |>
  mutate(
    Missing_Label = make_rate_factor(Missing_Rate),
    Missing_Label = factor(Missing_Label, levels = rate_labels)
  ) |>
  arrange(Missing_Rate, Time)

pred_long <- pred_all_rates |>
  select(Time, Missing_Label, Observed, Predicted_Mean) |>
  pivot_longer(
    cols = c(Observed, Predicted_Mean),
    names_to = "Series",
    values_to = "Count"
  ) |>
  mutate(
    Series = recode(
      Series,
      Observed = "Observed",
      Predicted_Mean = "Predicted mean"
    )
  )

imputed_all_rates <- pred_all_rates |>
  filter(Artificially_Missing, is.finite(Imputed))

fig3 <- ggplot() +
  geom_line(
    data = filter(pred_long, Series == "Observed"),
    aes(Time, Count, colour = Series),
    linewidth = 0.55, na.rm = TRUE
  ) +
  geom_line(
    data = filter(pred_long, Series == "Predicted mean"),
    aes(Time, Count, colour = Series),
    linewidth = 0.7, na.rm = TRUE
  ) +
  geom_point(
    data = imputed_all_rates,
    aes(Time, Imputed, colour = "SAEM-imputed count"),
    shape = 17, size = 1.8, na.rm = TRUE
  ) +
  facet_wrap(~ Missing_Label, ncol = 1) +
  scale_colour_manual(values = c(
    "Observed" = "grey25",
    "Predicted mean" = "#0072B2",
    "SAEM-imputed count" = "#D55E00"
  )) +
  labs(
    title = "Negative Binomial SAEM: Observed versus Predicted Counts",
    subtitle = "All missingness rates; missing responses generated under MCAR",
    x = "Time", y = "Count", colour = NULL
  ) +
  theme_paper +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "bottom"
  )

show_save(fig3, "Figure_3_NB_Observed_vs_Predicted_All_Rates.png",
          11, max(7, 3.2 * length(rate_levels)))

# Also save and display a separate observed-versus-predicted plot for each rate.
for (r in rate_levels) {
  one_rate <- pred_all_rates |>
    filter(Missing_Rate == r)

  one_plot <- ggplot(one_rate, aes(Time)) +
    geom_line(aes(y = Observed, colour = "Observed"),
              linewidth = 0.55, na.rm = TRUE) +
    geom_line(aes(y = Predicted_Mean, colour = "Predicted mean"),
              linewidth = 0.7, na.rm = TRUE) +
    geom_point(
      data = filter(one_rate, Artificially_Missing, is.finite(Imputed)),
      aes(y = Imputed, colour = "SAEM-imputed count"),
      shape = 17, size = 2, na.rm = TRUE
    ) +
    scale_colour_manual(values = c(
      "Observed" = "grey25",
      "Predicted mean" = "#0072B2",
      "SAEM-imputed count" = "#D55E00"
    )) +
    labs(
      title = paste0("Observed versus Predicted Counts: ",
                     round(r * 100), "% Missing"),
      subtitle = "Negative Binomial SAEM; MCAR missingness",
      x = "Time", y = "Count", colour = NULL
    ) +
    theme_paper

  rate_file_label <- gsub("[^0-9]", "",
                          format(round(r * 100, 2), nsmall = 0))
  show_save(
    one_plot,
    paste0("Figure_3_NB_Observed_vs_Predicted_",
           rate_file_label, "pct.png"),
    11, 5.5
  )
}

# 9. Figure 4: Parameter traces, if trace data were saved separately
trace_file_candidates <- c(
  "NB_SAEM_Convergence_Trace.csv",
  "NB_SAEM_Trace.csv",
  "NB_SAEM_Parameter_Trace.csv"
)
trace_file <- trace_file_candidates[file.exists(
  file.path(OUTPUT_DIR, trace_file_candidates)
)][1]

if (length(trace_file) == 1 && !is.na(trace_file)) {
  trace_data <- read.csv(file.path(OUTPUT_DIR, trace_file))
  if ("iteration" %in% names(trace_data)) {
    parameter_cols <- intersect(c(paste0("beta", 0:6), "phi", "kappa", "size"),
                                 names(trace_data))
    if (length(parameter_cols) > 0) {
      trace_long <- trace_data |>
        pivot_longer(cols = all_of(parameter_cols),
                     names_to = "Parameter", values_to = "Estimate")
      fig4 <- ggplot(trace_long, aes(iteration, Estimate)) +
        geom_line(colour = "#0072B2", linewidth = 0.55) +
        facet_wrap(~ Parameter, scales = "free_y", ncol = 4) +
        labs(title = "Negative Binomial SAEM Parameter Traces",
             x = "SAEM iteration", y = "Parameter estimate") +
        theme_paper
      show_save(fig4, "Figure_4_NB_SAEM_Convergence_Traces.png", 11, 7)
    } else {
      message("No recognised parameter columns in the separate trace file; ",
              "skipping parameter-trace figure.")
    }
  } else {
    message("Trace file found but has no 'iteration' column; skipping trace figure.")
  }
} else {
  message("No separate SAEM trace CSV found. The iteration log alone is not ",
          "enough to reconstruct full parameter traces; skipping Figure 4.")
}

# 10. Figure 5: Prediction accuracy
acc_long <- Accuracy_table |>
  mutate(Missing_Label = make_rate_factor(rate)) |>
  pivot_longer(cols = c(RMSE, MAE, ME),
               names_to = "Metric", values_to = "Value")

fig5 <- ggplot(acc_long,
               aes(Missing_Label, Value, group = Metric, colour = Metric)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.7) +
  facet_wrap(~ Metric, scales = "free_y") +
  labs(title = "Negative Binomial SAEM: One-Step Prediction Accuracy",
       subtitle = "MCAR missingness",
       x = "Missingness rate", y = "Prediction error", colour = NULL) +
  theme_paper
show_save(fig5, "Figure_5_NB_Prediction_Accuracy.png", 11, 5)

# 11. Figure 6: Pearson residual diagnostics at 0% missingness
base_rate <- min(Prediction_table$Missing_Rate, na.rm = TRUE)
pred_base <- Prediction_table |>
  filter(Missing_Rate == base_rate) |>
  arrange(Time)

# Reconstruct Pearson residuals from the one-step fitted mean and NB variance.
# This uses the estimated kappa from the 0%-missing parameter table.
kappa_row <- Parameter_table |>
  filter(Missing_Rate == base_rate,
         Parameter %in% c("kappa", "size")) |>
  slice(1)

if (nrow(kappa_row) == 1 && is.finite(kappa_row$Estimate) &&
    kappa_row$Estimate > 0) {
  kappa_hat <- kappa_row$Estimate
  residual_data <- pred_base |>
    mutate(
      NB_Variance = pmax(Predicted_Mean +
                           Predicted_Mean^2 / kappa_hat, 1e-10),
      Pearson_Residual = (Observed - Predicted_Mean) / sqrt(NB_Variance)
    ) |>
    filter(is.finite(Pearson_Residual), is.finite(Predicted_Mean))

  g6a <- ggplot(residual_data, aes(Pearson_Residual)) +
    geom_histogram(aes(y = after_stat(density)), bins = 25,
                   fill = "#0072B2", colour = "white") +
    labs(title = "Pearson Residual Distribution", x = "Pearson residual",
         y = "Density") + theme_paper

  g6b <- ggplot(residual_data, aes(sample = Pearson_Residual)) +
    stat_qq() + stat_qq_line(colour = "#D55E00") +
    labs(title = "Normal Q-Q Plot", x = "Theoretical quantiles",
         y = "Sample quantiles") + theme_paper

  g6c <- ggplot(residual_data, aes(Predicted_Mean, Pearson_Residual)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_smooth(method = "loess", se = FALSE, colour = "#D55E00") +
    labs(title = "Pearson Residuals versus Fitted",
         x = "Predicted conditional mean", y = "Pearson residual") +
    theme_paper

  g6d <- ggplot(residual_data, aes(Time, Pearson_Residual)) +
    geom_line(colour = "#0072B2") +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(title = "Pearson Residuals over Time",
         x = "Time", y = "Pearson residual") + theme_paper

  show_save(g6a, "Figure_6a_NB_Pearson_Residual_Histogram.png", 7, 5)
  show_save(g6b, "Figure_6b_NB_Pearson_Residual_QQ.png", 7, 5)
  show_save(g6c, "Figure_6c_NB_Pearson_Residuals_Fitted.png", 7, 5)
  show_save(g6d, "Figure_6d_NB_Pearson_Residuals_Time.png", 7, 5)
} else {
  message("Could not identify a positive kappa estimate for the 0%-missing fit; ",
          "skipping Pearson residual panels.")
}

# 12. Figure 7: Missingness pattern by rate
missing_pattern <- Prediction_table |>
  mutate(Missing_Label = make_rate_factor(Missing_Rate),
         Status = ifelse(Artificially_Missing, "Missing", "Observed")) |>
  distinct(Missing_Rate, Missing_Label, Time, Status)

fig7 <- ggplot(missing_pattern, aes(Time, Missing_Label, fill = Status)) +
  geom_tile(height = 0.75) +
  scale_fill_manual(values = c("Observed" = "grey85", "Missing" = "#D55E00")) +
  labs(title = "Response Observation Pattern",
       subtitle = "Artificial missingness introduced under MCAR",
       x = "Time", y = "Missingness rate", fill = NULL) +
  theme_paper
show_save(fig7, "Figure_7_NB_Missingness_Pattern.png", 11, 4)

# 13. Figure 8: Imputed values versus original values at missing positions
imputed_data <- Prediction_table |>
  filter(Artificially_Missing, is.finite(Imputed)) |>
  mutate(Missing_Label = make_rate_factor(Missing_Rate))

if (nrow(imputed_data) > 0) {
  fig8 <- ggplot(imputed_data, aes(Observed, Imputed)) +
    geom_point(alpha = 0.65) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "#D55E00") +
    facet_wrap(~ Missing_Label) +
    labs(title = "SAEM Imputed Counts versus Original Counts",
         subtitle = "Only artificially missing response positions",
         x = "Original count (held out for evaluation)",
         y = "SAEM-imputed count") +
    theme_paper
  show_save(fig8, "Figure_8_NB_Imputed_vs_Original.png", 10, 6)
} else {
  message("No finite imputed values were found; skipping imputation comparison.")
}

cat("\nPLOTTING COMPLETED. SAEM WAS NOT RERUN.\n")
cat("Plots displayed in RStudio and saved in:\n", PLOT_DIR, "\n")
cat("Number of plots displayed: ", plot_counter, "\n")
cat("Observed-versus-predicted plots were created for every available missingness rate.\n")

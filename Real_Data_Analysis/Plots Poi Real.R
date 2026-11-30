###############################################################################
# PLOTTING-ONLY SCRIPT: REUSE EXISTING SAEM FITS
# Missingness mechanism used in the experiment: MCAR (random deletion).
# This script DOES NOT rerun SAEM.
# It regenerates and displays ALL plot groups (Figures 1-10, including
# residual panels 5a-5d and separate fitted-series plots for all four rates).
# It loads the four .rds fit objects from the previous successful run and
# creates the all-missing-rate comparison plots.
###############################################################################

rm(list = ls())
graphics.off()

# ------------------------------ USER SETTINGS -------------------------------
DATA_FILE <- "Final DATA.csv"
OUTPUT_DIR <- "Final_DATA_Dynamic_Poisson_SAEM_Results"
RDS_FILES <- c(
  "SAEM_fit_missing_0pct.rds",
  "SAEM_fit_missing_5pct.rds",
  "SAEM_fit_missing_10pct.rds",
  "SAEM_fit_missing_20pct.rds"
)
RATE_LABELS <- c("0%", "5%", "10%", "20%")
EPS <- 1e-10

# ------------------------------- PACKAGES ------------------------------------
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages(library(ggplot2))

if (!dir.exists(OUTPUT_DIR)) {
  stop("Cannot find output folder: ", OUTPUT_DIR)
}
missing_files <- file.path(OUTPUT_DIR, RDS_FILES)
if (!all(file.exists(missing_files))) {
  stop(
    "One or more saved SAEM .rds files are missing. Expected all four files:\n",
    paste(missing_files[!file.exists(missing_files)], collapse = "\n"),
    "\nDo not rerun blindly; check the output folder first."
  )
}
if (!file.exists(DATA_FILE)) {
  stop("Cannot find ", DATA_FILE,
       ". Set DATA_FILE to the full path of your original CSV.")
}

# ----------------------------- LOAD SAVED FITS -------------------------------
fits <- lapply(missing_files, readRDS)
names(fits) <- RATE_LABELS

# Check that the saved objects contain the fields needed for plotting.
needed <- c("rate", "y_obs", "missing", "y_latent", "theta",
            "trace", "pred", "accuracy")
for (i in seq_along(fits)) {
  absent <- setdiff(needed, names(fits[[i]]))
  if (length(absent)) {
    stop("Saved fit ", RDS_FILES[i], " is missing fields: ",
         paste(absent, collapse = ", "))
  }
}

dat <- read.csv(DATA_FILE, check.names = FALSE)
if (ncol(dat) < 7) stop("CSV must contain Y and six covariates.")
Y_original <- as.numeric(dat[[1]])
n <- length(Y_original)
if (any(!is.finite(Y_original))) stop("Response column contains non-finite values.")

# Confirm saved fits correspond to this dataset length.
if (any(vapply(fits, function(f) length(f$pred) != n, logical(1)))) {
  stop("The saved fits and current CSV have different sample sizes.")
}

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
save_plot <- function(plot, filename, width = 10, height = 6) {
  ggsave(file.path(OUTPUT_DIR, filename), plot = plot,
         width = width, height = height, units = "in",
         dpi = 300, bg = "white")
}

# ----------------------------- REBUILD TABLES -------------------------------
ic_table <- do.call(rbind, lapply(fits, function(f) {
  data.frame(Missing_Rate = f$rate, Observed_LogLik = f$logLik,
             AIC = f$AIC, BIC = f$BIC, HQIC = f$HQIC,
             Tail_Probability_at_M = f$tail_at_M)
}))

parameter_table <- do.call(rbind, lapply(fits, function(f) {
  data.frame(Missing_Rate = f$rate,
             Parameter = names(f$theta),
             Estimate = as.numeric(f$theta))
}))
parameter_table$Missing_Rate <- factor(
  paste0(100 * parameter_table$Missing_Rate, "%"),
  levels = RATE_LABELS
)

accuracy_table <- do.call(rbind, lapply(fits, function(f) f$accuracy))

prediction_table <- do.call(rbind, lapply(fits, function(f) {
  data.frame(
    Time = seq_len(n), Observed = Y_original,
    Observed_With_Missing = f$y_obs,
    Imputed = ifelse(f$missing, f$y_latent, NA_real_),
    Predicted_Mean = f$pred,
    Artificially_Missing = f$missing,
    Missing_Rate = paste0(100 * f$rate, "%")
  )
}))
prediction_table$Missing_Rate <- factor(
  prediction_table$Missing_Rate, levels = RATE_LABELS
)

write.csv(ic_table, file.path(OUTPUT_DIR, "SAEM_Information_Criteria.csv"),
          row.names = FALSE)
write.csv(parameter_table, file.path(OUTPUT_DIR, "SAEM_Parameter_Estimates.csv"),
          row.names = FALSE)
write.csv(accuracy_table, file.path(OUTPUT_DIR, "SAEM_Prediction_Accuracy.csv"),
          row.names = FALSE)
write.csv(prediction_table, file.path(OUTPUT_DIR, "SAEM_Predictions_All_Rates.csv"),
          row.names = FALSE)

# ----------------------- FIGURES 1 TO 6: BASELINE PLOTS --------------------
# These figures are regenerated from the saved SAEM fits; SAEM is NOT rerun.

# Figure 1: information criteria.
ic_long <- reshape(
  ic_table[, c("Missing_Rate", "AIC", "BIC", "HQIC")],
  varying = c("AIC", "BIC", "HQIC"), v.names = "Value",
  timevar = "Criterion", times = c("AIC", "BIC", "HQIC"),
  direction = "long"
)
ic_long$Missing_Rate <- factor(
  paste0(100 * ic_long$Missing_Rate, "%"), levels = RATE_LABELS
)
fig1 <- ggplot(ic_long, aes(Missing_Rate, Value, group = Criterion,
                            colour = Criterion)) +
  geom_line(linewidth = 0.8, na.rm = TRUE) +
  geom_point(size = 2.8, na.rm = TRUE) +
  facet_wrap(~Criterion, scales = "free_y", nrow = 1) +
  labs(title = "Observed-data information criteria across missingness rates",
       subtitle = "Missingness mechanism: MCAR (random deletion)",
       x = "Missingness rate", y = "Criterion value") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(fig1, "Figure_1_Information_Criteria.png")
print(fig1)

# Figure 2: parameter estimates.
parameter_table$Missing_Rate <- factor(
  paste0(100 * parameter_table$Missing_Rate, "%"), levels = RATE_LABELS
)
fig2 <- ggplot(parameter_table, aes(Missing_Rate, Estimate,
                                    group = Parameter, colour = Parameter)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.4) +
  facet_wrap(~Parameter, scales = "free_y", ncol = 4) +
  labs(title = "SAEM parameter estimates under different missingness rates",
       subtitle = "Missingness mechanism: MCAR (random deletion)",
       x = "Missingness rate", y = "Estimate") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(fig2, "Figure_2_Parameter_Estimates.png", 11, 7)
print(fig2)

# Figure 3: observed, predicted and imputed counts at 20% missingness.
plot_fit <- fits[[which.max(vapply(fits, function(f) f$rate, numeric(1)))]]
plot3_data <- data.frame(
  Time = seq_len(n), Observed = Y_original, Predicted = plot_fit$pred,
  Imputed = ifelse(plot_fit$missing, plot_fit$y_latent, NA_real_),
  Missing = plot_fit$missing
)
fig3 <- ggplot(plot3_data, aes(Time)) +
  geom_line(aes(y = Observed, colour = "Observed"), linewidth = 0.55) +
  geom_line(aes(y = Predicted, colour = "One-step predicted mean"),
            linewidth = 0.65, na.rm = TRUE) +
  geom_point(data = subset(plot3_data, Missing),
             aes(y = Imputed, colour = "SAEM imputed count"),
             size = 2.2, shape = 17) +
  scale_colour_manual(values = c(
    "Observed" = "grey25", "One-step predicted mean" = "#0072B2",
    "SAEM imputed count" = "#D55E00"
  )) +
  labs(title = paste0("Observed, predicted, and imputed counts (",
                      100 * plot_fit$rate, "% missingness)"),
       subtitle = "Missingness mechanism: MCAR (random deletion)",
       x = "Time", y = "Count", colour = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
save_plot(fig3, "Figure_3_Observed_Predicted_Imputed.png", 11, 6)
print(fig3)

# Figure 4: convergence traces at 20% missingness.
trace_df <- do.call(rbind, lapply(seq_along(fits), function(i) {
  z <- fits[[i]]$trace
  z$Missing_Rate <- RATE_LABELS[i]
  z
}))
trace_long <- reshape(
  trace_df, varying = c("beta0", paste0("beta", 1:6), "phi"),
  v.names = "Estimate", timevar = "Parameter",
  times = c("beta0", paste0("beta", 1:6), "phi"), direction = "long"
)
trace_long <- subset(trace_long, Missing_Rate == "20%")
fig4 <- ggplot(trace_long, aes(iteration, Estimate)) +
  geom_line(colour = "#0072B2", linewidth = 0.45) +
  geom_vline(xintercept = 300, linetype = "dashed", colour = "#D55E00") +
  facet_wrap(~Parameter, scales = "free_y", ncol = 4) +
  labs(title = "SAEM convergence traces (20% missingness)",
       subtitle = "MCAR; dashed line marks the initial burn-in boundary",
       x = "SAEM iteration", y = "Parameter value") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
save_plot(fig4, "Figure_4_SAEM_Convergence_Traces.png", 11, 7)
print(fig4)

# Figure 5: four residual diagnostic panels for the 0% reference fit.
base_fit <- fits[[1]]
resid <- (Y_original[-1] - base_fit$pred[-1]) /
  sqrt(pmax(base_fit$pred[-1], EPS))
resid_df <- data.frame(Time = 2:n, Fitted = base_fit$pred[-1],
                       Residual = resid)

g_hist <- ggplot(resid_df, aes(Residual)) +
  geom_histogram(aes(y = after_stat(density)), bins = 25,
                 fill = "#0072B2", colour = "white") +
  stat_function(fun = dnorm, args = list(
    mean = mean(resid, na.rm = TRUE), sd = sd(resid, na.rm = TRUE)
  ), colour = "#D55E00", linewidth = 0.8) +
  labs(title = "Pearson residual distribution (0% missingness)",
       x = "Pearson residual", y = "Density") +
  theme_minimal(base_size = 11)
save_plot(g_hist, "Figure_5a_Residual_Histogram.png", 7, 5)
print(g_hist)

g_qq <- ggplot(resid_df, aes(sample = Residual)) +
  stat_qq(size = 1.5) + stat_qq_line(colour = "#D55E00") +
  labs(title = "Residual Q-Q plot (0% missingness)",
       x = "Theoretical quantiles", y = "Sample quantiles") +
  theme_minimal(base_size = 11)
save_plot(g_qq, "Figure_5b_Residual_QQ.png", 7, 5)
print(g_qq)

g_rvf <- ggplot(resid_df, aes(Fitted, Residual)) +
  geom_point(alpha = 0.7, colour = "#0072B2") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_smooth(method = "loess", se = FALSE, colour = "#D55E00") +
  labs(title = "Residuals versus fitted (0% missingness)",
       x = "Fitted mean", y = "Pearson residual") +
  theme_minimal(base_size = 11)
save_plot(g_rvf, "Figure_5c_Residuals_vs_Fitted.png", 7, 5)
print(g_rvf)

g_rvt <- ggplot(resid_df, aes(Time, Residual)) +
  geom_line(colour = "#0072B2", linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Residuals over time (0% missingness)",
       x = "Time", y = "Pearson residual") +
  theme_minimal(base_size = 11)
save_plot(g_rvt, "Figure_5d_Residuals_over_Time.png", 7, 5)
print(g_rvt)

# Figure 6: prediction accuracy across missingness rates.
accuracy_table$Missing_Rate <- factor(
  paste0(100 * accuracy_table$rate, "%"), levels = RATE_LABELS
)
acc_long <- reshape(
  accuracy_table[, c("Missing_Rate", "RMSE", "MAE", "ME")],
  varying = c("RMSE", "MAE", "ME"), v.names = "Value",
  timevar = "Metric", times = c("RMSE", "MAE", "ME"), direction = "long"
)
fig6 <- ggplot(acc_long, aes(Missing_Rate, Value, group = Metric,
                             colour = Metric)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.8) +
  facet_wrap(~Metric, scales = "free_y", nrow = 1) +
  labs(title = "One-step prediction accuracy under missing responses",
       subtitle = "MCAR; positive-rate metrics use artificially hidden observations",
       x = "Missingness rate", y = "Error") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(fig6, "Figure_6_Prediction_Accuracy.png", 11, 5)
print(fig6)

# ------------------- FIGURE 7: FITTED SERIES, ALL RATES ----------------------
fig7 <- ggplot(prediction_table, aes(Time)) +
  geom_line(aes(y = Observed, colour = "Original observed series"),
            linewidth = 0.45, alpha = 0.75) +
  geom_line(aes(y = Predicted_Mean, colour = "One-step predicted mean"),
            linewidth = 0.55, na.rm = TRUE) +
  geom_point(data = subset(prediction_table, Artificially_Missing),
             aes(y = Imputed, colour = "SAEM imputed count"),
             size = 1.4, shape = 17) +
  facet_wrap(~Missing_Rate, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c(
    "Original observed series" = "grey25",
    "One-step predicted mean" = "#0072B2",
    "SAEM imputed count" = "#D55E00"
  )) +
  labs(title = "Dynamic Poisson fit under every missingness rate",
       subtitle = "Missingness mechanism: MCAR (random deletion); estimation: SAEM with Gibbs sampling",
       x = "Time", y = "Count", colour = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
save_plot(fig7, "Figure_7_Fitted_Series_All_Missing_Rates.png", 12, 8)
print(fig7)

# Separate fitted-series plot for each rate.
for (i in seq_along(fits)) {
  f <- fits[[i]]
  dd <- data.frame(
    Time = seq_len(n), Observed = Y_original,
    Predicted = f$pred,
    Imputed = ifelse(f$missing, f$y_latent, NA_real_),
    Missing = f$missing
  )
  gi <- ggplot(dd, aes(Time)) +
    geom_line(aes(y = Observed, colour = "Original observed series"),
              linewidth = 0.5, alpha = 0.8) +
    geom_line(aes(y = Predicted, colour = "One-step predicted mean"),
              linewidth = 0.6, na.rm = TRUE) +
    geom_point(data = subset(dd, Missing),
               aes(y = Imputed, colour = "SAEM imputed count"),
               size = 2, shape = 17) +
    scale_colour_manual(values = c(
      "Original observed series" = "grey25",
      "One-step predicted mean" = "#0072B2",
      "SAEM imputed count" = "#D55E00"
    )) +
    labs(title = paste0("SAEM fit: ", 100 * f$rate, "% missing responses"),
         subtitle = "Missingness mechanism: MCAR (random deletion)",
         x = "Time", y = "Count", colour = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  save_plot(gi, paste0("Fitted_Series_", round(100 * f$rate), "pct_Missing.png"),
            10, 5.5)
  print(gi)
}

# ---------------- FIGURE 8: CONVERGENCE, ALL RATES --------------------------
trace_all <- do.call(rbind, lapply(seq_along(fits), function(i) {
  z <- fits[[i]]$trace
  z$Missing_Rate <- RATE_LABELS[i]
  z
}))
trace_long <- reshape(
  trace_all,
  varying = c("beta0", paste0("beta", 1:6), "phi"),
  v.names = "Estimate", timevar = "Parameter",
  times = c("beta0", paste0("beta", 1:6), "phi"),
  direction = "long"
)
trace_long$Missing_Rate <- factor(trace_long$Missing_Rate, levels = RATE_LABELS)

burn_in <- 300
fig8 <- ggplot(trace_long, aes(iteration, Estimate)) +
  geom_line(colour = "#0072B2", linewidth = 0.28, alpha = 0.85) +
  geom_vline(xintercept = burn_in, linetype = "dashed",
             colour = "#D55E00", linewidth = 0.35) +
  facet_grid(Parameter ~ Missing_Rate, scales = "free_y") +
  labs(title = "SAEM convergence traces: comparison across missingness rates",
       subtitle = "MCAR missingness; dashed line marks the initial burn-in boundary",
       x = "SAEM iteration", y = "Parameter estimate") +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(size = 8))
save_plot(fig8, "Figure_8_Convergence_All_Missing_Rates.png", 14, 12)
print(fig8)

# ---------------- FIGURE 9: RESIDUAL COMPARISONS ----------------------------
# These residuals use the original values at artificially hidden times because
# this is a controlled masking experiment. This is not possible for truly
# unknown outcomes in a real missing-data application.
resid_all <- do.call(rbind, lapply(seq_along(fits), function(i) {
  f <- fits[[i]]
  mu <- f$pred[-1]
  yy <- Y_original[-1]
  data.frame(
    Time = 2:n, Missing_Rate = RATE_LABELS[i], Fitted = mu,
    Pearson_Residual = (yy - mu) / sqrt(pmax(mu, EPS))
  )
}))
resid_all$Missing_Rate <- factor(resid_all$Missing_Rate, levels = RATE_LABELS)

fig9a <- ggplot(resid_all, aes(Fitted, Pearson_Residual)) +
  geom_point(alpha = 0.45, size = 0.8, colour = "#0072B2") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#D55E00") +
  geom_smooth(method = "loess", se = FALSE, colour = "black",
              linewidth = 0.45) +
  facet_wrap(~Missing_Rate, ncol = 2, scales = "free") +
  labs(title = "Residuals versus fitted values across missingness rates",
       subtitle = "MCAR missingness; residuals evaluated using the original counts",
       x = "One-step predicted mean", y = "Pearson residual") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))
save_plot(fig9a, "Figure_9a_Residuals_vs_Fitted_All_Rates.png", 11, 8)
print(fig9a)

fig9b <- ggplot(resid_all, aes(sample = Pearson_Residual)) +
  stat_qq(size = 0.7, alpha = 0.65, colour = "#0072B2") +
  stat_qq_line(colour = "#D55E00", linewidth = 0.45) +
  facet_wrap(~Missing_Rate, ncol = 2, scales = "free") +
  labs(title = "Residual Q-Q comparison across missingness rates",
       subtitle = "MCAR missingness; residuals evaluated using the original counts",
       x = "Theoretical quantiles", y = "Sample quantiles") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))
save_plot(fig9b, "Figure_9b_Residual_QQ_All_Rates.png", 11, 8)
print(fig9b)

# ---------------- FIGURE 10: PARAMETER STABILITY ----------------------------
fig10 <- ggplot(parameter_table,
                aes(Missing_Rate, Estimate, group = Parameter,
                    colour = Parameter)) +
  geom_line(linewidth = 0.65) + geom_point(size = 2.2) +
  facet_wrap(~Parameter, scales = "free_y", ncol = 4) +
  labs(title = "Parameter stability as missingness increases",
       subtitle = "Missingness mechanism: MCAR (random deletion)",
       x = "Artificial missingness rate", y = "SAEM estimate") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(fig10, "Figure_10_Parameter_Stability_Comparison.png", 11, 7)
print(fig10)

cat("\nPLOTTING FINISHED. SAEM WAS NOT RE-RUN.\n")
cat("New all-rate comparison plots saved in: ", normalizePath(OUTPUT_DIR), "\n")
cat("Created Figure 7, Figure 8, Figure 9a, Figure 9b, Figure 10,\n")
cat("plus one fitted-series plot for each missingness rate.\n")

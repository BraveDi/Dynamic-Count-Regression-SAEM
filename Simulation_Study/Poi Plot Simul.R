############################################################
# PUBLICATION-READY PLOTS FOR DYNAMIC POISSON SAEM
# ADJUSTED VERSION: missingness legend moved closer to panels
# No DM test. Includes model-selection criteria and
# observed-versus-predicted diagnostics when source data exist.
#
# INPUT 1 (required):
#   Poisson_SAEM_FULL_Raw_B100.csv
#
# INPUT 2 (optional; needed for AIC/BIC comparison):
#   Model_Selection_Criteria.csv
#   Columns: Model, AIC, BIC
#   Add genuine values calculated from comparable likelihoods.
#
# INPUT 3 (optional; needed for observed-vs-predicted plots):
#   Observed_Predicted.csv
#   Columns: Observed, Predicted
#   Optional: Time
#
# IMPORTANT:
# The existing B100 raw simulation file does not contain logLik,
# AIC, BIC, observed counts, or fitted counts. This script will
# NOT invent these values. It creates templates if needed.
############################################################

# -------------------- 1. READ SIMULATION RESULTS --------------------
RAW_FILE <- "Poisson_SAEM_FULL_Raw_B100.csv"
OUT_DIR <- "Poisson_SAEM_Paper_Figures"
CRITERIA_FILE <- "Model_Selection_Criteria.csv"
PRED_FILE <- "Observed_Predicted.csv"

if (!file.exists(RAW_FILE)) {
  message("Select Poisson_SAEM_FULL_Raw_B100.csv")
  RAW_FILE <- file.choose()
}
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

raw <- read.csv(RAW_FILE, stringsAsFactors = FALSE)

required <- c("Setting", "N", "Missing_Rate", "Phi_True",
              "beta0", "beta1", "beta2", "phi",
              "SAEM_Converged", "Iterations",
              "Optimizer_All_Success", "Gibbs_Boundary_Hits",
              "Complete_beta0", "Complete_beta1",
              "Complete_beta2", "Complete_phi")
missing_cols <- setdiff(required, names(raw))
if (length(missing_cols)) {
  stop("The raw results file is missing: ",
       paste(missing_cols, collapse = ", "))
}

to_logical <- function(x) {
  if (is.logical(x)) return(x)
  z <- tolower(trimws(as.character(x)))
  ifelse(z %in% c("true", "t", "1"), TRUE,
         ifelse(z %in% c("false", "f", "0"), FALSE, NA))
}
raw$SAEM_Converged <- to_logical(raw$SAEM_Converged)
raw$Optimizer_All_Success <- to_logical(raw$Optimizer_All_Success)

numeric_cols <- c("N", "Missing_Rate", "Phi_True", "Iterations",
                  "Gibbs_Boundary_Hits", "beta0", "beta1", "beta2", "phi",
                  "Complete_beta0", "Complete_beta1",
                  "Complete_beta2", "Complete_phi")
for (v in numeric_cols) raw[[v]] <- as.numeric(raw[[v]])

parameters <- c("beta0", "beta1", "beta2", "phi")
truth_beta <- list(
  Setting_1 = c(beta0 = 0.5, beta1 = 0.2, beta2 = 0.1),
  Setting_2 = c(beta0 = 1.0, beta1 = 0.3, beta2 = -0.2),
  Setting_3 = c(beta0 = 1.5, beta1 = 0.5, beta2 = 0.4),
  Setting_4 = c(beta0 = 2.0, beta1 = 0.7, beta2 = -0.3)
)
complete_col <- c(beta0 = "Complete_beta0", beta1 = "Complete_beta1",
                  beta2 = "Complete_beta2", phi = "Complete_phi")

get_truth <- function(setting, p, phi_value) {
  if (p == "phi") return(as.numeric(phi_value))
  unname(truth_beta[[as.character(setting)]][p])
}

# -------------------- 2. CALCULATE SIMULATION PERFORMANCE --------------------
scenarios <- unique(raw[c("Setting", "N", "Missing_Rate", "Phi_True")])
rows <- list()
ii <- 1L

for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios[i, ]
  d <- raw[raw$Setting == sc$Setting & raw$N == sc$N &
           raw$Missing_Rate == sc$Missing_Rate &
           raw$Phi_True == sc$Phi_True, , drop = FALSE]

  for (p in parameters) {
    truth <- get_truth(sc$Setting, p, sc$Phi_True)
    estimates <- d[[p]]
    estimates <- estimates[is.finite(estimates)]
    if (!length(estimates) || !is.finite(truth)) next

    oracle <- d[[complete_col[p]]]
    oracle <- oracle[is.finite(oracle)]

    rows[[ii]] <- data.frame(
      Setting = sc$Setting, N = sc$N,
      Missing_Rate = sc$Missing_Rate, Phi_True = sc$Phi_True,
      Parameter = p,
      Valid_Replications = length(estimates),
      Bias = mean(estimates - truth),
      Absolute_Bias = abs(mean(estimates - truth)),
      RMSE = sqrt(mean((estimates - truth)^2)),
      Complete_Data_MLE_RMSE = if (length(oracle))
        sqrt(mean((oracle - truth)^2)) else NA_real_,
      Convergence_Rate = mean(d$SAEM_Converged, na.rm = TRUE),
      Mean_Iterations = mean(d$Iterations, na.rm = TRUE),
      Optimizer_Success_Rate = mean(d$Optimizer_All_Success, na.rm = TRUE),
      Gibbs_Boundary_Hit_Rate = mean(d$Gibbs_Boundary_Hits > 0, na.rm = TRUE)
    )
    ii <- ii + 1L
  }
}
scenario_results <- do.call(rbind, rows)
write.csv(scenario_results,
          file.path(OUT_DIR, "Scenario_Level_Performance.csv"),
          row.names = FALSE)

# Average across parameter settings and true phi values with equal
# scenario weights. This is explicitly a descriptive average.
average_metric <- function(variable) {
  spl <- split(
    scenario_results,
    interaction(scenario_results$Parameter, scenario_results$N,
                scenario_results$Missing_Rate, drop = TRUE, lex.order = TRUE)
  )
  do.call(rbind, lapply(spl, function(z) {
    vals <- z[[variable]]
    data.frame(
      Parameter = z$Parameter[1],
      N = z$N[1],
      Missing_Rate = z$Missing_Rate[1],
      Value = if (all(!is.finite(vals))) NA_real_
              else mean(vals[is.finite(vals)]),
      Scenarios_Averaged = sum(is.finite(vals))
    )
  }))
}
rmse_dat <- average_metric("RMSE")
bias_dat <- average_metric("Absolute_Bias")
conv_dat <- average_metric("Convergence_Rate")
iter_dat <- average_metric("Mean_Iterations")

write.csv(rmse_dat, file.path(OUT_DIR, "Average_RMSE.csv"), row.names = FALSE)
write.csv(bias_dat, file.path(OUT_DIR, "Average_Absolute_Bias.csv"), row.names = FALSE)

# -------------------- 3. CLEAR VISUAL IDENTIFIERS --------------------
miss_levels <- sort(unique(rmse_dat$Missing_Rate))
palette_all <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
shape_all <- c(16, 17, 15, 18)
lty_all <- c(1, 2, 3, 4)
if (length(miss_levels) > length(palette_all)) {
  stop("More than four missingness groups; extend the colour/shape palettes.")
}
cols <- palette_all[seq_along(miss_levels)]
shapes <- shape_all[seq_along(miss_levels)]
ltys <- lty_all[seq_along(miss_levels)]
miss_labels <- paste0(format(100 * miss_levels, trim = TRUE), "% missing")

# Common plotting function: legend is placed in a dedicated bottom margin
# and explicitly maps colour, line type and point shape to missingness.
plot_four_panels <- function(dat, ylab, figure_title, file_name) {
  draw <- function() {
    old <- par(no.readonly = TRUE)
    on.exit({
      par(old)
      layout(1)
    }, add = TRUE)

    # A separate fifth layout row is reserved for the legend.
    # This prevents it from overlapping the x-axis title of the
    # bottom-right panel.
    layout(matrix(c(1, 2,
                    3, 4,
                    5, 5), nrow = 3, byrow = TRUE),
           heights = c(1, 1, 0.15))

    par(oma = c(0.2, 0.2, 2.2, 0.2),
        mar = c(4.0, 4.2, 2.5, 0.8),
        las = 1, mgp = c(2.25, 0.72, 0),
        tcl = -0.22, bty = "l", cex.axis = 0.88)

    for (p in parameters) {
      z <- dat[dat$Parameter == p & is.finite(dat$Value), , drop = FALSE]
      if (!nrow(z)) {
        plot.new()
        title(main = paste(p, "- no valid values"))
        next
      }

      ns <- sort(unique(z$N))
      yr <- range(z$Value, finite = TRUE)
      if (diff(yr) == 0) {
        pad <- max(0.05, abs(yr[1]) * 0.08)
        yr <- yr + c(-pad, pad)
      } else {
        yr <- yr + c(-1, 1) * diff(yr) * 0.08
      }

      plot(NA, xlim = range(ns), ylim = yr, log = "x",
           xlab = "Sample size, n", ylab = ylab,
           main = p, xaxt = "n", cex.main = 1.12)
      axis(1, at = ns, labels = ns)

      for (j in seq_along(miss_levels)) {
        zz <- z[z$Missing_Rate == miss_levels[j], , drop = FALSE]
        zz <- zz[order(zz$N), ]
        if (nrow(zz)) {
          lines(zz$N, zz$Value, type = "o",
                col = cols[j], lty = ltys[j],
                lwd = 2.2, pch = shapes[j], cex = 0.95)
        }
      }
      grid(nx = NA, ny = NULL, lty = 3, col = "grey85")
      box()
    }

    # Dedicated legend strip: visually close to the panels, but
    # completely separate from the axis labels and titles.
    par(mar = c(0, 0, 0, 0))
    plot.new()
    legend("center",
           title = "Missing-response rate",
           legend = miss_labels,
           col = cols, lty = ltys, lwd = 2.2,
           pch = shapes, pt.cex = 1.0,
           horiz = TRUE, bty = "n", cex = 0.88,
           x.intersp = 0.8, y.intersp = 0.8)

    mtext(figure_title, outer = TRUE, side = 3, line = 0.65,
          cex = 1.12, font = 2)
  }

  # Display in RStudio's Plots pane.
  draw()

  # Save the same figure as a vector PDF.
  grDevices::pdf(file.path(OUT_DIR, file_name),
                 width = 10.5, height = 8.5,
                 family = "serif", pointsize = 11)
  draw()
  grDevices::dev.off()
}

# -------------------- 4. MAIN SIMULATION FIGURES --------------------
plot_four_panels(rmse_dat, "Root mean squared error (RMSE)",
                 "Figure 1. RMSE by sample size and missingness",
                 "Figure_1_RMSE.pdf")
plot_four_panels(bias_dat, "Absolute bias",
                 "Figure 2. Absolute bias by sample size and missingness",
                 "Figure_2_Absolute_Bias.pdf")
plot_four_panels(conv_dat, "Convergence rate",
                 "Figure 3. SAEM convergence rate",
                 "Figure_3_Convergence_Rate.pdf")
plot_four_panels(iter_dat, "Mean SAEM iterations",
                 "Figure 4. Computational effort",
                 "Figure_4_Mean_Iterations.pdf")

# -------------------- 5. AIC / BIC / LOG-LIKELIHOOD --------------------
# These criteria require a maximized likelihood for each fitted model.
# They are not present in the existing B100 raw results file.
if (file.exists(CRITERIA_FILE)) {
  crit <- read.csv(CRITERIA_FILE, stringsAsFactors = FALSE)
  need <- c("Model", "AIC", "BIC")
  miss <- setdiff(need, names(crit))
  if (length(miss)) {
    warning("Criteria file missing columns: ", paste(miss, collapse = ", "))
  } else {
    crit$AIC <- as.numeric(crit$AIC)
    crit$BIC <- as.numeric(crit$BIC)
    crit <- crit[is.finite(crit$AIC) & is.finite(crit$BIC), ]
    if (nrow(crit)) {
      old <- par(no.readonly = TRUE)
      par(mfrow = c(1, 2), mar = c(8, 4.5, 3, 1), las = 2, bty = "l")
      barplot(crit$AIC, names.arg = crit$Model, col = "#0072B2",
              ylab = "AIC", main = "Akaike Information Criterion")
      barplot(crit$BIC, names.arg = crit$Model, col = "#D55E00",
              ylab = "BIC", main = "Bayesian Information Criterion")
      par(old)
      pdf(file.path(OUT_DIR, "Figure_5_AIC_BIC.pdf"),
          width = 10, height = 6, family = "serif")
      par(mfrow = c(1, 2), mar = c(8, 4.5, 3, 1), las = 2, bty = "l")
      barplot(crit$AIC, names.arg = crit$Model, col = "#0072B2",
              ylab = "AIC", main = "Akaike Information Criterion")
      barplot(crit$BIC, names.arg = crit$Model, col = "#D55E00",
              ylab = "BIC", main = "Bayesian Information Criterion")
      dev.off()
      write.csv(crit, file.path(OUT_DIR, "AIC_BIC_Comparison.csv"),
                row.names = FALSE)
    }
  }
} else {
  template <- data.frame(
    Model = c("Poisson-SAEM", "Negative-Binomial-SAEM"),
    LogLik = NA_real_, Number_Parameters = NA_integer_,
    Sample_Size = NA_integer_, AIC = NA_real_, BIC = NA_real_
  )
  write.csv(template,
            file.path(OUT_DIR, "Model_Selection_Criteria_TEMPLATE.csv"),
            row.names = FALSE)
  message(
    "\nAIC/BIC not plotted: the current B100 raw file does not contain ",
    "maximized observed-data log-likelihoods.\n",
    "Template created: Model_Selection_Criteria_TEMPLATE.csv\n",
    "Populate it only with valid likelihood-based AIC/BIC values from ",
    "models fitted to the same observations."
  )
}

# -------------------- 6. OBSERVED VS PREDICTED DIAGNOSTICS --------------------
if (file.exists(PRED_FILE)) {
  pred <- read.csv(PRED_FILE, stringsAsFactors = FALSE)
  need <- c("Observed", "Predicted")
  miss <- setdiff(need, names(pred))
  if (length(miss)) {
    warning("Prediction file missing columns: ", paste(miss, collapse = ", "))
  } else {
    pred$Observed <- as.numeric(pred$Observed)
    pred$Predicted <- as.numeric(pred$Predicted)
    pred <- pred[is.finite(pred$Observed) & is.finite(pred$Predicted), ]
    if (!nrow(pred)) stop("No valid observed/predicted pairs in ", PRED_FILE)

    # Figure 6A: observed versus predicted scatter with identity line.
    draw_scatter <- function() {
      plot(pred$Predicted, pred$Observed,
           pch = 16, col = grDevices::adjustcolor("#0072B2", alpha.f = 0.65),
           xlab = "Predicted counts", ylab = "Observed counts",
           main = "Observed versus predicted counts",
           las = 1, bty = "l")
      abline(0, 1, lty = 2, lwd = 2, col = "#D55E00")
      fit_line <- lm(Observed ~ Predicted, data = pred)
      abline(fit_line, lty = 1, lwd = 2, col = "#009E73")
      legend("topleft",
             legend = c("45-degree reference", "Fitted linear trend"),
             col = c("#D55E00", "#009E73"),
             lty = c(2, 1), lwd = 2, bty = "n")
    }
    draw_scatter()
    pdf(file.path(OUT_DIR, "Figure_6A_Observed_vs_Predicted.pdf"),
        width = 7.5, height = 6.2, family = "serif")
    draw_scatter()
    dev.off()

    # Figure 6B: residuals against fitted values.
    pred$Residual <- pred$Observed - pred$Predicted
    draw_residual <- function() {
      plot(pred$Predicted, pred$Residual, pch = 16,
           col = grDevices::adjustcolor("#0072B2", alpha.f = 0.65),
           xlab = "Predicted counts", ylab = "Residual (observed - predicted)",
           main = "Residuals versus predicted counts",
           las = 1, bty = "l")
      abline(h = 0, lty = 2, lwd = 2, col = "#D55E00")
    }
    draw_residual()
    pdf(file.path(OUT_DIR, "Figure_6B_Residuals_vs_Predicted.pdf"),
        width = 7.5, height = 6.2, family = "serif")
    draw_residual()
    dev.off()

    # Figure 6C: time plot if a Time column is provided.
    if ("Time" %in% names(pred)) {
      pred$Time <- as.numeric(pred$Time)
      pred <- pred[order(pred$Time), ]
      draw_time <- function() {
        yr <- range(c(pred$Observed, pred$Predicted), finite = TRUE)
        plot(pred$Time, pred$Observed, type = "l", lwd = 2,
             col = "black", ylim = yr,
             xlab = "Time", ylab = "Count",
             main = "Observed and predicted counts over time",
             las = 1, bty = "l")
        lines(pred$Time, pred$Predicted, lwd = 2,
              lty = 2, col = "#0072B2")
        legend("topleft",
               legend = c("Observed", "Predicted"),
               col = c("black", "#0072B2"),
               lty = c(1, 2), lwd = 2, bty = "n")
      }
      draw_time()
      pdf(file.path(OUT_DIR, "Figure_6C_Observed_Predicted_Time.pdf"),
          width = 8.5, height = 5.5, family = "serif")
      draw_time()
      dev.off()
    }
  }
} else {
  pred_template <- data.frame(
    Time = numeric(0), Observed = numeric(0), Predicted = numeric(0)
  )
  write.csv(pred_template,
            file.path(OUT_DIR, "Observed_Predicted_TEMPLATE.csv"),
            row.names = FALSE)
  message(
    "\nObserved-vs-predicted plots not drawn because the simulation raw file ",
    "does not store the observed time series or fitted values.\n",
    "Template created: Observed_Predicted_TEMPLATE.csv\n",
    "Populate it with actual observed counts and corresponding out-of-sample ",
    "or clearly identified fitted predictions."
  )
}

cat("\nPLOTTING SCRIPT FINISHED.\n")
cat("Figures and tables saved in: ", normalizePath(OUT_DIR), "\n", sep = "")
cat("No simulation was rerun.\n")

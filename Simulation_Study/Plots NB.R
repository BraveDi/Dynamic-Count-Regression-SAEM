
############################################################
# NEGATIVE BINOMIAL SAEM: COMPLETE ANALYSIS AND PLOTTING
# Existing Raw + Summary + Traces CSV files
# No simulation rerun
#
# Model:
# Y_t | F_(t-1) ~ NB(mu_t, size = kappa)
#
# log(mu_t) = beta0 + beta1*X1_t + beta2*X2_t
#             + phi*log(1 + Y_(t-1))
############################################################

rm(list = ls())
graphics.off()

############################
# 1. PACKAGES
############################

packages <- c("data.table", "dplyr", "tidyr",
              "ggplot2", "readr", "scales")

new_packages <- packages[
  !vapply(packages, requireNamespace,
          logical(1), quietly = TRUE)
]

if(length(new_packages) > 0){
  install.packages(new_packages)
}

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(scales)

############################
# 2. SELECT CSV FILES
############################

cat("Select NB Raw CSV file\n")
raw_file <- file.choose()

cat("Select NB Summary CSV file\n")
summary_file <- file.choose()

cat("Select NB Traces CSV file\n")
trace_file <- file.choose()

############################
# 3. OUTPUT DIRECTORIES
############################

OUT <- "NB_SAEM_COMPLETE_ANALYSIS"

FIG <- file.path(OUT, "Figures")
TAB <- file.path(OUT, "Tables")

dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

############################
# 4. READ DATA
############################

raw <- fread(raw_file, data.table = FALSE)

summary_data <- fread(
  summary_file,
  data.table = FALSE
)

# The trace CSV is large. Read only the required columns.
trace_columns <- c(
  "Setting", "N", "Missing_Rate",
  "Phi_True", "Kappa_True", "Replication",
  "Iteration", "Gamma",
  "beta0", "beta1", "beta2", "phi", "kappa",
  "Max_Parameter_Change",
  "Window_Relative_Difference",
  "Approx_Q",
  "Optimizer_Convergence",
  "Boundary_Hits"
)

trace_header <- names(
  fread(trace_file, nrows = 0)
)

trace <- fread(
  trace_file,
  select = intersect(trace_columns, trace_header),
  data.table = FALSE
)

############################
# 5. CHECK RAW DATA
############################

required <- c(
  "Setting", "N", "Missing_Rate",
  "Phi_True", "Kappa_True", "Replication",
  "beta0", "beta1", "beta2", "phi", "kappa",
  "Complete_beta0", "Complete_beta1",
  "Complete_beta2", "Complete_phi",
  "Complete_kappa",
  "Complete_MLE_Convergence",
  "Iterations", "SAEM_Converged"
)

missing_columns <- setdiff(required, names(raw))

if(length(missing_columns) > 0){
  stop(
    "Missing columns in raw CSV: ",
    paste(missing_columns, collapse = ", ")
  )
}

############################
# 6. DATA CLEANING
############################

numeric_columns <- c(
  "N", "Missing_Rate", "Phi_True",
  "Kappa_True", "Replication",
  "beta0", "beta1", "beta2", "phi", "kappa",
  "Complete_beta0", "Complete_beta1",
  "Complete_beta2", "Complete_phi",
  "Complete_kappa",
  "Complete_MLE_Convergence",
  "Iterations", "Final_Difference",
  "Gibbs_Boundary_Hits"
)

for(v in intersect(numeric_columns, names(raw))){
  raw[[v]] <- as.numeric(raw[[v]])
}

logical_value <- function(x){
  tolower(as.character(x)) %in%
    c("true", "t", "1", "yes")
}

raw$SAEM_Converged <- logical_value(
  raw$SAEM_Converged
)

if("Optimizer_All_Success" %in% names(raw)){
  raw$Optimizer_All_Success <-
    logical_value(raw$Optimizer_All_Success)
}

############################
# 7. TRUE PARAMETER VALUES
############################

beta_settings <- list(
  
  Setting_1 = c(
    beta0 = 0.5,
    beta1 = 0.2,
    beta2 = 0.1
  ),
  
  Setting_2 = c(
    beta0 = 1.0,
    beta1 = 0.3,
    beta2 = -0.2
  ),
  
  Setting_3 = c(
    beta0 = 1.5,
    beta1 = 0.5,
    beta2 = 0.4
  ),
  
  Setting_4 = c(
    beta0 = 2.0,
    beta1 = 0.7,
    beta2 = -0.3
  )
)

get_true <- function(setting, parameter){
  
  vapply(
    as.character(setting),
    function(s){
      unname(beta_settings[[s]][parameter])
    },
    numeric(1)
  )
}

raw$True_beta0 <- get_true(raw$Setting, "beta0")
raw$True_beta1 <- get_true(raw$Setting, "beta1")
raw$True_beta2 <- get_true(raw$Setting, "beta2")

raw$True_phi <- raw$Phi_True
raw$True_kappa <- raw$Kappa_True

############################
# 8. LONG-FORM DATA
############################

parameters <- c(
  "beta0", "beta1", "beta2", "phi", "kappa"
)

long_data <- bind_rows(
  lapply(parameters, function(p){
    
    true_value <- raw[[paste0("True_", p)]]
    
    bind_rows(
      lapply(
        c("NB-SAEM", "Complete-data MLE"),
        function(method){
          
          estimate_column <- if(
            method == "NB-SAEM"
          ){
            p
          } else {
            paste0("Complete_", p)
          }
          
          data.frame(
            Setting = raw$Setting,
            N = raw$N,
            Missing_Rate = raw$Missing_Rate,
            Phi_True = raw$Phi_True,
            Kappa_True = raw$Kappa_True,
            Replication = raw$Replication,
            Parameter = p,
            Method = method,
            Estimate = raw[[estimate_column]],
            True = true_value
          )
        }
      )
    )
  })
) %>%
  mutate(
    Error = Estimate - True,
    Absolute_Error = abs(Error),
    Squared_Error = Error^2
  ) %>%
  filter(
    is.finite(Estimate),
    is.finite(True),
    is.finite(Error)
  )

write_csv(
  long_data,
  file.path(TAB, "NB_Estimation_Long_Data.csv")
)

############################
# 9. BIAS, MSE, RMSE AND MAE
############################

performance <- long_data %>%
  group_by(
    Method, Parameter, N, Missing_Rate
  ) %>%
  summarise(
    Valid_Replications = n(),
    Bias = mean(Error),
    Absolute_Bias = abs(Bias),
    MSE = mean(Squared_Error),
    RMSE = sqrt(MSE),
    MAE = mean(Absolute_Error),
    .groups = "drop"
  )

write_csv(
  performance,
  file.path(TAB, "NB_Performance_By_Method.csv")
)

# Detailed results by parameter setting
performance_setting <- long_data %>%
  group_by(
    Method, Parameter, Setting,
    N, Missing_Rate, Phi_True, Kappa_True
  ) %>%
  summarise(
    Valid_Replications = n(),
    Bias = mean(Error),
    MSE = mean(Squared_Error),
    RMSE = sqrt(MSE),
    MAE = mean(Absolute_Error),
    .groups = "drop"
  )

write_csv(
  performance_setting,
  file.path(TAB, "NB_Performance_By_Setting.csv")
)

############################
# 10. PLOT SETTINGS
############################

theme_paper <- theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold", hjust = 0.5
    ),
    axis.title = element_text(face = "bold"),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.grid.minor = element_blank()
  )

save_plot <- function(p, filename,
                      width = 8, height = 5){
  
  ggsave(
    filename = file.path(FIG, filename),
    plot = p,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
}

############################
# 11. FIGURE 1: RMSE
############################

for(p in parameters){
  
  d <- performance %>%
    filter(Parameter == p)
  
  g <- ggplot(
    d,
    aes(
      x = N,
      y = RMSE,
      colour = factor(Missing_Rate),
      linetype = Method,
      group = interaction(Method, Missing_Rate)
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_x_continuous(
      breaks = sort(unique(d$N))
    ) +
    scale_colour_discrete(
      labels = function(x){
        paste0(as.numeric(x)*100, "%")
      }
    ) +
    labs(
      title = paste("RMSE comparison:", p),
      x = "Sample size (n)",
      y = "RMSE",
      colour = "Missing observations"
    ) +
    theme_paper
  
  save_plot(
    g,
    paste0("Figure_01_RMSE_", p, ".png")
  )
}

############################
# 12. FIGURE 2: ABSOLUTE BIAS
############################

for(p in parameters){
  
  d <- performance %>%
    filter(
      Parameter == p,
      Method == "NB-SAEM"
    )
  
  g <- ggplot(
    d,
    aes(
      x = N,
      y = Absolute_Bias,
      colour = factor(Missing_Rate),
      group = Missing_Rate
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_x_continuous(
      breaks = sort(unique(d$N))
    ) +
    scale_colour_discrete(
      labels = function(x){
        paste0(as.numeric(x)*100, "%")
      }
    ) +
    labs(
      title = paste("Absolute bias of NB-SAEM:", p),
      x = "Sample size (n)",
      y = "Absolute bias",
      colour = "Missing observations"
    ) +
    theme_paper
  
  save_plot(
    g,
    paste0("Figure_02_Absolute_Bias_", p, ".png")
  )
}

############################
# 13. FIGURE 3: MSE
############################

for(p in parameters){
  
  d <- performance %>%
    filter(Parameter == p)
  
  g <- ggplot(
    d,
    aes(
      x = N,
      y = MSE,
      colour = factor(Missing_Rate),
      linetype = Method,
      group = interaction(Method, Missing_Rate)
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_x_continuous(
      breaks = sort(unique(d$N))
    ) +
    scale_colour_discrete(
      labels = function(x){
        paste0(as.numeric(x)*100, "%")
      }
    ) +
    labs(
      title = paste("MSE comparison:", p),
      x = "Sample size (n)",
      y = "MSE",
      colour = "Missing observations"
    ) +
    theme_paper
  
  save_plot(
    g,
    paste0("Figure_03_MSE_", p, ".png")
  )
}

############################
# 14. FIGURE 4: CONVERGENCE RATE
############################

convergence <- raw %>%
  group_by(N, Missing_Rate) %>%
  summarise(
    Total = n(),
    Converged = sum(SAEM_Converged, na.rm = TRUE),
    Rate = mean(SAEM_Converged, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  convergence,
  file.path(TAB, "NB_Convergence_Rate.csv")
)

g <- ggplot(
  convergence,
  aes(
    N, 100*Rate,
    colour = factor(Missing_Rate),
    group = Missing_Rate
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = sort(unique(convergence$N))
  ) +
  coord_cartesian(ylim = c(0,100)) +
  scale_colour_discrete(
    labels = function(x){
      paste0(as.numeric(x)*100, "%")
    }
  ) +
  labs(
    title = "Convergence rate of NB-SAEM",
    x = "Sample size (n)",
    y = "Converged replications (%)",
    colour = "Missing observations"
  ) +
  theme_paper

save_plot(g, "Figure_04_Convergence_Rate.png")

############################
# 15. FIGURE 5: MEAN ITERATIONS
############################

iterations <- raw %>%
  group_by(N, Missing_Rate) %>%
  summarise(
    Mean_Iterations = mean(Iterations, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  iterations,
  file.path(TAB, "NB_Mean_Iterations.csv")
)

g <- ggplot(
  iterations,
  aes(
    N, Mean_Iterations,
    colour = factor(Missing_Rate),
    group = Missing_Rate
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = sort(unique(iterations$N))
  ) +
  scale_colour_discrete(
    labels = function(x){
      paste0(as.numeric(x)*100, "%")
    }
  ) +
  labs(
    title = "Mean number of SAEM iterations",
    x = "Sample size (n)",
    y = "Mean iterations",
    colour = "Missing observations"
  ) +
  theme_paper

save_plot(g, "Figure_05_Mean_Iterations.png")

############################
# 16. FIGURE 6: KAPPA DISTRIBUTION
############################

kappa_data <- raw %>%
  filter(
    is.finite(kappa),
    kappa > 0
  )

g <- ggplot(
  kappa_data,
  aes(x = factor(N), y = kappa)
) +
  geom_boxplot(outlier.alpha = 0.25) +
  scale_y_log10() +
  labs(
    title = expression(
      "Distribution of NB-SAEM estimates ("*kappa*")"
    ),
    x = "Sample size (n)",
    y = expression(
      "Estimated "*kappa*" (log scale)"
    )
  ) +
  theme_paper

save_plot(g, "Figure_06_Kappa_Distribution.png")

############################
# 17. FIGURE 7: COMPLETE MLE
# CONVERGENCE RATE
############################

if("Complete_MLE_Convergence" %in% names(raw)){
  
  mle_conv <- raw %>%
    group_by(N, Missing_Rate) %>%
    summarise(
      Rate = mean(
        Complete_MLE_Convergence == 0,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  write_csv(
    mle_conv,
    file.path(TAB, "NB_Complete_MLE_Convergence.csv")
  )
  
  g <- ggplot(
    mle_conv,
    aes(
      N, 100*Rate,
      colour = factor(Missing_Rate),
      group = Missing_Rate
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_x_continuous(
      breaks = sort(unique(mle_conv$N))
    ) +
    coord_cartesian(ylim = c(0,100)) +
    scale_colour_discrete(
      labels = function(x){
        paste0(as.numeric(x)*100, "%")
      }
    ) +
    labs(
      title = "Complete-data NB-MLE convergence rate",
      x = "Sample size (n)",
      y = "Successful MLE fits (%)",
      colour = "Missingness scenario"
    ) +
    theme_paper
  
  save_plot(
    g,
    "Figure_07_Complete_MLE_Convergence.png"
  )
}

############################
# 18. REPRESENTATIVE SAEM TRACE
############################

# Preferred trace:
# Setting_1, n=300, 10% missing,
# phi=0.30, kappa=5, replication=1.

trace_rep <- trace %>%
  filter(
    Setting == "Setting_1",
    N == 300,
    abs(Missing_Rate - 0.10) < 1e-8,
    abs(Phi_True - 0.30) < 1e-8,
    abs(Kappa_True - 5) < 1e-8,
    Replication == 1
  )

# Fallback if the preferred trace is unavailable.
if(nrow(trace_rep) == 0){
  
  warning(
    "Preferred trace not found. Using first available trace."
  )
  
  first_group <- trace %>%
    distinct(
      Setting, N, Missing_Rate,
      Phi_True, Kappa_True, Replication
    ) %>%
    slice(1)
  
  trace_rep <- semi_join(
    trace,
    first_group,
    by = c(
      "Setting", "N", "Missing_Rate",
      "Phi_True", "Kappa_True", "Replication"
    )
  )
}

trace_rep <- trace_rep %>%
  arrange(Iteration)

############################
# 19. PARAMETER TRACE PLOTS
############################

if(nrow(trace_rep) > 0){
  
  for(p in c(
    "beta0", "beta1", "beta2", "phi", "kappa"
  )){
    
    if(!p %in% names(trace_rep)) next
    
    d <- trace_rep %>%
      filter(is.finite(.data[[p]]))
    
    g <- ggplot(
      d,
      aes(x = Iteration, y = .data[[p]])
    ) +
      geom_line(linewidth = 0.8) +
      labs(
        title = paste("NB-SAEM parameter trace:", p),
        x = "SAEM iteration",
        y = paste("Estimate of", p)
      ) +
      theme_paper
    
    save_plot(
      g,
      paste0("Figure_08_Trace_", p, ".png")
    )
  }
  
  write_csv(
    trace_rep,
    file.path(TAB, "NB_Representative_Trace.csv")
  )
}

############################
# 20. GAMMA TRACE
############################

if(nrow(trace_rep) > 0 &&
   "Gamma" %in% names(trace_rep)){
  
  g <- ggplot(
    trace_rep,
    aes(Iteration, Gamma)
  ) +
    geom_line(linewidth = 0.8) +
    labs(
      title = "SAEM step-size sequence",
      x = "SAEM iteration",
      y = expression(gamma[k])
    ) +
    theme_paper
  
  save_plot(g, "Figure_09_Gamma_Sequence.png")
}

############################
# 21. APPROXIMATE Q TRACE
############################

if(nrow(trace_rep) > 0 &&
   "Approx_Q" %in% names(trace_rep)){
  
  d <- trace_rep %>%
    filter(is.finite(Approx_Q))
  
  g <- ggplot(
    d,
    aes(Iteration, Approx_Q)
  ) +
    geom_line(linewidth = 0.8) +
    labs(
      title = "Approximate objective-function trace",
      x = "SAEM iteration",
      y = expression(tilde(Q))
    ) +
    theme_paper
  
  save_plot(g, "Figure_10_Approximate_Q.png")
}

############################
# 22. PARAMETER CHANGE TRACE
############################

if(nrow(trace_rep) > 0 &&
   "Max_Parameter_Change" %in% names(trace_rep)){
  
  d <- trace_rep %>%
    filter(
      is.finite(Max_Parameter_Change),
      Max_Parameter_Change > 0
    )
  
  g <- ggplot(
    d,
    aes(Iteration, Max_Parameter_Change)
  ) +
    geom_line(linewidth = 0.8) +
    scale_y_log10() +
    labs(
      title = "Maximum parameter change during SAEM",
      x = "SAEM iteration",
      y = "Maximum parameter change (log scale)"
    ) +
    theme_paper
  
  save_plot(
    g,
    "Figure_11_Max_Parameter_Change.png"
  )
}

############################
# 23. WINDOW RELATIVE DIFFERENCE
############################

if(nrow(trace_rep) > 0 &&
   "Window_Relative_Difference" %in% names(trace_rep)){
  
  d <- trace_rep %>%
    filter(
      is.finite(Window_Relative_Difference),
      Window_Relative_Difference > 0
    )
  
  g <- ggplot(
    d,
    aes(Iteration, Window_Relative_Difference)
  ) +
    geom_line(linewidth = 0.8) +
    scale_y_log10() +
    labs(
      title = "Moving-window relative difference",
      x = "SAEM iteration",
      y = "Window relative difference (log scale)"
    ) +
    theme_paper
  
  save_plot(
    g,
    "Figure_12_Window_Relative_Difference.png"
  )
}

############################
# 24. OPTIMIZER SUCCESS RATE
############################

if("Optimizer_All_Success" %in% names(raw)){
  
  optimizer_summary <- raw %>%
    group_by(N, Missing_Rate) %>%
    summarise(
      Success_Rate = mean(
        Optimizer_All_Success,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  write_csv(
    optimizer_summary,
    file.path(TAB, "NB_Optimizer_Success.csv")
  )
  
  g <- ggplot(
    optimizer_summary,
    aes(
      N, 100*Success_Rate,
      colour = factor(Missing_Rate),
      group = Missing_Rate
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_x_continuous(
      breaks = sort(unique(optimizer_summary$N))
    ) +
    coord_cartesian(ylim = c(0,100)) +
    scale_colour_discrete(
      labels = function(x){
        paste0(as.numeric(x)*100, "%")
      }
    ) +
    labs(
      title = "Optimizer success rate within NB-SAEM",
      x = "Sample size (n)",
      y = "Successful replications (%)",
      colour = "Missing observations"
    ) +
    theme_paper
  
  save_plot(
    g,
    "Figure_13_Optimizer_Success.png"
  )
}

############################
# 25. GIBBS BOUNDARY HITS
############################

if("Gibbs_Boundary_Hits" %in% names(raw)){
  
  boundary_summary <- raw %>%
    group_by(N, Missing_Rate) %>%
    summarise(
      Mean_Boundary_Hits = mean(
        Gibbs_Boundary_Hits,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  write_csv(
    boundary_summary,
    file.path(TAB, "NB_Gibbs_Boundary_Diagnostics.csv")
  )
  
  g <- ggplot(
    boundary_summary,
    aes(
      N, Mean_Boundary_Hits,
      colour = factor(Missing_Rate),
      group = Missing_Rate
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_x_continuous(
      breaks = sort(unique(boundary_summary$N))
    ) +
    labs(
      title = "Mean Gibbs boundary hits",
      x = "Sample size (n)",
      y = "Mean boundary hits per replication",
      colour = "Missing observations"
    ) +
    theme_paper
  
  save_plot(
    g,
    "Figure_14_Gibbs_Boundary_Hits.png"
  )
}

############################
# 26. SUMMARY CONSISTENCY CHECK
############################

if(all(c(
  "Parameter", "N", "Missing_Rate",
  "Bias", "MSE", "RMSE"
) %in% names(summary_data))){
  
  supplied <- summary_data %>%
    group_by(Parameter, N, Missing_Rate) %>%
    summarise(
      Supplied_Bias = mean(Bias, na.rm = TRUE),
      Supplied_MSE = mean(MSE, na.rm = TRUE),
      Supplied_RMSE = mean(RMSE, na.rm = TRUE),
      .groups = "drop"
    )
  
  recalculated <- performance %>%
    filter(Method == "NB-SAEM") %>%
    select(
      Parameter, N, Missing_Rate,
      Recalculated_Bias = Bias,
      Recalculated_MSE = MSE,
      Recalculated_RMSE = RMSE
    )
  
  check_table <- full_join(
    supplied,
    recalculated,
    by = c("Parameter", "N", "Missing_Rate")
  )
  
  write_csv(
    check_table,
    file.path(TAB, "NB_Summary_Consistency_Check.csv")
  )
}

############################
# 27. SAVE CLEANED DATA
############################

write_csv(
  raw,
  file.path(TAB, "NB_Raw_Cleaned.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(OUT, "R_Session_Info.txt")
)

############################
# 28. FINISH
############################

cat("\n====================================\n")
cat("NB-SAEM ANALYSIS COMPLETED\n")
cat("====================================\n")

cat("Raw observations:", nrow(raw), "\n")
cat("Trace observations:", nrow(trace), "\n")

cat("Figures saved in:", FIG, "\n")
cat("Tables saved in:", TAB, "\n")

cat("\nSimulation was NOT rerun.\n")


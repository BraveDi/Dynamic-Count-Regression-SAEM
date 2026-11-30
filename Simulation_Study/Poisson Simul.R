############################################################
# DYNAMIC POISSON REGRESSION WITH MISSING RESPONSES
# Stochastic Approximation EM (SAEM) using Gibbs sampling
#
# Model:
#   Y_t | F_(t-1) ~ Poisson(mu_t)
#   log(mu_t) = beta0 + beta1*X1_t + beta2*X2_t
#               + phi*log(1 + Y_(t-1))
#
# Missing responses are treated as latent variables and sampled
# from their full conditional distributions. Observed responses
# are kept fixed.
#
# Base R only. Checkpointed, resumable, reproducible simulation.
############################################################

rm(list = ls())

############################
# 1. SIMULATION SETTINGS
############################

B <- 100  # 50 replications per scenario; change to 500 for a larger study

n_values <- c(100, 300, 500, 1000)
missing_rates <- c(0.05, 0.10, 0.20)
phi_values <- c(0.20, 0.30, 0.40)

beta_settings <- list(
  Setting_1 = c(beta0 = 0.5, beta1 = 0.2, beta2 = 0.1),
  Setting_2 = c(beta0 = 1.0, beta1 = 0.3, beta2 = -0.2),
  Setting_3 = c(beta0 = 1.5, beta1 = 0.5, beta2 = 0.4),
  Setting_4 = c(beta0 = 2.0, beta1 = 0.7, beta2 = -0.3)
)

SAEM_CTRL <- list(
  burn_in = 20,
  max_iter = 180,
  tol = 0.002,
  stable_required = 8,
  gamma_exponent = 0.80,
  gamma_offset = 10,
  window = 10
)

LOWER <- c(-20, -10, -10, -0.95)
UPPER <- c( 20,  10,  10,  0.95)

RAW_OUT <- "Poisson_SAEM_FULL_Raw_B50.csv"
SUMMARY_OUT <- "Poisson_SAEM_FULL_Summary_B50.csv"
TRACE_OUT <- "Poisson_SAEM_FULL_Traces_B50.csv"
FAIL_OUT <- "Poisson_SAEM_FULL_Failures_B50.csv"

############################
# 2. DATA GENERATION
############################

safe_exp <- function(x) exp(pmin(30, pmax(-30, x)))

generate_poisson_data <- function(n, beta, phi, burn = 200) {
  N <- n + burn
  X1 <- rnorm(N)
  X2 <- rnorm(N)
  Y <- numeric(N)

  eta1 <- beta["beta0"] + beta["beta1"] * X1[1] +
    beta["beta2"] * X2[1]
  Y[1] <- rpois(1, lambda = safe_exp(eta1))

  for (t in 2:N) {
    eta <- beta["beta0"] + beta["beta1"] * X1[t] +
      beta["beta2"] * X2[t] + phi * log1p(Y[t - 1])
    Y[t] <- rpois(1, lambda = safe_exp(eta))
  }

  keep <- (burn + 1):N
  data.frame(Y = Y[keep], X1 = X1[keep], X2 = X2[keep])
}

introduce_missing <- function(data, missing_rate) {
  n <- nrow(data)
  n_missing <- floor(missing_rate * (n - 1))
  if (n_missing > 0) {
    idx <- sample(2:n, n_missing, replace = FALSE)
    data$Y[idx] <- NA_real_
  }
  data
}

############################
# 3. INITIAL IMPUTATION
############################

initial_imputation <- function(data, theta) {
  Y <- data$Y
  miss <- which(is.na(Y))

  for (t in miss) {
    if (t == 1L) {
      eta <- theta[1] + theta[2] * data$X1[t] +
        theta[3] * data$X2[t]
    } else {
      eta <- theta[1] + theta[2] * data$X1[t] +
        theta[3] * data$X2[t] + theta[4] * log1p(Y[t - 1])
    }
    Y[t] <- rpois(1, lambda = safe_exp(eta))
  }
  Y
}

############################
# 4. GIBBS UPDATE
############################

sample_missing_values <- function(Y, data, missing_index, theta, M) {
  beta0 <- theta[1]
  beta1 <- theta[2]
  beta2 <- theta[3]
  phi <- theta[4]
  n <- nrow(data)
  candidates <- 0:M
  boundary_hits <- 0L

  for (t in missing_index) {
    # p(Y_t | Y_(t-1), X_t)
    if (t == 1L) {
      eta1 <- beta0 + beta1 * data$X1[t] + beta2 * data$X2[t]
    } else {
      eta1 <- beta0 + beta1 * data$X1[t] + beta2 * data$X2[t] +
        phi * log1p(Y[t - 1])
    }

    mu1 <- safe_exp(eta1)
    log_w <- dpois(candidates, lambda = mu1, log = TRUE)

    # p(Y_(t+1) | Y_t), which links a missing count to the next response.
    if (t < n && !is.na(Y[t + 1])) {
      eta2 <- beta0 + beta1 * data$X1[t + 1] +
        beta2 * data$X2[t + 1] + phi * log1p(candidates)
      mu2 <- safe_exp(eta2)
      log_w <- log_w + dpois(Y[t + 1], lambda = mu2, log = TRUE)
    }

    log_w <- log_w - max(log_w)
    prob <- exp(log_w)
    prob <- prob / sum(prob)

    new_value <- sample(candidates, size = 1L, prob = prob)
    if (new_value == M) boundary_hits <- boundary_hits + 1L
    Y[t] <- new_value
  }

  list(Y = Y, boundary_hits = boundary_hits)
}

############################
# 5. COMPLETE-DATA LOG-LIKELIHOOD
############################

complete_loglik_poisson <- function(theta, Y, X1, X2) {
  if (anyNA(Y)) return(-Inf)

  eta <- theta[1] + theta[2] * X1 + theta[3] * X2
  if (length(Y) >= 2L) {
    eta[2:length(Y)] <- eta[2:length(Y)] +
      theta[4] * log1p(Y[1:(length(Y) - 1L)])
  }

  if (any(!is.finite(eta)) || any(eta > 30) || any(eta < -30)) {
    return(-Inf)
  }

  sum(dpois(Y, lambda = exp(eta), log = TRUE))
}

############################
# 6. SAEM FIT
############################

fit_saem_poisson <- function(data_missing, burn_in, max_iter, tol,
                             stable_required, gamma_exponent = 0.80,
                             gamma_offset = 10, window = 10) {
  miss <- which(is.na(data_missing$Y))
  if (length(miss) == 0L) stop("No missing responses in this dataset.")

  # Starting values. A short observed-response GLM gives sensible
  # regression starts; phi is initialized at 0.20.
  obs <- !is.na(data_missing$Y)
  glm_start <- tryCatch(
    glm(Y ~ X1 + X2, family = poisson(), data = data_missing[obs, ]),
    error = function(e) NULL
  )

  if (!is.null(glm_start) && all(is.finite(coef(glm_start)))) {
    cf <- coef(glm_start)
    theta <- c(
      unname(cf[1]), unname(cf[2]), unname(cf[3]), 0.20
    )
  } else {
    theta <- c(1, 0.2, 0.1, 0.2)
  }
  theta <- pmax(LOWER + 1e-6, pmin(UPPER - 1e-6, theta))

  Y_chain <- initial_imputation(data_missing, theta)

  max_obs <- max(data_missing$Y, na.rm = TRUE)
  max_eta <- theta[1] +
    abs(theta[2]) * max(abs(data_missing$X1)) +
    abs(theta[3]) * max(abs(data_missing$X2)) +
    abs(theta[4]) * log1p(max_obs)
  max_mu <- safe_exp(max_eta)
  q_support <- suppressWarnings(as.numeric(qpois(0.99999, lambda = max_mu)))
  if (!is.finite(q_support)) q_support <- 1000
  M <- as.integer(min(10000, max(300, ceiling(q_support),
          ceiling(max_obs + 12 * sqrt(max_obs + 1) + 100))))

  total_boundary_hits <- 0L
  for (j in seq_len(burn_in)) {
    upd <- sample_missing_values(Y_chain, data_missing, miss, theta, M)
    Y_chain <- upd$Y
    total_boundary_hits <- total_boundary_hits + upd$boundary_hits
  }

  # SAEM stores sampled complete response vectors with Robbins-Monro weights.
  completed_history <- vector("list", max_iter)
  history_weights <- numeric(0)
  trace_parameters <- matrix(numeric(0), ncol = 4)
  trace <- data.frame()
  optimizer_codes <- integer(0)
  stable_count <- 0L
  converged <- FALSE
  final_difference <- Inf

  for (iteration in seq_len(max_iter)) {
    upd <- sample_missing_values(Y_chain, data_missing, miss, theta, M)
    Y_chain <- upd$Y
    total_boundary_hits <- total_boundary_hits + upd$boundary_hits

    gamma_k <- min(0.5, (iteration + gamma_offset)^(-gamma_exponent))

    if (length(history_weights) > 0L) {
      history_weights <- (1 - gamma_k) * history_weights
    }
    completed_history[[iteration]] <- Y_chain
    history_weights <- c(history_weights, gamma_k)
    history_weights <- history_weights / sum(history_weights)

    # M-step maximizes the stochastic approximation of the complete
    # log-likelihood. The Poisson factorial term is parameter-free,
    # so it is omitted from the objective.
    Q_function <- function(par) {
      total <- 0
      for (j in seq_len(iteration)) {
        yj <- completed_history[[j]]
        eta <- par[1] + par[2] * data_missing$X1 +
          par[3] * data_missing$X2
        if (length(yj) >= 2L) {
          eta[2:length(yj)] <- eta[2:length(yj)] +
            par[4] * log1p(yj[1:(length(yj) - 1L)])
        }
        if (any(!is.finite(eta)) || any(eta > 30) || any(eta < -30)) {
          return(1e100)
        }
        total <- total + history_weights[j] *
          sum(yj * eta - exp(eta))
      }
      -total
    }

    opt <- optim(
      par = theta, fn = Q_function,
      method = "L-BFGS-B", lower = LOWER, upper = UPPER,
      control = list(maxit = 200, factr = 1e8)
    )
    if (!is.finite(opt$value) || any(!is.finite(opt$par))) {
      stop("SAEM M-step returned non-finite estimates.")
    }

    theta_new <- opt$par
    trace_parameters <- rbind(trace_parameters, theta_new)
    final_difference <- max(abs(theta_new - theta))

    window_difference <- Inf
    if (iteration >= 2L * window) {
      recent_idx <- (iteration - window + 1L):iteration
      previous_idx <- (iteration - 2L * window + 1L):(iteration - window)
      recent_mean <- colMeans(trace_parameters[recent_idx, , drop = FALSE])
      previous_mean <- colMeans(trace_parameters[previous_idx, , drop = FALSE])
      window_difference <- max(
        abs(recent_mean - previous_mean) / (1 + abs(previous_mean))
      )
    }

    if (iteration >= 2L * window && is.finite(window_difference) &&
        window_difference < tol) {
      stable_count <- stable_count + 1L
    } else {
      stable_count <- 0L
    }

    trace <- rbind(trace, data.frame(
      Iteration = iteration,
      Gamma = gamma_k,
      beta0 = theta_new[1],
      beta1 = theta_new[2],
      beta2 = theta_new[3],
      phi = theta_new[4],
      Max_Parameter_Change = final_difference,
      Window_Relative_Difference = window_difference,
      Approx_Q = -opt$value,
      Optimizer_Convergence = as.integer(opt$convergence),
      Boundary_Hits = upd$boundary_hits,
      Stable_Iterations = stable_count
    ))

    theta <- theta_new
    if (stable_count >= stable_required) {
      converged <- TRUE
      break
    }
  }

  estimates <- setNames(as.numeric(theta),
                        c("beta0", "beta1", "beta2", "phi"))

  list(
    estimates = estimates,
    iterations = nrow(trace),
    SAEM_converged = converged,
    final_difference = final_difference,
    optimizer_codes = optimizer_codes,
    optimizer_all_success = all(trace$Optimizer_Convergence == 0L),
    trace = trace,
    truncation_M = M,
    total_boundary_hits = total_boundary_hits
  )
}

############################
# 7. SCENARIO GRID
############################

scenario_grid <- expand.grid(
  Setting = names(beta_settings),
  Phi_True = phi_values,
  N = n_values,
  Missing_Rate = missing_rates,
  stringsAsFactors = FALSE
)
scenario_grid$Scenario_ID <- seq_len(nrow(scenario_grid))

############################
# 8. RESUME SUPPORT
############################

if (file.exists(RAW_OUT)) {
  raw_results <- read.csv(RAW_OUT, stringsAsFactors = FALSE)
  message("Existing raw results loaded; completed replications will be skipped.")
} else {
  raw_results <- data.frame()
}

is_completed <- function(sc, rep_id, raw_results) {
  if (nrow(raw_results) == 0L) return(FALSE)
  any(
    raw_results$Setting == sc$Setting &
      raw_results$Phi_True == sc$Phi_True &
      raw_results$N == sc$N &
      raw_results$Missing_Rate == sc$Missing_Rate &
      raw_results$Replication == rep_id
  )
}

############################
# 9. COMPLETE-DATA MLE BENCHMARK
############################

fit_complete_poisson <- function(data_complete) {
  optim(
    par = c(1, 0.2, 0.1, 0.2),
    fn = function(par) -complete_loglik_poisson(
      par, data_complete$Y, data_complete$X1, data_complete$X2
    ),
    method = "L-BFGS-B", lower = LOWER, upper = UPPER,
    control = list(maxit = 300, factr = 1e7)
  )
}

############################
# 10. RUN SIMULATION
############################

START_TIME <- Sys.time()
total_jobs <- nrow(scenario_grid) * B

cat("Scenarios:", nrow(scenario_grid),
    "| Replications per scenario:", B,
    "| Total target fits:", total_jobs, "\n")

for (s in seq_len(nrow(scenario_grid))) {
  sc <- scenario_grid[s, ]
  beta_true <- beta_settings[[sc$Setting]]

  for (b in seq_len(B)) {
    if (is_completed(sc, b, raw_results)) next

    cat("\nScenario", s, "of", nrow(scenario_grid),
        "| Replication", b, "of", B,
        "| Saved rows:", nrow(raw_results), "\n")

    # Stable, scenario-specific seed. Same scenario/replication always
    # regenerates the same complete data, even when the run is resumed.
    set.seed(
      12345 + b + sc$N * 1000 +
        round(sc$Missing_Rate * 10000) +
        round(sc$Phi_True * 10000) +
        sc$Scenario_ID * 1000000
    )

    dat <- generate_poisson_data(
      n = sc$N, beta = beta_true, phi = sc$Phi_True
    )
    complete_fit <- fit_complete_poisson(dat)
    dat_missing <- introduce_missing(dat, sc$Missing_Rate)

    fit <- tryCatch(
      fit_saem_poisson(
        dat_missing,
        burn_in = SAEM_CTRL$burn_in,
        max_iter = SAEM_CTRL$max_iter,
        tol = SAEM_CTRL$tol,
        stable_required = SAEM_CTRL$stable_required,
        gamma_exponent = SAEM_CTRL$gamma_exponent,
        gamma_offset = SAEM_CTRL$gamma_offset,
        window = SAEM_CTRL$window
      ),
      error = function(e) {
        msg <- conditionMessage(e)
        message("Fit failed: ", msg)
        fail_row <- data.frame(
          Setting = sc$Setting, N = sc$N,
          Missing_Rate = sc$Missing_Rate,
          Phi_True = sc$Phi_True,
          Replication = b, Error = msg,
          stringsAsFactors = FALSE
        )
        write.table(
          fail_row, FAIL_OUT, sep = ",",
          row.names = FALSE, col.names = !file.exists(FAIL_OUT),
          append = file.exists(FAIL_OUT), qmethod = "double"
        )
        NULL
      }
    )

    if (is.null(fit)) next

    est <- fit$estimates
    raw_row <- data.frame(
      Method = "Poisson-SAEM",
      Setting = sc$Setting,
      N = sc$N,
      Missing_Rate = sc$Missing_Rate,
      Phi_True = sc$Phi_True,
      Replication = b,
      beta0 = unname(est["beta0"]),
      beta1 = unname(est["beta1"]),
      beta2 = unname(est["beta2"]),
      phi = unname(est["phi"]),
      Complete_beta0 = complete_fit$par[1],
      Complete_beta1 = complete_fit$par[2],
      Complete_beta2 = complete_fit$par[3],
      Complete_phi = complete_fit$par[4],
      Complete_MLE_Convergence = complete_fit$convergence,
      Iterations = fit$iterations,
      SAEM_Converged = fit$SAEM_converged,
      Final_Difference = fit$final_difference,
      Optimizer_All_Success = fit$optimizer_all_success,
      Optimizer_Failure_Count = sum(fit$trace$Optimizer_Convergence != 0L),
      Truncation_M = fit$truncation_M,
      Gibbs_Boundary_Hits = fit$total_boundary_hits,
      stringsAsFactors = FALSE
    )

    raw_results <- rbind(raw_results, raw_row)

    # Fast append-only checkpoints. Existing results are not overwritten.
    write.table(
      raw_row, RAW_OUT, sep = ",",
      row.names = FALSE, col.names = !file.exists(RAW_OUT),
      append = file.exists(RAW_OUT), qmethod = "double"
    )

    trace_to_save <- cbind(
      Setting = sc$Setting, N = sc$N,
      Missing_Rate = sc$Missing_Rate,
      Phi_True = sc$Phi_True, Replication = b,
      fit$trace
    )
    write.table(
      trace_to_save, TRACE_OUT, sep = ",",
      row.names = FALSE, col.names = !file.exists(TRACE_OUT),
      append = file.exists(TRACE_OUT), qmethod = "double"
    )

    cat("  Estimates:",
        "beta0 =", round(est["beta0"], 4),
        "beta1 =", round(est["beta1"], 4),
        "beta2 =", round(est["beta2"], 4),
        "phi =", round(est["phi"], 4), "\n")
    cat("  SAEM converged:", fit$SAEM_converged,
        "| iterations:", fit$iterations,
        "| boundary hits:", fit$total_boundary_hits, "\n")
  }
}

END_TIME <- Sys.time()
ELAPSED_SECONDS <- as.numeric(difftime(END_TIME, START_TIME, units = "secs"))
cat("\nElapsed time:",
    round(ELAPSED_SECONDS, 2), "seconds |",
    round(ELAPSED_SECONDS / 60, 2), "minutes |",
    round(ELAPSED_SECONDS / 3600, 3), "hours\n")

############################
# 11. SUMMARY: BIAS, MSE, RMSE
############################

if (nrow(raw_results) > 0L) {
  parameter_names <- c("beta0", "beta1", "beta2", "phi")
  summary_list <- list()
  group_cols <- c("Method", "Setting", "N", "Missing_Rate", "Phi_True")

  group_key <- do.call(
    interaction,
    c(raw_results[group_cols],
      list(drop = TRUE, lex.order = TRUE))
  )
  groups <- split(raw_results, group_key)

  out_index <- 1L
  for (g in groups) {
    true_beta <- beta_settings[[g$Setting[1]]]
    true_values <- c(
      beta0 = true_beta["beta0"],
      beta1 = true_beta["beta1"],
      beta2 = true_beta["beta2"],
      phi = g$Phi_True[1]
    )

    for (p in parameter_names) {
      vals <- g[[p]]
      vals <- vals[is.finite(vals)]
      if (length(vals) == 0L) next

      true_value <- as.numeric(true_values[p])
      bias <- mean(vals - true_value)
      mse <- mean((vals - true_value)^2)

      summary_list[[out_index]] <- data.frame(
        Method = g$Method[1],
        Parameter = p,
        Setting = g$Setting[1],
        N = g$N[1],
        Missing_Rate = g$Missing_Rate[1],
        Phi_True = g$Phi_True[1],
        Valid_Replications = length(vals),
        Bias = bias,
        Relative_Bias = if (true_value == 0) NA_real_ else bias / true_value,
        MSE = mse,
        RMSE = sqrt(mse),
        SAEM_Converged_Replications = sum(g$SAEM_Converged, na.rm = TRUE),
        Convergence_Rate = mean(g$SAEM_Converged, na.rm = TRUE),
        Mean_Iterations = mean(g$Iterations, na.rm = TRUE),
        Optimizer_Successes = sum(g$Optimizer_All_Success, na.rm = TRUE),
        Gibbs_Boundary_Hits = sum(g$Gibbs_Boundary_Hits, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      out_index <- out_index + 1L
    }
  }

  summary_results <- do.call(rbind, summary_list)
  write.csv(summary_results, SUMMARY_OUT, row.names = FALSE)

  cat("\n============================================\n")
  cat("POISSON-SAEM FULL SIMULATION FINISHED / PAUSED SAFELY\n")
  cat("Raw estimates:", RAW_OUT, "\n")
  cat("Summary results:", SUMMARY_OUT, "\n")
  cat("Iteration traces:", TRACE_OUT, "\n")
  cat("Failure log:", FAIL_OUT, "\n")
  cat("Raw replications saved:", nrow(raw_results), "\n")
  cat("Target replications:", total_jobs, "\n")
  cat("Elapsed seconds:", round(ELAPSED_SECONDS, 2), "\n")
  cat("============================================\n")
} else {
  warning("No successful SAEM fits were available for summarizing.")
}

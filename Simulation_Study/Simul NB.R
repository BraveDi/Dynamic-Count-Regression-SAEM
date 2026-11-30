############################################################
# DYNAMIC NEGATIVE BINOMIAL REGRESSION WITH MISSING RESPONSES
# Stochastic Approximation EM (SAEM) with Gibbs sampling
#
# Model:
#   Y_t | F_(t-1) ~ Negative Binomial(mu_t, size = kappa)
#   log(mu_t) = beta0 + beta1*X1_t + beta2*X2_t
#               + phi*log(1 + Y_(t-1))
#
# R parameterization:
#   dnbinom(y, size = kappa, mu = mu_t)
#   Var(Y_t | F_(t-1)) = mu_t + mu_t^2/kappa
#
# This is a base-R script; no external packages are required.
# It saves raw results after EVERY completed replication and can
# resume by skipping replications already present in the raw file.
############################################################

rm(list = ls())

############################
# 1. USER SETTINGS
############################

# COMPLETE FACTORIAL SIMULATION.
# Default B=50 gives 144 scenarios x 50 = 7,200 replications.
# For a larger final study, change B to 500 (72,000 replications).
B <- 100


# Keep one dispersion value initially so the NB study has the
# same 144-scenario structure as the Poisson study.
# Later, you may examine sensitivity using kappa_values=c(2,5,10).
kappa_values <- c(5)

n_values <- c(100, 300, 500, 1000)
missing_rates <- c(0.05, 0.10, 0.20)
phi_values <- c(0.20, 0.30, 0.40)

beta_settings <- list(
  Setting_1 = c(beta0 = 0.5, beta1 = 0.2, beta2 = 0.1),
  Setting_2 = c(beta0 = 1.0, beta1 = 0.3, beta2 = -0.2),
  Setting_3 = c(beta0 = 1.5, beta1 = 0.5, beta2 = 0.4),
  Setting_4 = c(beta0 = 2.0, beta1 = 0.7, beta2 = -0.3)
)

# SAEM diagnostic controls. These are for code checking, not final inference.
SAEM_CTRL <- list(
  burn_in = 20,
  max_iter = 180,
  tol = 2e-3,
  stable_required = 8,
  gamma_exponent = 0.80,
  gamma_offset = 10,
  window = 10
)

# Parameter bounds. log(kappa) is estimated to keep kappa positive.
LOWER <- c(-20, -10, -10, -0.95, log(0.05))
UPPER <- c( 20,  10,  10,  0.95, log(1e4))

RAW_OUT <- "NB_SAEM_FULL_Raw_B50.csv"
SUMMARY_OUT <- "NB_SAEM_FULL_Summary_B50.csv"
TRACE_OUT <- "NB_SAEM_FULL_Traces_B50.csv"
FAIL_OUT <- "NB_SAEM_FULL_Failures_B50.csv"
# Remove the accidental spaces in the filenames:
RAW_OUT <- gsub(" ", "", RAW_OUT)
SUMMARY_OUT <- gsub(" ", "", SUMMARY_OUT)

############################
# 2. DATA GENERATION
############################

generate_nb_data <- function(n, beta, phi, kappa, burn = 200) {
  N <- n + burn
  X1 <- rnorm(N)
  X2 <- rnorm(N)
  Y <- numeric(N)

  eta1 <- beta["beta0"] + beta["beta1"] * X1[1] +
    beta["beta2"] * X2[1]
  mu1 <- exp(eta1)
  Y[1] <- rnbinom(1, size = kappa, mu = mu1)

  for (t in 2:N) {
    eta <- beta["beta0"] + beta["beta1"] * X1[t] +
      beta["beta2"] * X2[t] + phi * log1p(Y[t - 1])
    mu <- exp(eta)
    Y[t] <- rnbinom(1, size = kappa, mu = mu)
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
  beta <- theta[1:3]
  phi <- theta[4]
  kappa <- exp(theta[5])

  for (t in miss) {
    if (t == 1) {
      eta <- beta[1] + beta[2] * data$X1[t] +
        beta[3] * data$X2[t]
    } else {
      eta <- beta[1] + beta[2] * data$X1[t] +
        beta[3] * data$X2[t] + phi * log1p(Y[t - 1])
    }
    Y[t] <- rnbinom(1, size = kappa, mu = exp(eta))
  }
  Y
}

############################
# 4. GIBBS UPDATE FOR MISSING COUNTS
############################

sample_missing_values <- function(Y, data, missing_index,
                                  theta, M) {
  beta <- theta[1:3]
  phi <- theta[4]
  kappa <- exp(theta[5])
  n <- nrow(data)
  candidates <- 0:M
  boundary_hits <- 0L

  for (t in missing_index) {
    # Contribution from p(Y_t | Y_(t-1), X_t)
    if (t == 1) {
      eta1 <- beta[1] + beta[2] * data$X1[t] +
        beta[3] * data$X2[t]
    } else {
      eta1 <- beta[1] + beta[2] * data$X1[t] +
        beta[3] * data$X2[t] + phi * log1p(Y[t - 1])
    }

    mu1 <- exp(eta1)
    log_w <- dnbinom(candidates, size = kappa,
                     mu = mu1, log = TRUE)

    # Contribution from p(Y_(t+1) | Y_t), if t < n.
    # Y[t+1] may be observed or currently imputed.
    if (t < n && !is.na(Y[t + 1])) {
      eta2 <- beta[1] + beta[2] * data$X1[t + 1] +
        beta[3] * data$X2[t + 1] + phi * log1p(candidates)
      mu2 <- exp(eta2)
      log_w <- log_w + dnbinom(
        Y[t + 1], size = kappa, mu = mu2, log = TRUE
      )
    }

    log_w <- log_w - max(log_w)
    prob <- exp(log_w)
    prob <- prob / sum(prob)

    new_value <- sample(candidates, size = 1, prob = prob)
    if (new_value == M) boundary_hits <- boundary_hits + 1L
    Y[t] <- new_value
  }

  list(Y = Y, boundary_hits = boundary_hits)
}

############################
# 5. COMPLETE-DATA LOG-LIKELIHOOD
############################

complete_loglik_nb <- function(theta, Y, X1, X2) {
  if (anyNA(Y)) return(-Inf)

  beta <- theta[1:3]
  phi <- theta[4]
  kappa <- exp(theta[5])

  eta1 <- beta[1] + beta[2] * X1[1] + beta[3] * X2[1]
  if (!is.finite(eta1) || eta1 > 700 || eta1 < -700) return(-Inf)

  ll1 <- dnbinom(Y[1], size = kappa, mu = exp(eta1), log = TRUE)

  if (length(Y) >= 2) {
    idx <- 2:length(Y)
    eta <- beta[1] + beta[2] * X1[idx] + beta[3] * X2[idx] +
      phi * log1p(Y[idx - 1])

    if (any(!is.finite(eta)) || any(eta > 700) || any(eta < -700)) {
      return(-Inf)
    }

    ll2 <- sum(dnbinom(Y[idx], size = kappa,
                       mu = exp(eta), log = TRUE))
  } else {
    ll2 <- 0
  }

  ll1 + ll2
}

############################
# 6. SAEM FIT
############################

# SAEM approximation:
# At each iteration, draw one latent complete response sequence using
# a Gibbs transition. Update the running approximation of the
# complete-data log-likelihood with a Robbins-Monro step size:
# Q_k(theta) = (1-gamma_k) Q_(k-1)(theta) + gamma_k l_c(theta; Y^(k)).
# The M-step maximizes this weighted empirical approximation.

fit_saem_nb <- function(data_missing, burn_in, max_iter, tol,
                        stable_required, gamma_exponent = 0.80,
                        gamma_offset = 10, window = 10) {
  miss <- which(is.na(data_missing$Y))
  if (length(miss) == 0) stop("No missing responses in this dataset.")

  theta <- c(1, 0.2, 0.1, 0.2, log(5))
  Y_chain <- initial_imputation(data_missing, theta)

  max_obs <- max(data_missing$Y, na.rm = TRUE)
  max_eta <- theta[1] +
    abs(theta[2]) * max(abs(data_missing$X1)) +
    abs(theta[3]) * max(abs(data_missing$X2)) +
    abs(theta[4]) * log1p(max_obs)
  max_mu <- exp(min(max_eta, 25))
  q_support <- suppressWarnings(as.numeric(
    qnbinom(0.9999, size = exp(theta[5]), mu = max_mu)
  ))
  if (!is.finite(q_support)) q_support <- 500
  M <- as.integer(min(1500, max(250, ceiling(q_support),
                  ceiling(max_obs + 10 * sqrt(max_obs + 1) + 100))))

  # Burn in the latent-data Markov chain once.
  total_boundary_hits <- 0L
  for (j in seq_len(burn_in)) {
    upd <- sample_missing_values(Y_chain, data_missing, miss, theta, M)
    Y_chain <- upd$Y
    total_boundary_hits <- total_boundary_hits + upd$boundary_hits
  }

  # Store the SA approximation as weighted completed datasets.
  completed_history <- list()
  history_weights <- numeric(0)
  trace <- data.frame()
  optimizer_codes <- integer(0)
  stable_count <- 0L
  trace_parameters <- matrix(numeric(0), ncol = 5)
  converged <- FALSE
  final_difference <- Inf

  for (iteration in seq_len(max_iter)) {
    # One Gibbs transition per SAEM iteration.
    upd <- sample_missing_values(Y_chain, data_missing, miss, theta, M)
    Y_chain <- upd$Y
    iter_boundary_hits <- upd$boundary_hits
    total_boundary_hits <- total_boundary_hits + iter_boundary_hits

    # Robbins-Monro step size decreases toward zero; no positive floor.
    gamma_k <- (iteration + gamma_offset)^(-gamma_exponent)
    gamma_k <- min(0.5, gamma_k)  # no positive floor: gamma_k -> 0

    if (length(history_weights) > 0) {
      history_weights <- (1 - gamma_k) * history_weights
    }
    completed_history[[iteration]] <- Y_chain
    history_weights <- c(history_weights, gamma_k)
    history_weights <- history_weights / sum(history_weights)

    # Weighted approximate complete-data log-likelihood.
    Q_function <- function(par) {
      ll <- vapply(seq_along(completed_history), function(j) {
        complete_loglik_nb(
          par, completed_history[[j]],
          data_missing$X1, data_missing$X2
        )
      }, numeric(1))
      if (any(!is.finite(ll))) return(1e100)
      -sum(history_weights * ll)
    }

    opt <- optim(
      par = theta, fn = Q_function,
      method = "L-BFGS-B", lower = LOWER, upper = UPPER,
      control = list(maxit = 150, factr = 1e8)
    )
    optimizer_codes <- c(optimizer_codes, as.integer(opt$convergence))
    if (!is.finite(opt$value) || any(!is.finite(opt$par))) {
      stop("SAEM M-step returned non-finite estimates.")
    }

    theta_new <- opt$par
    # Store this iteration before calculating moving-window averages.
    # Without this line, the convergence check indexes an empty matrix
    # and produces "subscript out of bounds".
    trace_parameters <- rbind(trace_parameters, theta_new)

    # SAEM convergence is assessed using the smoothed parameter sequence.
    final_difference <- max(abs(theta_new - theta))

    # Assess stability using adjacent moving-window averages rather than
    # one noisy SAEM update. Scale each parameter to make the check comparable.
    window_difference <- Inf
    if (iteration >= 2L * window) {
      recent_idx <- (iteration - window + 1L):iteration
      previous_idx <- (iteration - 2L * window + 1L):(iteration - window)
      recent_mean <- colMeans(as.matrix(trace_parameters[recent_idx, , drop = FALSE]))
      previous_mean <- colMeans(as.matrix(trace_parameters[previous_idx, , drop = FALSE]))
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
      kappa = exp(theta_new[5]),
      Max_Parameter_Change = final_difference,
      Window_Relative_Difference = window_difference,
      Approx_Q = -opt$value,
      Optimizer_Convergence = as.integer(opt$convergence),
      Boundary_Hits = iter_boundary_hits,
      Stable_Iterations = stable_count
    ))

    theta <- theta_new

    if (stable_count >= stable_required) {
      converged <- TRUE
      break
    }
  }

  estimates <- c(
    setNames(as.numeric(theta[1:4]),
             c("beta0", "beta1", "beta2", "phi")),
    kappa = as.numeric(exp(theta[5]))
  )

  list(
    estimates = estimates,
    iterations = nrow(trace),
    SAEM_converged = converged,
    final_difference = final_difference,
    optimizer_codes = optimizer_codes,
    optimizer_all_success = all(optimizer_codes == 0L),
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
  Kappa_True = kappa_values,
  stringsAsFactors = FALSE
)

# Stable scenario IDs are assigned before selecting test scenarios.
scenario_grid$Scenario_ID <- seq_len(nrow(scenario_grid))

# Use the complete factorial scenario grid (4 x 3 x 4 x 3 x 1 = 144).
# No scenario filtering is applied.

############################
# 8. RESUME SUPPORT
############################

# Resume support: completed replications are retained and skipped.
if (file.exists(RAW_OUT)) {
  raw_results <- read.csv(RAW_OUT, stringsAsFactors = FALSE)
  message("Existing pilot results loaded; completed replications will be skipped.")
} else {
  raw_results <- data.frame()
}

is_completed <- function(sc, rep_id, raw_results) {
  if (nrow(raw_results) == 0) return(FALSE)
  any(
    raw_results$Setting == sc$Setting &
    raw_results$Phi_True == sc$Phi_True &
    raw_results$N == sc$N &
    raw_results$Missing_Rate == sc$Missing_Rate &
    raw_results$Kappa_True == sc$Kappa_True &
    raw_results$Replication == rep_id
  )
}

# Complete-data MLE comparator: helps separate sampling variability
# from the effect of missingness / SAEM estimation.
fit_complete_nb <- function(data_complete) {
  optim(
    par = c(1, 0.2, 0.1, 0.2, log(5)),
    fn = function(par) -complete_loglik_nb(
      par, data_complete$Y, data_complete$X1, data_complete$X2
    ),
    method = "L-BFGS-B", lower = LOWER, upper = UPPER,
    control = list(maxit = 300, factr = 1e7)
  )
}

############################
# 9. RUN SIMULATION
############################

START_TIME <- Sys.time()
total_jobs <- nrow(scenario_grid) * B
job_counter <- 0L
cat("Full scenarios:", nrow(scenario_grid),
    "| Replications per scenario:", B,
    "| Total target fits:", total_jobs, "\\n")

for (s in seq_len(nrow(scenario_grid))) {
  sc <- scenario_grid[s, ]
  beta_true <- beta_settings[[sc$Setting]]

  for (b in seq_len(B)) {
    job_counter <- job_counter + 1L

    if (is_completed(sc, b, raw_results)) next

    cat("\nScenario", s, "of", nrow(scenario_grid),
        "| Replication", b, "of", B,
        "| Completed raw rows:", nrow(raw_results), "\n")

    # Reproducible seed for each scenario and replication.
    scenario_id <- sc$Scenario_ID
    set.seed(
      12345 + b + sc$N * 1000 +
        round(sc$Missing_Rate * 10000) +
        round(sc$Phi_True * 10000) +
        round(sc$Kappa_True * 100) +
        scenario_id * 1000000
    )

    dat <- generate_nb_data(
      n = sc$N,
      beta = beta_true,
      phi = sc$Phi_True,
      kappa = sc$Kappa_True
    )
    complete_fit <- fit_complete_nb(dat)
    dat_missing <- introduce_missing(dat, sc$Missing_Rate)

    fit <- tryCatch(
      fit_saem_nb(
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
          Phi_True = sc$Phi_True, Kappa_True = sc$Kappa_True,
          Replication = b, Error = msg,
          stringsAsFactors = FALSE
        )
        write.table(fail_row, FAIL_OUT, sep = ",",
                    row.names = FALSE, col.names = !file.exists(FAIL_OUT),
                    append = file.exists(FAIL_OUT), qmethod = "double")
        NULL
      }
    )

    if (is.null(fit)) next

    est <- fit$estimates
    raw_row <- data.frame(
      Method = "NB-SAEM",
      Setting = sc$Setting,
      N = sc$N,
      Missing_Rate = sc$Missing_Rate,
      Phi_True = sc$Phi_True,
      Kappa_True = sc$Kappa_True,
      Replication = b,
      beta0 = unname(est["beta0"]),
      beta1 = unname(est["beta1"]),
      beta2 = unname(est["beta2"]),
      phi = unname(est["phi"]),
      kappa = unname(est["kappa"]),
      Complete_beta0 = complete_fit$par[1],
      Complete_beta1 = complete_fit$par[2],
      Complete_beta2 = complete_fit$par[3],
      Complete_phi = complete_fit$par[4],
      Complete_kappa = exp(complete_fit$par[5]),
      Complete_MLE_Convergence = complete_fit$convergence,
      Iterations = fit$iterations,
      SAEM_Converged = fit$SAEM_converged,
      Final_Difference = fit$final_difference,
      Optimizer_All_Success = fit$optimizer_all_success,
      Optimizer_Failure_Count = sum(fit$optimizer_codes != 0L),
      Truncation_M = fit$truncation_M,
      Gibbs_Boundary_Hits = fit$total_boundary_hits,
      stringsAsFactors = FALSE
    )

    raw_results <- rbind(raw_results, raw_row)

    # Append checkpoint immediately; this is much faster than rewriting
    # the entire growing file after every replication.
    write.table(raw_row, RAW_OUT, sep = ",",
                row.names = FALSE, col.names = !file.exists(RAW_OUT),
                append = file.exists(RAW_OUT), qmethod = "double")

    trace_to_save <- cbind(
      Setting = sc$Setting, N = sc$N,
      Missing_Rate = sc$Missing_Rate,
      Phi_True = sc$Phi_True, Kappa_True = sc$Kappa_True,
      Replication = b, fit$trace
    )
    write.table(trace_to_save, TRACE_OUT, sep = ",",
                row.names = FALSE, col.names = !file.exists(TRACE_OUT),
                append = file.exists(TRACE_OUT), qmethod = "double")

    cat("  Estimates:",
        "beta0 =", round(est["beta0"], 4),
        "beta1 =", round(est["beta1"], 4),
        "beta2 =", round(est["beta2"], 4),
        "phi =", round(est["phi"], 4),
        "kappa =", round(est["kappa"], 4), "\n")
    cat("  SAEM converged:", fit$SAEM_converged,
        "| iterations:", fit$iterations,
        "| boundary hits:", fit$total_boundary_hits, "\n")
  }
}

END_TIME <- Sys.time()
cat("\nElapsed time (minutes):",
    as.numeric(difftime(END_TIME, START_TIME, units = "mins")), "\n")

############################
# 10. SUMMARY: BIAS, MSE, RMSE
############################

if (nrow(raw_results) > 0) {
  parameter_map <- data.frame(
    Parameter = c("beta0", "beta1", "beta2", "phi", "kappa"),
    stringsAsFactors = FALSE
  )

  summary_list <- list()
  group_cols <- c("Method", "Setting", "N", "Missing_Rate",
                  "Phi_True", "Kappa_True")

  group_key <- do.call(
    interaction,
    c(raw_results[group_cols],
      list(drop = TRUE, lex.order = TRUE))
  )
  groups <- split(raw_results, group_key)

  out_index <- 1L
  for (g in groups) {
    for (p in parameter_map$Parameter) {
      true_value <- if (p == "beta0") beta_settings[[g$Setting[1]]]["beta0"] else
        if (p == "beta1") beta_settings[[g$Setting[1]]]["beta1"] else
          if (p == "beta2") beta_settings[[g$Setting[1]]]["beta2"] else
            if (p == "phi") g$Phi_True[1] else g$Kappa_True[1]

      vals <- g[[p]]
      vals <- vals[is.finite(vals)]
      if (length(vals) == 0) next

      bias <- mean(vals - true_value)
      mse <- mean((vals - true_value)^2)

      summary_list[[out_index]] <- data.frame(
        Method = g$Method[1],
        Parameter = p,
        Setting = g$Setting[1],
        N = g$N[1],
        Missing_Rate = g$Missing_Rate[1],
        Phi_True = g$Phi_True[1],
        Kappa_True = g$Kappa_True[1],
        Valid_Replications = length(vals),
        Bias = bias,
        Relative_Bias = if (true_value == 0) NA_real_ else bias / true_value,
        MSE = mse,
        RMSE = sqrt(mse),
        SAEM_Converged_Replications = sum(g$SAEM_Converged, na.rm = TRUE),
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
  cat("NB-SAEM SETTING 1 N=300 DISPERSION DIAGNOSTIC FINISHED / PAUSED SAFELY\n")
  cat("Raw estimates:", RAW_OUT, "\n")
  cat("Summary results:", SUMMARY_OUT, "\n")
  cat("Iteration traces:", TRACE_OUT, "\n")
  cat("Raw replications saved:", nrow(raw_results), "\n")
  cat("Target replications:", total_jobs, "\n")
  cat("Remaining replications:", max(0, total_jobs - nrow(raw_results)), "\n")
  cat("============================================\n")
} else {
  warning("No successful SAEM fits were available for summarizing.")
}

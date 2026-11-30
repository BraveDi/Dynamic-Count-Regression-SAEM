###############################################################################
# DYNAMIC POISSON REGRESSION WITH MISSING RESPONSES
# Stochastic Approximation EM (SAEM) with a Gibbs sampler for latent counts
#
# Model:
#   Y_t | Y_{t-1}, X_t ~ Poisson(mu_t)
#   log(mu_t) = beta0 + beta1*X1_t + ... + beta6*X6_t
#                         + phi*log(1 + Y_{t-1})
#
# Missing Y_t values are treated as latent variables. Their conditional
# distributions are sampled using single-site Gibbs updates conditional on
# their observed neighbours. SAEM updates the expected complete-data
# sufficient statistics, followed by maximization of the resulting Q function.
#
# IMPORTANT:
# - This is SAEM, not direct observed-data BFGS.
# - Y[1] is retained as the initial condition and is not made missing.
# - The likelihood/IC values across different missingness rates are descriptive
#   and should NOT be interpreted as a conventional same-data model ranking.
# - The finite latent-count support is 0,...,M. Check the truncation diagnostic.
###############################################################################

rm(list = ls())
graphics.off()

# ------------------------------ USER SETTINGS -------------------------------
DATA_FILE <- "Final DATA.csv"
OUTPUT_DIR <- "Final_DATA_Dynamic_Poisson_SAEM_Results"

SEED <- 12345
MISSING_RATES <- c(0.00, 0.05, 0.10, 0.20)

# SAEM controls. For a first test, reduce N_ITER to 300 and BURN_IN to 100.
N_ITER <- 1200
BURN_IN <- 300
GAMMA_POWER <- 0.70
GIBBS_SWEEPS <- 3
INITIAL_GIBBS_SWEEPS <- 100

# State-space upper bound: M = max(observed Y) + TRUNCATION_EXTRA.
# Increase this if the reported tail probability is not small.
TRUNCATION_EXTRA <- 50

# Reproducibility and numerical controls
OPTIM_MAXIT <- 150
EPS <- 1e-10

# ------------------------------- PACKAGES -----------------------------------
required_packages <- c("ggplot2")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}
suppressPackageStartupMessages(library(ggplot2))

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)

# ------------------------------ LOAD DATA ------------------------------------
if (!file.exists(DATA_FILE)) {
  stop(
    "Cannot find '", DATA_FILE, "'. Put Final DATA.csv in the current ",
    "working directory or change DATA_FILE to its full path."
  )
}

dat <- read.csv(DATA_FILE, check.names = FALSE)
if (ncol(dat) < 7) {
  stop("Final DATA.csv must contain at least 7 columns: Y and X1,...,X6.")
}

raw <- dat[, 1:7]
names(raw) <- c("Y", paste0("X", 1:6))

Y_original <- suppressWarnings(as.numeric(raw$Y))
X_raw <- as.data.frame(lapply(raw[paste0("X", 1:6)], function(z)
  suppressWarnings(as.numeric(as.character(z)))))

if (anyNA(Y_original) || any(!is.finite(Y_original))) {
  stop("The response column (column 1) must contain complete finite counts.")
}
if (any(Y_original < 0) || any(abs(Y_original - round(Y_original)) > 1e-8)) {
  stop("The response column must contain non-negative integer counts.")
}
if (anyNA(X_raw) || any(!is.finite(as.matrix(X_raw)))) {
  stop("The six covariates must be complete and finite.")
}
if (nrow(raw) < 20) stop("The dataset is too short for this analysis.")

# Standardize covariates once, before generating missingness patterns.
X_scaled <- as.data.frame(scale(X_raw))
if (any(!is.finite(as.matrix(X_scaled)))) {
  stop("At least one covariate has zero variance; remove or revise it.")
}
X <- as.matrix(X_scaled)
n <- length(Y_original)
p <- ncol(X)

# -------------------------- HELPER FUNCTIONS --------------------------------
softmax_log <- function(logw) {
  m <- max(logw)
  if (!is.finite(m)) stop("All conditional log probabilities are non-finite.")
  w <- exp(logw - m)
  sw <- sum(w)
  if (!is.finite(sw) || sw <= 0) stop("Could not normalize Gibbs probabilities.")
  w / sw
}

safe_lambda <- function(eta) {
  # Prevent numerical overflow only; this does not change ordinary-range values.
  exp(pmin(eta, 30))
}

make_missing_data <- function(y, rate, seed) {
  set.seed(seed)
  y_mis <- y
  miss <- rep(FALSE, length(y))
  if (rate > 0) {
    candidates <- 2:length(y)   # preserve Y[1] as initial condition
    n_miss <- min(length(candidates), round(rate * length(y)))
    if (n_miss > 0) {
      chosen <- sample(candidates, n_miss, replace = FALSE)
      miss[chosen] <- TRUE
      y_mis[chosen] <- NA_real_
    }
  }
  list(y = y_mis, missing = miss)
}

initial_theta <- function(y_obs, X) {
  # Fit a simple complete-case dynamic Poisson GLM for starting values.
  n <- length(y_obs)
  idx <- which(!is.na(y_obs[-1]) & !is.na(y_obs[-n]))
  if (length(idx) > ncol(X) + 5) {
    yy <- y_obs[idx + 1]
    xx <- X[idx + 1, , drop = FALSE]
    lag <- log1p(y_obs[idx])
    dd <- data.frame(yy = yy, xx, lag = lag)
    names(dd) <- c("yy", paste0("x", seq_len(ncol(X))), "lag")
    fit <- try(glm(
      yy ~ . - 1 + 1, data = dd, family = poisson(),
      control = glm.control(maxit = 100)
    ), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      cf <- coef(fit)
      th <- rep(0, ncol(X) + 2)
      th[1] <- if ("(Intercept)" %in% names(cf)) cf["(Intercept)"] else log(mean(y_obs, na.rm = TRUE) + 0.1)
      for (j in seq_len(ncol(X))) {
        nm <- paste0("x", j)
        if (nm %in% names(cf)) th[j + 1] <- cf[nm]
      }
      if ("lag" %in% names(cf)) th[length(th)] <- cf["lag"]
      th[!is.finite(th)] <- 0
      return(th)
    }
  }
  c(log(mean(y_obs, na.rm = TRUE) + 0.1), rep(0, ncol(X)), 0.10)
}

eta_at <- function(theta, xrow, previous_y) {
  as.numeric(theta[1] + sum(xrow * theta[2:(ncol(X) + 1)]) +
               theta[length(theta)] * log1p(previous_y))
}

complete_loglik <- function(y, X, theta) {
  eta <- theta[1] +
    as.numeric(X %*% theta[2:(ncol(X) + 1)]) +
    theta[length(theta)] * log1p(y[-length(y)])
  mu <- safe_lambda(eta)
  sum(dpois(y[-1], lambda = mu, log = TRUE))
}

# One systematic Gibbs sweep over all missing response positions.
gibbs_sweep <- function(y, missing, X, theta, M) {
  miss_idx <- which(missing)
  if (length(miss_idx) == 0) return(y)
  for (tt in sample(miss_idx)) {
    prev <- y[tt - 1]
    eta_prev <- theta[1] +
      sum(X[tt, ] * theta[2:(ncol(X) + 1)]) +
      theta[length(theta)] * log1p(prev)
    lam_left <- safe_lambda(eta_prev)

    candidates <- 0:M
    logw <- dpois(candidates, lambda = lam_left, log = TRUE)

    # Include the transition from current Y_t to Y_{t+1}, if present.
    if (tt < length(y)) {
      eta_right <- theta[1] +
        sum(X[tt + 1, ] * theta[2:(ncol(X) + 1)]) +
        theta[length(theta)] * log1p(candidates)
      lam_right <- safe_lambda(eta_right)
      logw <- logw + dpois(y[tt + 1], lambda = lam_right, log = TRUE)
    }
    pr <- softmax_log(logw)
    y[tt] <- sample(candidates, size = 1, prob = pr)
  }
  y
}

# Initialize missing counts recursively from the current parameter values.
initialize_latent <- function(y_obs, missing, X, theta, M) {
  y <- y_obs
  for (tt in which(missing)) {
    prev <- y[tt - 1]
    eta <- theta[1] +
      sum(X[tt, ] * theta[2:(ncol(X) + 1)]) +
      theta[length(theta)] * log1p(prev)
    y[tt] <- min(M, max(0, round(safe_lambda(eta))))
  }
  as.numeric(y)
}

# SA sufficient statistics:
# A[t,s] = SA estimate of P(Y_{t-1}=s | observed data)
# B[t,s] = SA estimate of E[Y_t * I(Y_{t-1}=s) | observed data]
# They define the SA approximation to the complete-data Q function.
update_sa_stats <- function(A, B, y, gamma, M) {
  S <- M + 1
  At <- matrix(0, nrow = length(y) - 1, ncol = S)
  Bt <- matrix(0, nrow = length(y) - 1, ncol = S)
  prev <- as.integer(y[-length(y)])
  curr <- as.numeric(y[-1])
  if (any(prev < 0 | prev > M)) stop("Sampled latent state outside support.")
  rr <- seq_along(prev)
  cc <- prev + 1L
  At[cbind(rr, cc)] <- 1
  Bt[cbind(rr, cc)] <- curr
  if (is.null(A)) return(list(A = At, B = Bt))
  list(A = (1 - gamma) * A + gamma * At,
       B = (1 - gamma) * B + gamma * Bt)
}

# Maximize the SA Q function with a numerical gradient supplied analytically.
maximize_sa_Q <- function(theta_start, A, B, X, M) {
  S <- M + 1
  states_log <- log1p(0:M)
  base <- cbind(1, X[-1, , drop = FALSE])
  objective <- function(th) {
    eta0 <- as.numeric(base %*% th[seq_len(ncol(base))])
    eta <- outer(eta0, rep(1, S)) +
      outer(rep(th[length(th)], length(eta0)), states_log)
    eta <- pmin(eta, 30)
    val <- B * eta - A * exp(eta)
    -sum(val)
  }
  gradient <- function(th) {
    eta0 <- as.numeric(base %*% th[seq_len(ncol(base))])
    eta <- outer(eta0, rep(1, S)) +
      outer(rep(th[length(th)], length(eta0)), states_log)
    eta <- pmin(eta, 30)
    R <- B - A * exp(eta)
    g <- numeric(length(th))
    for (j in seq_len(ncol(base))) {
      g[j] <- -sum(R * base[, j])
    }
    g[length(th)] <- -sum(R * rep(states_log, each = nrow(R)))
    g
  }
  fit <- optim(
    par = theta_start, fn = objective, gr = gradient,
    method = "L-BFGS-B",
    lower = rep(-8, length(theta_start)),
    upper = rep(8, length(theta_start)),
    control = list(maxit = OPTIM_MAXIT, factr = 1e7)
  )
  if (!is.finite(fit$value)) stop("SAEM M-step failed: non-finite objective.")
  fit$par
}

# Approximate observed-data log-likelihood using forward recursion.
# This is for reporting only; the SAEM estimates are not obtained by this step.
observed_loglik <- function(y_obs, X, theta, M) {
  S <- M + 1
  states <- 0:M
  # Y1 is fixed and observed.
  if (is.na(y_obs[1])) stop("Y[1] must be observed.")
  alpha <- rep(0, S)
  alpha[as.integer(y_obs[1]) + 1L] <- 1
  loglik <- 0
  for (tt in 2:length(y_obs)) {
    eta <- theta[1] +
      sum(X[tt, ] * theta[2:(ncol(X) + 1)]) +
      theta[length(theta)] * log1p(states)
    lam <- safe_lambda(eta)
    # Transition matrix rows index the previous count and columns the
    # current count: trans[s, y+1] = P(Y_t=y | Y_{t-1}=s).
    trans <- matrix(0, nrow = S, ncol = S)
    for (s in seq_len(S)) trans[s, ] <- dpois(states, lambda = lam[s])
    pred <- as.numeric(alpha %*% trans)
    if (!is.na(y_obs[tt])) {
      pred[-(as.integer(y_obs[tt]) + 1L)] <- 0
    }
    sc <- sum(pred)
    if (!is.finite(sc) || sc <= 0) return(NA_real_)
    loglik <- loglik + log(sc)
    alpha <- pred / sc
  }
  loglik
}

# Standard errors from the observed-data likelihood Hessian are not produced
# here because the exact Hessian is costly and may be unstable. SAEM trace-based
# uncertainty is not a substitute for a valid asymptotic covariance estimate.

# ------------------------------- SAEM FIT ------------------------------------
fit_saem <- function(y_obs, missing, X, rate, rate_index) {
  cat("\n------------------------------------------------------------\n")
  cat("SAEM fit for missing rate:", rate, "\n")
  cat("Missing observations:", sum(missing), "of", length(y_obs), "\n")

  M <- max(c(Y_original, y_obs[!is.na(y_obs)]), na.rm = TRUE) +
    TRUNCATION_EXTRA
  M <- max(M, max(y_obs, na.rm = TRUE) + 20)
  if (M > 1000) warning("Large state support M=", M, "; SAEM may be slow.")

  theta <- initial_theta(y_obs, X)
  y_latent <- initialize_latent(y_obs, missing, X, theta, M)

  # Allow the Gibbs chain to approach its conditional distribution.
  if (any(missing)) {
    for (s in seq_len(INITIAL_GIBBS_SWEEPS)) {
      y_latent <- gibbs_sweep(y_latent, missing, X, theta, M)
    }
  }

  A <- NULL
  B <- NULL
  trace <- data.frame(
    iteration = seq_len(N_ITER),
    loglik_complete = NA_real_,
    beta0 = NA_real_,
    beta1 = NA_real_, beta2 = NA_real_, beta3 = NA_real_,
    beta4 = NA_real_, beta5 = NA_real_, beta6 = NA_real_,
    phi = NA_real_, gamma = NA_real_
  )

  for (k in seq_len(N_ITER)) {
    if (any(missing)) {
      for (sw in seq_len(GIBBS_SWEEPS)) {
        y_latent <- gibbs_sweep(y_latent, missing, X, theta, M)
      }
    }

    if (k <= BURN_IN) {
      gamma <- 1
    } else {
      gamma <- (k - BURN_IN)^(-GAMMA_POWER)
    }

    st <- update_sa_stats(A, B, y_latent, gamma, M)
    A <- st$A
    B <- st$B

    theta <- maximize_sa_Q(theta, A, B, X, M)

    trace$loglik_complete[k] <- complete_loglik(y_latent, X, theta)
    trace[k, c("beta0", paste0("beta", 1:6), "phi")] <- theta
    trace$gamma[k] <- gamma

    if (k %% 100 == 0) {
      cat("Iteration", k, "/", N_ITER,
          "| complete logLik =", round(trace$loglik_complete[k], 3),
          "| phi =", round(theta[length(theta)], 4), "\n")
    }
  }

  # Use the final SAEM estimate. A late-iteration average can be considered
  # in sensitivity analysis, but the reported point estimate is the final one.
  names(theta) <- c("beta0", paste0("beta", 1:6), "phi")

  # Tail diagnostic at the largest fitted conditional mean over state support.
  eta_max <- theta["beta0"] +
    max(as.numeric(X %*% theta[paste0("beta", 1:6)])) +
    theta["phi"] * log1p(M)
  lambda_max <- safe_lambda(eta_max)
  tail_at_M <- ppois(M, lambda_max, lower.tail = FALSE)

  ll_obs <- observed_loglik(y_obs, X, theta, M)
  kpar <- length(theta)
  n_obs_trans <- sum(!is.na(y_obs[-1]))
  AIC <- if (is.finite(ll_obs)) -2 * ll_obs + 2 * kpar else NA_real_
  BIC <- if (is.finite(ll_obs)) -2 * ll_obs + log(max(n_obs_trans, 1)) * kpar else NA_real_
  HQIC <- if (is.finite(ll_obs)) -2 * ll_obs +
    2 * log(log(max(n_obs_trans, 3))) * kpar else NA_real_

  # One-step conditional means based on observed previous count where possible;
  # for hidden previous counts use the final sampled latent path.
  eta_pred <- theta["beta0"] +
    as.numeric(X %*% theta[paste0("beta", 1:6)]) +
    theta["phi"] * log1p(c(y_latent[1], y_latent[-n]))
  pred <- safe_lambda(eta_pred)
  pred[1] <- NA_real_

  # Accuracy on artificially hidden values only.
  eval_idx <- which(missing)
  acc <- if (length(eval_idx) > 0) {
    err <- pred[eval_idx] - Y_original[eval_idx]
    data.frame(
      rate = rate, n_eval = length(eval_idx),
      RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)),
      ME = mean(err)
    )
  } else {
    # Complete-data reference: score all transitions t >= 2.
    err <- pred[-1] - Y_original[-1]
    data.frame(
      rate = rate, n_eval = length(err),
      RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)),
      ME = mean(err)
    )
  }

  list(
    rate = rate, y_obs = y_obs, missing = missing, y_latent = y_latent,
    theta = theta, trace = trace, M = M,
    logLik = ll_obs, AIC = AIC, BIC = BIC, HQIC = HQIC,
    tail_at_M = tail_at_M, pred = pred, accuracy = acc,
    final_complete_logLik = complete_loglik(y_latent, X, theta)
  )
}

# --------------------------- FIT ALL MISSING RATES ----------------------------
fits <- vector("list", length(MISSING_RATES))
names(fits) <- paste0("rate_", MISSING_RATES)

for (i in seq_along(MISSING_RATES)) {
  rate <- MISSING_RATES[i]
  md <- make_missing_data(Y_original, rate, SEED + i * 100)
  fits[[i]] <- fit_saem(md$y, md$missing, X, rate, i)
  saveRDS(fits[[i]], file.path(
    OUTPUT_DIR, paste0("SAEM_fit_missing_", round(100 * rate), "pct.rds")
  ))
}

# ----------------------------- OUTPUT TABLES ---------------------------------
ic_table <- do.call(rbind, lapply(fits, function(f) {
  data.frame(
    Missing_Rate = f$rate, Observed_LogLik = f$logLik,
    AIC = f$AIC, BIC = f$BIC, HQIC = f$HQIC,
    Tail_Probability_at_M = f$tail_at_M
  )
}))

parameter_table <- do.call(rbind, lapply(fits, function(f) {
  data.frame(
    Missing_Rate = f$rate,
    Parameter = names(f$theta),
    Estimate = as.numeric(f$theta)
  )
}))

accuracy_table <- do.call(rbind, lapply(fits, function(f) f$accuracy))

prediction_table <- do.call(rbind, lapply(fits, function(f) {
  data.frame(
    Time = seq_len(n), Observed = Y_original,
    Observed_With_Missing = f$y_obs,
    Imputed = ifelse(f$missing, f$y_latent, NA_real_),
    Predicted_Mean = f$pred,
    Artificially_Missing = f$missing,
    Missing_Rate = f$rate
  )
}))

write.csv(ic_table, file.path(OUTPUT_DIR, "SAEM_Information_Criteria.csv"), row.names = FALSE)
write.csv(parameter_table, file.path(OUTPUT_DIR, "SAEM_Parameter_Estimates.csv"), row.names = FALSE)
write.csv(accuracy_table, file.path(OUTPUT_DIR, "SAEM_Prediction_Accuracy.csv"), row.names = FALSE)
write.csv(prediction_table, file.path(OUTPUT_DIR, "SAEM_Predictions_All_Rates.csv"), row.names = FALSE)

# ------------------------------ FIGURES --------------------------------------
rate_labels <- paste0(100 * MISSING_RATES, "%")
rate_cols <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
names(rate_cols) <- rate_labels

save_plot <- function(plot, filename, width = 10, height = 6, dpi = 300) {
  ggsave(
    filename = file.path(OUTPUT_DIR, filename),
    plot = plot, width = width, height = height, dpi = dpi,
    units = "in", bg = "white"
  )
}

# Figure 1: observed-data information criteria by missingness rate.
ic_long <- reshape(
  ic_table[, c("Missing_Rate", "AIC", "BIC", "HQIC")],
  varying = c("AIC", "BIC", "HQIC"),
  v.names = "Value", timevar = "Criterion",
  times = c("AIC", "BIC", "HQIC"), direction = "long"
)
ic_long$Missing_Rate <- factor(
  paste0(100 * ic_long$Missing_Rate, "%"), levels = rate_labels
)
fig1 <- ggplot(ic_long, aes(Missing_Rate, Value, group = Criterion, colour = Criterion)) +
  geom_line(linewidth = 0.8, na.rm = TRUE) +
  geom_point(size = 2.8, na.rm = TRUE) +
  facet_wrap(~Criterion, scales = "free_y", nrow = 1) +
  labs(title = "Observed-data information criteria across missingness rates",
       x = "Artificial missingness rate", y = "Criterion value") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(fig1, "Figure_1_Information_Criteria.png")

# Figure 2: SAEM coefficient estimates.
parameter_table$Missing_Rate <- factor(
  paste0(100 * parameter_table$Missing_Rate, "%"), levels = rate_labels
)
fig2 <- ggplot(parameter_table, aes(Missing_Rate, Estimate, group = Parameter,
                                    colour = Parameter)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.4) +
  facet_wrap(~Parameter, scales = "free_y", ncol = 4) +
  labs(title = "SAEM parameter estimates under different missingness rates",
       x = "Artificial missingness rate", y = "Estimate") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(fig2, "Figure_2_Parameter_Estimates.png", 11, 7)

# Figure 3: observed counts, predicted means, and imputed values at 20% missing.
plot_fit <- fits[[which.max(MISSING_RATES)]]
plot3_data <- data.frame(
  Time = seq_len(n), Observed = Y_original,
  Predicted = plot_fit$pred,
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
    "Observed" = "grey25",
    "One-step predicted mean" = "#0072B2",
    "SAEM imputed count" = "#D55E00"
  )) +
  labs(title = paste0("Observed, predicted, and imputed counts (",
                      100 * plot_fit$rate, "% missingness)"),
       x = "Time", y = "Count", colour = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
save_plot(fig3, "Figure_3_Observed_Predicted_Imputed.png", 11, 6)

# Figure 4: SAEM parameter traces for the 20% missingness fit.
trace_df <- do.call(rbind, lapply(seq_along(fits), function(i) {
  z <- fits[[i]]$trace
  z$Missing_Rate <- paste0(100 * fits[[i]]$rate, "%")
  z
}))
trace_long <- reshape(
  trace_df,
  varying = c("beta0", paste0("beta", 1:6), "phi"),
  v.names = "Estimate", timevar = "Parameter",
  times = c("beta0", paste0("beta", 1:6), "phi"),
  direction = "long"
)
trace_long <- subset(trace_long, Missing_Rate == paste0(100 * plot_fit$rate, "%"))
fig4 <- ggplot(trace_long, aes(iteration, Estimate)) +
  geom_line(colour = "#0072B2", linewidth = 0.45) +
  geom_vline(xintercept = BURN_IN, linetype = "dashed", colour = "#D55E00") +
  facet_wrap(~Parameter, scales = "free_y", ncol = 4) +
  labs(title = "SAEM parameter convergence traces",
       subtitle = "Dashed line marks the end of the initial burn-in phase",
       x = "SAEM iteration", y = "Parameter value") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
save_plot(fig4, "Figure_4_SAEM_Convergence_Traces.png", 11, 7)

# Figure 5: residual diagnostics for the complete-data reference fit.
# Pearson-type one-step residuals; these are diagnostic, not iid guarantees.
base_fit <- fits[[which.min(MISSING_RATES)]]
resid <- (Y_original[-1] - base_fit$pred[-1]) /
  sqrt(pmax(base_fit$pred[-1], EPS))
resid_df <- data.frame(
  Time = 2:n, Fitted = base_fit$pred[-1], Residual = resid
)
g_hist <- ggplot(resid_df, aes(Residual)) +
  geom_histogram(aes(y = after_stat(density)), bins = 25,
                 fill = "#0072B2", colour = "white") +
  stat_function(fun = dnorm, args = list(
    mean = mean(resid, na.rm = TRUE), sd = sd(resid, na.rm = TRUE)
  ), colour = "#D55E00", linewidth = 0.8) +
  labs(title = "Pearson residual distribution", x = "Pearson residual", y = "Density") +
  theme_minimal(base_size = 11)
g_qq <- ggplot(resid_df, aes(sample = Residual)) +
  stat_qq(size = 1.5) + stat_qq_line(colour = "#D55E00") +
  labs(title = "Normal Q-Q plot", x = "Theoretical quantiles",
       y = "Sample quantiles") + theme_minimal(base_size = 11)
g_rvf <- ggplot(resid_df, aes(Fitted, Residual)) +
  geom_point(alpha = 0.7, colour = "#0072B2") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_smooth(method = "loess", se = FALSE, colour = "#D55E00") +
  labs(title = "Residuals versus fitted", x = "Fitted mean",
       y = "Pearson residual") + theme_minimal(base_size = 11)
g_rvt <- ggplot(resid_df, aes(Time, Residual)) +
  geom_line(colour = "#0072B2", linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Residuals over time", x = "Time",
       y = "Pearson residual") + theme_minimal(base_size = 11)

# Save each diagnostic panel separately for publication layout flexibility.
save_plot(g_hist, "Figure_5a_Residual_Histogram.png", 7, 5)
save_plot(g_qq, "Figure_5b_Residual_QQ.png", 7, 5)
save_plot(g_rvf, "Figure_5c_Residuals_vs_Fitted.png", 7, 5)
save_plot(g_rvt, "Figure_5d_Residuals_over_Time.png", 7, 5)

# Figure 6: prediction accuracy at artificially missing values (0% is reference).
accuracy_table$Missing_Rate <- factor(
  paste0(100 * accuracy_table$rate, "%"), levels = rate_labels
)
acc_long <- reshape(
  accuracy_table[, c("Missing_Rate", "RMSE", "MAE", "ME")],
  varying = c("RMSE", "MAE", "ME"),
  v.names = "Value", timevar = "Metric",
  times = c("RMSE", "MAE", "ME"), direction = "long"
)
fig6 <- ggplot(acc_long, aes(Missing_Rate, Value, group = Metric, colour = Metric)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.8) +
  facet_wrap(~Metric, scales = "free_y", nrow = 1) +
  labs(title = "One-step prediction accuracy under missing responses",
       subtitle = "For positive missingness, metrics are evaluated at artificially hidden times; 0% is evaluated over all t >= 2",
       x = "Artificial missingness rate", y = "Error") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(fig6, "Figure_6_Prediction_Accuracy.png", 11, 5)

# --------------------- ADDITIONAL ALL-RATE COMPARISONS ----------------------
# The earlier figures compare criteria, coefficients, and accuracy. The figures
# below show fitted series, convergence, and residual diagnostics for EVERY rate.

all_pred_plot <- prediction_table
all_pred_plot$Missing_Rate <- factor(
  paste0(100 * all_pred_plot$Missing_Rate, "%"), levels = rate_labels
)
fig7 <- ggplot(all_pred_plot, aes(Time)) +
  geom_line(aes(y = Observed, colour = "Original observed series"),
            linewidth = 0.45, alpha = 0.75) +
  geom_line(aes(y = Predicted_Mean, colour = "One-step predicted mean"),
            linewidth = 0.55, na.rm = TRUE) +
  geom_point(data = subset(all_pred_plot, Artificially_Missing),
             aes(y = Imputed, colour = "SAEM imputed count"),
             size = 1.4, shape = 17) +
  facet_wrap(~Missing_Rate, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c(
    "Original observed series" = "grey25",
    "One-step predicted mean" = "#0072B2",
    "SAEM imputed count" = "#D55E00"
  )) +
  labs(title = "Dynamic Poisson fit under every missingness rate",
       x = "Time", y = "Count", colour = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
save_plot(fig7, "Figure_7_Fitted_Series_All_Missing_Rates.png", 12, 8)

# Separate fitted-series plot for each rate.
for (i in seq_along(fits)) {
  f <- fits[[i]]
  dd <- data.frame(Time = seq_len(n), Observed = Y_original,
                   Predicted = f$pred,
                   Imputed = ifelse(f$missing, f$y_latent, NA_real_),
                   Missing = f$missing)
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
         x = "Time", y = "Count", colour = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  save_plot(gi, paste0("Fitted_Series_", round(100 * f$rate), "pct_Missing.png"),
            10, 5.5)
}

# SAEM convergence traces, faceted by parameter and missingness rate.
trace_all <- do.call(rbind, lapply(seq_along(fits), function(i) {
  z <- fits[[i]]$trace
  z$Missing_Rate <- paste0(100 * fits[[i]]$rate, "%")
  z
}))
trace_all_long <- reshape(
  trace_all,
  varying = c("beta0", paste0("beta", 1:6), "phi"),
  v.names = "Estimate", timevar = "Parameter",
  times = c("beta0", paste0("beta", 1:6), "phi"),
  direction = "long"
)
trace_all_long$Missing_Rate <- factor(trace_all_long$Missing_Rate,
                                      levels = rate_labels)
fig8 <- ggplot(trace_all_long, aes(iteration, Estimate)) +
  geom_line(colour = "#0072B2", linewidth = 0.28, alpha = 0.85) +
  geom_vline(xintercept = BURN_IN, linetype = "dashed",
             colour = "#D55E00", linewidth = 0.35) +
  facet_grid(Parameter ~ Missing_Rate, scales = "free_y") +
  labs(title = "SAEM convergence traces: comparison across missingness rates",
       subtitle = "Dashed line marks the end of the initial burn-in phase",
       x = "SAEM iteration", y = "Parameter estimate") +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(size = 8))
save_plot(fig8, "Figure_8_Convergence_All_Missing_Rates.png", 14, 12)

# Residuals at all time points, using original counts for this artificial
# missingness experiment. Truly unobserved outcomes cannot have observed residuals.
resid_all <- do.call(rbind, lapply(seq_along(fits), function(i) {
  f <- fits[[i]]
  mu <- f$pred[-1]
  yy <- Y_original[-1]
  data.frame(Time = 2:n, Missing_Rate = paste0(100 * f$rate, "%"),
             Fitted = mu,
             Pearson_Residual = (yy - mu) / sqrt(pmax(mu, EPS)))
}))
resid_all$Missing_Rate <- factor(resid_all$Missing_Rate, levels = rate_labels)

fig9a <- ggplot(resid_all, aes(Fitted, Pearson_Residual)) +
  geom_point(alpha = 0.45, size = 0.8, colour = "#0072B2") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#D55E00") +
  geom_smooth(method = "loess", se = FALSE, colour = "black", linewidth = 0.45) +
  facet_wrap(~Missing_Rate, ncol = 2, scales = "free") +
  labs(title = "Residuals versus fitted values across missingness rates",
       x = "One-step predicted mean", y = "Pearson residual") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))
save_plot(fig9a, "Figure_9a_Residuals_vs_Fitted_All_Rates.png", 11, 8)

fig9b <- ggplot(resid_all, aes(sample = Pearson_Residual)) +
  stat_qq(size = 0.7, alpha = 0.65, colour = "#0072B2") +
  stat_qq_line(colour = "#D55E00", linewidth = 0.45) +
  facet_wrap(~Missing_Rate, ncol = 2, scales = "free") +
  labs(title = "Residual Q-Q comparison across missingness rates",
       x = "Theoretical quantiles", y = "Sample quantiles") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))
save_plot(fig9b, "Figure_9b_Residual_QQ_All_Rates.png", 11, 8)

# Direct comparison of parameter stability across the four missingness rates.
fig10 <- ggplot(parameter_table,
                aes(Missing_Rate, Estimate, group = Parameter,
                    colour = Parameter)) +
  geom_line(linewidth = 0.65) + geom_point(size = 2.2) +
  facet_wrap(~Parameter, scales = "free_y", ncol = 4) +
  labs(title = "Parameter stability as the missingness rate increases",
       x = "Artificial missingness rate", y = "SAEM estimate") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(fig10, "Figure_10_Parameter_Stability_Comparison.png", 11, 7)

# ---------------------------- SUMMARY REPORT --------------------------------
sink(file.path(OUTPUT_DIR, "SAEM_Analysis_Summary.txt"))
cat("DYNAMIC POISSON REGRESSION WITH MISSING RESPONSES\n")
cat("Estimator: Stochastic Approximation EM (SAEM)\n")
cat("Latent-count sampler: single-site Gibbs sampler\n\n")
cat("Model: log(mu_t) = beta0 + sum(beta_j X_jt*) + phi*log(1+Y_{t-1})\n")
cat("Sample size:", n, "\n")
cat("SAEM iterations:", N_ITER, "\n")
cat("Burn-in:", BURN_IN, "\n")
cat("Gibbs sweeps per iteration:", GIBBS_SWEEPS, "\n")
cat("Truncation support: 0,...,M; M=max(Y)+", TRUNCATION_EXTRA, "\n\n")
cat("Information criteria (interpret cautiously across different missingness patterns):\n")
print(ic_table, row.names = FALSE)
cat("\nParameter estimates:\n")
print(parameter_table, row.names = FALSE)
cat("\nPrediction accuracy:\n")
print(accuracy_table, row.names = FALSE)
cat("\nTruncation diagnostic: tail probability at M for largest fitted mean/state.\n")
cat("If this is not sufficiently small, increase TRUNCATION_EXTRA and rerun.\n")
sink()

cat("\n============================================================\n")
cat("SAEM ANALYSIS FINISHED\n")
cat("Results saved in:", normalizePath(OUTPUT_DIR), "\n")
cat("Main figures:\n")
cat("  Figure_1_Information_Criteria.png\n")
cat("  Figure_2_Parameter_Estimates.png\n")
cat("  Figure_3_Observed_Predicted_Imputed.png\n")
cat("  Figure_4_SAEM_Convergence_Traces.png\n")
cat("  Figure_5a-5d residual diagnostic panels\n")
cat("  Figure_6_Prediction_Accuracy.png\n")
cat("  Figure_7_Fitted_Series_All_Missing_Rates.png\n")
cat("  Figure_8_Convergence_All_Missing_Rates.png\n")
cat("  Figure_9a-9b residual comparisons across all rates\n")
cat("  Figure_10_Parameter_Stability_Comparison.png\n")
cat("  Individual fitted-series plots for 0%, 5%, 10%, and 20%\n")
cat("============================================================\n")


###############################################################################
# DYNAMIC NEGATIVE BINOMIAL REGRESSION WITH MISSING RESPONSES
# SAEM + SINGLE-SITE GIBBS SAMPLER
# Adapted from Final_DATA_Dynamic_Poisson_SAEM_6_Figures.R
###############################################################################

rm(list=ls())
graphics.off()

# ------------------------- 1. SETTINGS ---------------------------------------

DATA_FILE <- "Final DATA.csv"
OUTPUT_DIR <- "Final_DATA_Dynamic_NB_SAEM_Results"

SEED <- 12345
MISSING_RATES <- c(0, 0.05, 0.10, 0.20)

N_ITER <- 1200
BURN_IN <- 300
GAMMA_POWER <- 0.70
GIBBS_SWEEPS <- 3
INITIAL_GIBBS_SWEEPS <- 100

TRUNCATION_EXTRA <- 50
OPTIM_MAXIT <- 150

LOG_SIZE_BOUNDS <- log(c(0.05, 10000))

# ------------------------- 2. PACKAGES ---------------------------------------

for(pkg in c("ggplot2", "MASS")) {
  if(!requireNamespace(pkg, quietly=TRUE))
    install.packages(pkg, repos="https://cloud.r-project.org")
}

library(ggplot2)
library(MASS)

dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)
set.seed(SEED)

# ------------------------- 3. LOAD DATA --------------------------------------

if(!file.exists(DATA_FILE)) {
  DATA_FILE <- file.choose()
}

D <- read.csv(DATA_FILE, check.names=FALSE)

if(ncol(D) < 7)
  stop("Expected columns Y, X1, X2, X3, X4, X5, X6.")

Y_original <- as.numeric(D[[1]])

X_raw <- as.data.frame(lapply(D[2:7], function(x)
  as.numeric(as.character(x))))

names(X_raw) <- paste0("X",1:6)

if(anyNA(Y_original) || any(!is.finite(Y_original)))
  stop("Use the original complete response series.")

if(any(Y_original < 0) ||
   any(abs(Y_original-round(Y_original)) > 1e-8))
  stop("Y must contain non-negative integer counts.")

if(anyNA(X_raw) || any(!is.finite(as.matrix(X_raw))))
  stop("Covariates must be complete and finite.")

Y_original <- as.integer(round(Y_original))

n <- length(Y_original)

# Standardize covariates once, before missingness generation.
xmean <- sapply(X_raw, mean)
xsd <- sapply(X_raw, sd)

if(any(xsd <= 0))
  stop("A covariate has zero variance.")

X <- scale(as.matrix(X_raw),
           center=xmean,
           scale=xsd)

storage.mode(X) <- "double"

write.csv(
  data.frame(Variable=names(X_raw),Mean=xmean,SD=xsd),
  file.path(OUTPUT_DIR,"Covariate_Scaling_Information.csv"),
  row.names=FALSE
)

# ------------------------- 4. HELPER FUNCTIONS -------------------------------

safe_mu <- function(eta) {
  exp(pmin(pmax(eta,-30),30))
}

softmax_log <- function(logw) {
  m <- max(logw)
  w <- exp(logw-m)
  w/sum(w)
}

unpack <- function(theta) {
  list(
    beta=theta[1:7],
    phi=theta[8],
    size=exp(theta[9])
  )
}

eta_path <- function(theta,y,X) {
  z <- unpack(theta)
  
  as.numeric(
    z$beta[1] +
      X %*% z$beta[2:7] +
      z$phi*log1p(y[-length(y)])
  )
}

complete_loglik <- function(theta,y,X) {
  
  z <- unpack(theta)
  
  mu <- safe_mu(eta_path(theta,y,X))
  
  sum(dnbinom(
    y[-1],
    size=z$size,
    mu=mu,
    log=TRUE
  ))
}

# ------------------------- 5. MISSING DATA -----------------------------------

make_missing <- function(y,rate,seed) {
  
  set.seed(seed)
  
  yy <- y
  missing <- rep(FALSE,length(y))
  
  if(rate > 0) {
    
    candidates <- 2:length(y)
    
    nmiss <- min(
      length(candidates),
      round(rate*length(y))
    )
    
    if(nmiss > 0) {
      
      selected <- sample(
        candidates,
        nmiss,
        replace=FALSE
      )
      
      missing[selected] <- TRUE
      yy[selected] <- NA
    }
  }
  
  list(y=yy,missing=missing)
}

# ------------------------- 6. INITIAL VALUES --------------------------------

initial_theta <- function(yobs,X) {
  
  nn <- length(yobs)
  
  idx <- which(
    !is.na(yobs[-1]) &
      !is.na(yobs[-nn])
  )
  
  beta <- c(
    log(mean(yobs,na.rm=TRUE)+0.1),
    rep(0,ncol(X))
  )
  
  phi <- 0.10
  size <- 5
  
  if(length(idx) > ncol(X)+8) {
    
    dd <- data.frame(
      yy=yobs[idx+1],
      X[idx+1,,drop=FALSE],
      lag=log1p(yobs[idx])
    )
    
    names(dd) <- c(
      "yy",
      paste0("x",1:6),
      "lag"
    )
    
    fit <- try(
      MASS::glm.nb(
        yy~.,
        data=dd,
        control=glm.control(maxit=100)
      ),
      silent=TRUE
    )
    
    if(!inherits(fit,"try-error")) {
      
      cf <- coef(fit)
      
      if("(Intercept)" %in% names(cf))
        beta[1] <- cf["(Intercept)"]
      
      for(j in 1:6) {
        if(paste0("x",j) %in% names(cf))
          beta[j+1] <- cf[paste0("x",j)]
      }
      
      if("lag" %in% names(cf))
        phi <- cf["lag"]
      
      if(is.finite(fit$theta) && fit$theta>0)
        size <- fit$theta
    }
  }
  
  beta[!is.finite(beta)] <- 0
  
  c(beta,phi,log(size))
}

# ------------------------- 7. GIBBS SAMPLER ---------------------------------

gibbs_sweep <- function(y,missing,X,theta,M) {
  
  if(!any(missing))
    return(y)
  
  z <- unpack(theta)
  candidates <- 0:M
  
  for(tt in sample(which(missing))) {
    
    eta_left <-
      z$beta[1] +
      sum(X[tt,]*z$beta[2:7]) +
      z$phi*log1p(y[tt-1])
    
    logw <- dnbinom(
      candidates,
      size=z$size,
      mu=safe_mu(eta_left),
      log=TRUE
    )
    
    if(tt < length(y)) {
      
      eta_right <-
        z$beta[1] +
        sum(X[tt+1,]*z$beta[2:7]) +
        z$phi*log1p(candidates)
      
      logw <- logw +
        dnbinom(
          y[tt+1],
          size=z$size,
          mu=safe_mu(eta_right),
          log=TRUE
        )
    }
    
    y[tt] <- sample(
      candidates,
      size=1,
      prob=softmax_log(logw)
    )
  }
  
  y
}

initialize_latent <- function(yobs,missing,X,theta,M) {
  
  y <- as.numeric(yobs)
  z <- unpack(theta)
  
  for(tt in which(missing)) {
    
    eta <-
      z$beta[1] +
      sum(X[tt,]*z$beta[2:7]) +
      z$phi*log1p(y[tt-1])
    
    y[tt] <- min(M,max(0,round(safe_mu(eta))))
  }
  
  as.integer(y)
}

# ------------------------- 8. SAEM PATH UPDATE -------------------------------

# The NB dispersion parameter enters the complete likelihood nonlinearly.
# We therefore average complete-data likelihood contributions over sampled
# complete paths rather than using the Poisson A/B sufficient statistics.

update_paths <- function(paths,weights,y,gamma) {
  
  if(is.null(paths) || gamma >= 1) {
    return(list(
      paths=list(as.integer(y)),
      weights=1
    ))
  }
  
  weights <- (1-gamma)*weights
  
  paths[[length(paths)+1]] <- as.integer(y)
  weights <- c(weights,gamma)
  
  keep <- weights > 1e-12
  
  list(
    paths=paths[keep],
    weights=weights[keep]/sum(weights[keep])
  )
}

# ------------------------- 9. M-STEP -----------------------------------------

maximize_Q <- function(theta_start,paths,weights,X) {
  
  objective <- function(theta) {
    
    value <- 0
    
    for(i in seq_along(paths)) {
      
      value <- value +
        weights[i] *
        complete_loglik(theta,paths[[i]],X)
    }
    
    if(!is.finite(value))
      return(1e100)
    
    -value
  }
  
  lower <- c(rep(-8,7),-3,LOG_SIZE_BOUNDS[1])
  upper <- c(rep(8,7),3,LOG_SIZE_BOUNDS[2])
  
  fit <- optim(
    par=theta_start,
    fn=objective,
    method="L-BFGS-B",
    lower=lower,
    upper=upper,
    control=list(maxit=OPTIM_MAXIT)
  )
  
  if(!is.finite(fit$value))
    stop("NB SAEM M-step failed.")
  
  fit$par
}

# ------------------------- 10. OBSERVED LOG-LIKELIHOOD -----------------------

observed_loglik <- function(yobs,X,theta,M) {
  
  if(is.na(yobs[1]))
    stop("Y1 must remain observed.")
  
  z <- unpack(theta)
  
  states <- 0:M
  S <- length(states)
  
  alpha <- numeric(S)
  alpha[yobs[1]+1] <- 1
  
  ll <- 0
  
  for(tt in 2:length(yobs)) {
    
    eta <-
      z$beta[1] +
      sum(X[tt,]*z$beta[2:7]) +
      z$phi*log1p(states)
    
    mu <- safe_mu(eta)
    
    trans <- matrix(0,S,S)
    
    for(s in 1:S) {
      trans[s,] <- dnbinom(
        states,
        size=z$size,
        mu=mu[s]
      )
    }
    
    pred <- as.numeric(alpha %*% trans)
    
    if(!is.na(yobs[tt])) {
      pred[-(as.integer(yobs[tt])+1)] <- 0
    }
    
    sc <- sum(pred)
    
    if(!is.finite(sc) || sc<=0)
      return(NA_real_)
    
    ll <- ll+log(sc)
    alpha <- pred/sc
  }
  
  ll
}

# ------------------------- 11. SAEM FIT -------------------------------------

fit_saem <- function(yobs,missing,X,rate) {
  
  cat("\nFitting NB-SAEM:",rate*100,"% missing\n")
  
  M <- max(Y_original)+TRUNCATION_EXTRA
  
  theta <- initial_theta(yobs,X)
  
  ylatent <- initialize_latent(
    yobs,missing,X,theta,M
  )
  
  if(any(missing)) {
    for(s in 1:INITIAL_GIBBS_SWEEPS)
      ylatent <- gibbs_sweep(
        ylatent,missing,X,theta,M
      )
  }
  
  paths <- NULL
  weights <- NULL
  
  trace <- data.frame(
    iteration=1:N_ITER,
    complete_logLik=NA_real_,
    beta0=NA_real_,
    beta1=NA_real_,
    beta2=NA_real_,
    beta3=NA_real_,
    beta4=NA_real_,
    beta5=NA_real_,
    beta6=NA_real_,
    phi=NA_real_,
    size=NA_real_,
    gamma=NA_real_
  )
  
  for(k in 1:N_ITER) {
    
    if(any(missing)) {
      for(sw in 1:GIBBS_SWEEPS) {
        ylatent <- gibbs_sweep(
          ylatent,missing,X,theta,M
        )
      }
    }
    
    gamma <- if(k<=BURN_IN) {
      1
    } else {
      (k-BURN_IN)^(-GAMMA_POWER)
    }
    
    upd <- update_paths(
      paths,weights,ylatent,gamma
    )
    
    paths <- upd$paths
    weights <- upd$weights
    
    theta <- maximize_Q(
      theta,paths,weights,X
    )
    
    z <- unpack(theta)
    
    trace$complete_logLik[k] <-
      complete_loglik(theta,ylatent,X)
    
    trace[k,c(
      "beta0",paste0("beta",1:6),"phi","size"
    )] <- c(z$beta,z$phi,z$size)
    
    trace$gamma[k] <- gamma
    
    if(k%%100==0) {
      cat(
        "Iteration:",k,
        "| kappa:",round(z$size,4),
        "| phi:",round(z$phi,4),"\n"
      )
    }
  }
  
  names(theta) <- c(
    "beta0",paste0("beta",1:6),
    "phi","log_size"
  )
  
  z <- unpack(theta)
  
  ll <- observed_loglik(
    yobs,X,theta,M
  )
  
  kpar <- length(theta)
  ntrans <- sum(!is.na(yobs[-1]))
  
  AIC <- -2*ll+2*kpar
  BIC <- -2*ll+log(ntrans)*kpar
  HQIC <- -2*ll+
    2*log(log(max(ntrans,3)))*kpar
  
  # Conditional one-step predictions using the final sampled latent path.
  lagy <- c(ylatent[1],ylatent[-n])
  
  pred <- safe_mu(
    z$beta[1]+
      as.numeric(X%*%z$beta[2:7])+
      z$phi*log1p(lagy)
  )
  
  pred[1] <- NA_real_
  
  ii <- which(missing)
  
  if(length(ii)>0) {
    err <- pred[ii]-Y_original[ii]
  } else {
    err <- pred[-1]-Y_original[-1]
  }
  
  accuracy <- data.frame(
    rate=rate,
    n_eval=length(err),
    RMSE=sqrt(mean(err^2)),
    MAE=mean(abs(err)),
    ME=mean(err)
  )
  
  tail_prob <- pnbinom(
    M,
    size=z$size,
    mu=max(pred,na.rm=TRUE),
    lower.tail=FALSE
  )
  
  list(
    rate=rate,
    y_obs=yobs,
    missing=missing,
    y_latent=ylatent,
    theta=theta,
    trace=trace,
    M=M,
    logLik=ll,
    AIC=AIC,
    BIC=BIC,
    HQIC=HQIC,
    tail_at_M=tail_prob,
    pred=pred,
    accuracy=accuracy
  )
}

# ------------------------- 12. FIT ALL MISSING RATES -------------------------

fits <- vector("list",length(MISSING_RATES))

for(i in seq_along(MISSING_RATES)) {
  
  md <- make_missing(
    Y_original,
    MISSING_RATES[i],
    SEED+i*100
  )
  
  fits[[i]] <- fit_saem(
    md$y,
    md$missing,
    X,
    MISSING_RATES[i]
  )
  
  saveRDS(
    fits[[i]],
    file.path(
      OUTPUT_DIR,
      paste0("NB_SAEM_",MISSING_RATES[i]*100,"pct.rds")
    )
  )
}

# ------------------------- 13. OUTPUT TABLES ---------------------------------

IC_table <- do.call(rbind,lapply(fits,function(f) {
  data.frame(
    Missing_Rate=f$rate,
    Observed_LogLik=f$logLik,
    AIC=f$AIC,
    BIC=f$BIC,
    HQIC=f$HQIC,
    Tail_Probability=f$tail_at_M
  )
}))

Parameter_table <- do.call(rbind,lapply(fits,function(f) {
  
  z <- unpack(f$theta)
  
  estimates <- c(
    z$beta,
    z$phi,
    z$size
  )
  
  names(estimates) <- c(
    "beta0",paste0("beta",1:6),
    "phi","kappa"
  )
  
  data.frame(
    Missing_Rate=f$rate,
    Parameter=names(estimates),
    Estimate=as.numeric(estimates)
  )
}))

Accuracy_table <- do.call(
  rbind,
  lapply(fits,function(f) f$accuracy)
)

Prediction_table <- do.call(rbind,lapply(fits,function(f) {
  data.frame(
    Time=1:n,
    Observed=Y_original,
    Observed_With_Missing=f$y_obs,
    Imputed=ifelse(f$missing,f$y_latent,NA),
    Predicted_Mean=f$pred,
    Artificially_Missing=f$missing,
    Missing_Rate=f$rate
  )
}))

write.csv(IC_table,
          file.path(OUTPUT_DIR,"NB_SAEM_Information_Criteria.csv"),
          row.names=FALSE)

write.csv(Parameter_table,
          file.path(OUTPUT_DIR,"NB_SAEM_Parameter_Estimates.csv"),
          row.names=FALSE)

write.csv(Accuracy_table,
          file.path(OUTPUT_DIR,"NB_SAEM_Prediction_Accuracy.csv"),
          row.names=FALSE)

write.csv(Prediction_table,
          file.path(OUTPUT_DIR,"NB_SAEM_Predictions_All_Rates.csv"),
          row.names=FALSE)

# ------------------------- 14. FIGURES ---------------------------------------

save_plot <- function(g,file,w=10,h=6) {
  ggsave(
    file.path(OUTPUT_DIR,file),
    plot=g,width=w,height=h,
    dpi=300,units="in",bg="white"
  )
}

# Figure 1: Information criteria
ic_long <- reshape(
  IC_table[,c("Missing_Rate","AIC","BIC","HQIC")],
  varying=c("AIC","BIC","HQIC"),
  v.names="Value",
  timevar="Criterion",
  times=c("AIC","BIC","HQIC"),
  direction="long"
)

ic_long$Missing_Rate <- factor(
  paste0(ic_long$Missing_Rate*100,"%"),
  levels=paste0(MISSING_RATES*100,"%")
)

fig1 <- ggplot(
  ic_long,
  aes(Missing_Rate,Value,group=Criterion,colour=Criterion)
) +
  geom_line()+
  geom_point(size=2.8)+
  facet_wrap(~Criterion,scales="free_y")+
  labs(
    title="Negative Binomial SAEM: Information Criteria",
    x="Missingness rate",y="Criterion"
  )+
  theme_minimal(base_size=12)

save_plot(fig1,"Figure_1_NB_Information_Criteria.png")

# Figure 2: Parameter estimates
Parameter_table$Missing_Rate <- factor(
  paste0(Parameter_table$Missing_Rate*100,"%"),
  levels=paste0(MISSING_RATES*100,"%")
)

fig2 <- ggplot(
  Parameter_table,
  aes(Missing_Rate,Estimate,group=Parameter,colour=Parameter)
)+
  geom_line()+
  geom_point(size=2.4)+
  facet_wrap(~Parameter,scales="free_y",ncol=4)+
  labs(
    title="Negative Binomial SAEM Parameter Estimates",
    x="Missingness rate",y="Estimate"
  )+
  theme_minimal(base_size=11)+
  theme(legend.position="none")

save_plot(fig2,"Figure_2_NB_Parameter_Estimates.png",11,7)

# Figure 3: Observed, predicted and imputed counts at 20%
f20 <- fits[[which.max(MISSING_RATES)]]

pdat <- data.frame(
  Time=1:n,
  Observed=Y_original,
  Predicted=f20$pred,
  Imputed=ifelse(f20$missing,f20$y_latent,NA),
  Missing=f20$missing
)

fig3 <- ggplot(pdat,aes(Time))+
  geom_line(aes(y=Observed,colour="Observed"))+
  geom_line(aes(y=Predicted,colour="Predicted mean"))+
  geom_point(
    data=subset(pdat,Missing),
    aes(y=Imputed,colour="Imputed"),
    shape=17,size=2
  )+
  scale_colour_manual(values=c(
    "Observed"="grey25",
    "Predicted mean"="#0072B2",
    "Imputed"="#D55E00"
  ))+
  labs(
    title="Observed, Predicted and Imputed Counts",
    x="Time",y="Count",colour=NULL
  )+
  theme_minimal(base_size=12)+
  theme(legend.position="bottom")

save_plot(fig3,"Figure_3_NB_Observed_Predicted_Imputed.png",11,6)

# Figure 4: SAEM convergence traces at 20%
trace_long <- reshape(
  f20$trace,
  varying=c("beta0",paste0("beta",1:6),"phi","size"),
  v.names="Estimate",
  timevar="Parameter",
  times=c("beta0",paste0("beta",1:6),"phi","size"),
  direction="long"
)

fig4 <- ggplot(trace_long,aes(iteration,Estimate))+
  geom_line(colour="#0072B2")+
  geom_vline(xintercept=BURN_IN,linetype="dashed",
             colour="#D55E00")+
  facet_wrap(~Parameter,scales="free_y",ncol=4)+
  labs(
    title="Negative Binomial SAEM Convergence",
    x="Iteration",y="Estimate"
  )+
  theme_minimal(base_size=11)

save_plot(fig4,"Figure_4_NB_SAEM_Convergence.png",11,7)

# Figure 5: Residual diagnostic panels for the 0% missing fit
f0 <- fits[[which.min(MISSING_RATES)]]
z0 <- unpack(f0$theta)

res <- Y_original[-1]-f0$pred[-1]
variance <- f0$pred[-1]+f0$pred[-1]^2/z0$size
pearson <- res/sqrt(pmax(variance,1e-10))

rdf <- data.frame(
  Time=2:n,
  Fitted=f0$pred[-1],
  Residual=pearson
)

g5a <- ggplot(rdf,aes(Residual))+
  geom_histogram(aes(y=after_stat(density)),bins=25,
                 fill="#0072B2",colour="white")+
  labs(title="Pearson Residual Distribution")+
  theme_minimal()

g5b <- ggplot(rdf,aes(sample=Residual))+
  stat_qq()+stat_qq_line(colour="#D55E00")+
  labs(title="Normal Q-Q Plot")+
  theme_minimal()

g5c <- ggplot(rdf,aes(Fitted,Residual))+
  geom_point(alpha=.7)+
  geom_hline(yintercept=0,linetype="dashed")+
  geom_smooth(method="loess",se=FALSE,colour="#D55E00")+
  labs(title="Residuals versus Fitted")+
  theme_minimal()

g5d <- ggplot(rdf,aes(Time,Residual))+
  geom_line(colour="#0072B2")+
  geom_hline(yintercept=0,linetype="dashed")+
  labs(title="Residuals over Time")+
  theme_minimal()

save_plot(g5a,"Figure_5a_NB_Residual_Histogram.png",7,5)
save_plot(g5b,"Figure_5b_NB_Residual_QQ.png",7,5)
save_plot(g5c,"Figure_5c_NB_Residuals_Fitted.png",7,5)
save_plot(g5d,"Figure_5d_NB_Residuals_Time.png",7,5)

# Figure 6: Prediction accuracy
Accuracy_table$Missing_Rate <- factor(
  paste0(Accuracy_table$rate*100,"%"),
  levels=paste0(MISSING_RATES*100,"%")
)

acc_long <- reshape(
  Accuracy_table[,c("Missing_Rate","RMSE","MAE","ME")],
  varying=c("RMSE","MAE","ME"),
  v.names="Value",
  timevar="Metric",
  times=c("RMSE","MAE","ME"),
  direction="long"
)

fig6 <- ggplot(
  acc_long,
  aes(Missing_Rate,Value,group=Metric,colour=Metric)
)+
  geom_line()+
  geom_point(size=2.8)+
  facet_wrap(~Metric,scales="free_y")+
  labs(
    title="Negative Binomial One-Step Prediction Accuracy",
    x="Missingness rate",y="Prediction error"
  )+
  theme_minimal(base_size=12)

save_plot(fig6,"Figure_6_NB_Prediction_Accuracy.png",11,5)

# ------------------------- 15. SUMMARY ---------------------------------------

sink(file.path(OUTPUT_DIR,"NB_SAEM_Analysis_Summary.txt"))

cat("DYNAMIC NEGATIVE BINOMIAL REGRESSION WITH MISSING RESPONSES\n")
cat("Estimator: Stochastic Approximation EM\n")
cat("Latent-count sampler: Single-site Gibbs sampler\n\n")

cat("Model:\n")
cat("log(mu_t)=beta0+sum(beta_j X_jt)+phi*log(1+Y_(t-1))\n")
cat("Conditional distribution: NB(mu_t,kappa)\n")
cat("Variance: mu_t+mu_t^2/kappa\n\n")

cat("Sample size:",n,"\n")
cat("SAEM iterations:",N_ITER,"\n")
cat("Burn-in:",BURN_IN,"\n")
cat("Gibbs sweeps:",GIBBS_SWEEPS,"\n\n")

cat("Information criteria:\n")
print(IC_table)

cat("\nParameter estimates:\n")
print(Parameter_table)

cat("\nPrediction accuracy:\n")
print(Accuracy_table)

sink()

cat("\nNB-SAEM ANALYSIS FINISHED\n")
cat("Results directory:",normalizePath(OUTPUT_DIR),"\n")
###############################################################################

nsim <- 10000
seed <- 612
run_on_source <- TRUE
effect_measures <- c("SPD","RMSTD")
output_file_size <- setNames(paste0("S3_survival_",effect_measures,"_sample_size_weighted.csv"),
                            effect_measures)
output_file_ess <- setNames(paste0("S3_survival_",effect_measures,"_ESS_weighted.csv"),
                           effect_measures)
output_files <- c(setNames(output_file_size,paste0("sample_size_",effect_measures)),
                  setNames(output_file_ess,paste0("ess_",effect_measures)))
include_age_squared <- TRUE
n1 <- 300
n2 <- 300
mean_age1 <- 60
sd_age1 <- 8
p_female1 <- 0.50
overlap <- "asymmetric"
overlap_settings <- list(
  good = c(mean_age = 62,sd_age = 8,p_female = 0.55),
  poor = c(mean_age = 68,sd_age = 8,p_female = 0.70),
  asymmetric = c(mean_age = 64,sd_age = 6,p_female = 0.50)
)
stopifnot(overlap %in% names(overlap_settings))
mean_age2 <- unname(overlap_settings[[overlap]]["mean_age"])
sd_age2 <- unname(overlap_settings[[overlap]]["sd_age"])
p_female2 <- unname(overlap_settings[[overlap]]["p_female"])
match_age_sd <- overlap == "asymmetric"
lambda_size <- n1/(n1+n2)
age_center <- 40
weibull_shape <- 1.20
b_age <- 0.025
b_female <- -0.20
b_A <- -0.65
b_B <- -0.90
b_ageA <- 0.015
b_femaleB <- 0.10
calibration_time <- 5
baseline_event_probability <- 0.80
landmark_time <- 5
tau <- 5
admin_time <- 5
dropout_probability_at_5 <- 0.10
censor_rate1 <- -log(1-dropout_probability_at_5)/5
censor_rate2 <- -log(1-dropout_probability_at_5)/5
maic_balance_tolerance <- 1e-5
progress_every <- 100
ESS <- function(weights) sum(weights)^2/sum(weights^2)
weight <- function(start, X, accuracy) {
  normalized <- function(alpha) {
    z <- drop(X %*% alpha)
    ez <- exp(z-max(z))
    ez/sum(ez)
  }
  objective <- function(alpha) {
    z <- drop(X %*% alpha)
    max(z)+log(sum(exp(z-max(z))))
  }
  gradient <- function(alpha) drop(crossprod(X, normalized(alpha)))
  fit <- optim(start, objective, gradient, method = "BFGS",
               control = list(maxit = 10000, reltol = accuracy))
  if(fit$convergence != 0 || any(!is.finite(fit$par)))
    stop("MAIC calibration did not converge.")
  w <- normalized(fit$par)
  if(any(!is.finite(w)) || any(w <= 0)) stop("Invalid MAIC weights.")
  if(max(abs(drop(crossprod(X,w)))) > maic_balance_tolerance)
    stop("MAIC calibration failed the prespecified balance tolerance.")
  list(w = w, alpha = fit$par, converge = fit$convergence)
}
MAIC <- function(the_data, id, match_mean, agg_means, agg_sds,
                 accuracy = 1e-12) {
  if(length(match_mean) != length(agg_means) ||
     length(match_mean) != length(agg_sds)) stop("Invalid MAIC targets.")
  X <- as.matrix(the_data[,match_mean,drop = FALSE])
  if(any(!is.finite(X))) stop("MAIC requires complete covariate data.")
  targets <- agg_means
  j <- which(!is.na(agg_sds))
  if(length(j)) {
    X <- cbind(X, X[,j,drop = FALSE]^2)
    targets <- c(targets, agg_means[j]^2+agg_sds[j]^2)
  }
  X <- sweep(X,2,targets,"-")
  fit <- weight(rep(0,ncol(X)),X,accuracy)
  the_data$weight.maic <- fit$w
  list(the_data = the_data)
}
ps_formula <- if(include_age_squared) {
  S ~ age_z + I(age_z^2) + female
} else {
  S ~ age_z + female
}
linear_predictor <- function(age, female, arm) {
  IA <- as.numeric(arm == "A")
  IB <- as.numeric(arm == "B")
  b_age*(age-age_center)+b_female*female+b_A*IA+b_B*IB+
    b_ageA*(age-age_center)*IA+b_femaleB*female*IB
}
calibrate_lambda0 <- function() {
  comparator_survival <- function(rate) {
    by_female <- vapply(0:1,function(f) {
      integrate(function(z) {
        lp <- linear_predictor(mean_age1+sd_age1*z,f,"C")
        exp(-rate*calibration_time^weibull_shape*exp(lp))*dnorm(z)
      },-10,10,subdivisions = 500,rel.tol = 1e-11,abs.tol = 1e-11)$value
    },numeric(1))
    (1-p_female1)*by_female[1]+p_female1*by_female[2]
  }
  equation <- function(rate) 1-comparator_survival(rate)-baseline_event_probability
  upper <- 1
  while(equation(upper) < 0) {
    upper <- upper*2
    if(!is.finite(upper)) stop("Could not bracket the baseline-rate calibration.")
  }
  uniroot(equation,interval = c(0,upper),tol = 1e-12)$root
}
lambda0 <- calibrate_lambda0()
sim_trial <- function(n,mean_age,sd_age,p_female,active,
                      censor_rate = if(active == "A") censor_rate1 else censor_rate2) {
  age <- rnorm(n,mean_age,sd_age)
  female <- rbinom(n,1,p_female)
  arm <- sample(rep(c(active,"C"),each = n/2))
  lp <- linear_predictor(age,female,arm)
  event_time <- exp((log(rexp(n))-log(lambda0)-lp)/weibull_shape)
  dropout <- if(censor_rate > 0) rexp(n,rate = censor_rate) else rep(Inf,n)
  censor_time <- pmin(dropout,admin_time)
  time <- pmin(event_time,censor_time)
  status <- as.integer(event_time <= censor_time)
  censor_reason <- ifelse(status == 1,"event",
                          ifelse(dropout < admin_time,"dropout","administrative"))
  data.frame(ID = seq_len(n),age = age,
             age_z = (age-mean_age1)/sd_age1,female = female,arm = arm,
             time = time,status = status,censor_reason = censor_reason)
}
conditional_value <- function(age,female,arm,measure) {
  lp <- linear_predictor(age,female,arm)
  if(measure == "SPD") {
    log_H <- log(lambda0)+weibull_shape*log(landmark_time)+lp
    return(exp(-exp(pmin(log_H,700))))
  }
  log_H <- log(lambda0)+weibull_shape*log(tau)+lp
  exp(-(log(lambda0)+lp)/weibull_shape+lgamma(1+1/weibull_shape)+
        pgamma(exp(pmin(log_H,700)),shape = 1/weibull_shape,log.p = TRUE))
}
population_value <- function(mean_age,sd_age,p_female,arm,measure) {
  female_values <- vapply(0:1,function(f) {
    integrate(function(z) conditional_value(mean_age+sd_age*z,f,arm,measure)*
                dnorm(z),lower = -10,upper = 10,
              subdivisions = 500,rel.tol = 1e-10,abs.tol = 1e-10)$value
  },numeric(1))
  (1-p_female)*female_values[1]+p_female*female_values[2]
}
calculate_truth <- function() {
  ans <- matrix(NA_real_,nrow = 2,ncol = 3,
                dimnames = list(c("SPD","RMSTD"),c("P1","P2","target")))
  for(measure in rownames(ans)) {
    ans[measure,"P1"] <-
      population_value(mean_age1,sd_age1,p_female1,"A",measure)-
      population_value(mean_age1,sd_age1,p_female1,"B",measure)
    ans[measure,"P2"] <-
      population_value(mean_age2,sd_age2,p_female2,"A",measure)-
      population_value(mean_age2,sd_age2,p_female2,"B",measure)
    ans[measure,"target"] <- lambda_size*ans[measure,"P1"]+
      (1-lambda_size)*ans[measure,"P2"]
  }
  ans
}
km_arm <- function(time,status,w,t0 = landmark_time,restriction = tau) {
  n <- length(time)
  h <- max(t0,restriction)
  if(length(status) != n || length(w) != n || n < 2 ||
     any(!is.finite(time)) || any(time < 0) ||
     any(!status %in% c(0,1)) || any(!is.finite(w)) || any(w <= 0))
    stop("Invalid survival observations or weights.")
  if(t0 <= 0 || restriction <= 0 || !is.finite(h))
    stop("Analysis horizons must be positive and finite.")
  if(!any(time >= h)) stop("No observed risk-set support through the analysis horizon.")
  w <- w/max(w)
  tj <- sort(unique(time[status == 1 & time <= h]))
  if(!length(tj)) {
    IF <- matrix(0,n,2,dimnames = list(NULL,c("SPD","RMSTD")))
    return(list(value = c(SPD = 1,RMSTD = restriction),
                variance = c(SPD = 0,RMSTD = 0),IF = IF,
                curve = data.frame(time = numeric(),survival = numeric())))
  }
  at_risk <- outer(time,tj,">=")
  event <- outer(time,tj,"==") & (status == 1)
  R <- drop(crossprod(w,at_risk))
  d <- drop(crossprod(w,event))
  if(any(!is.finite(R)) || any(R <= 0) || any(d <= 0) || any(R-d <= 0))
    stop("An event exhausts its risk set; the product-limit derivative is undefined.")
  q <- d/R
  S_after <- cumprod(1-q)
  B <- sweep(event-sweep(at_risk,2,q,"*"),1,w,"*")
  B <- sweep(B,2,R-d,"/")
  j0 <- which(tj <= t0)
  S0 <- if(length(j0)) S_after[max(j0)] else 1
  IF_S <- if(length(j0)) -S0*rowSums(B[,j0,drop = FALSE]) else rep(0,n)
  jr <- which(tj <= restriction)
  area <- rep(0,length(tj))
  if(length(jr)) {
    widths <- diff(c(tj[jr],restriction))
    area[jr] <- rev(cumsum(rev(S_after[jr]*widths)))
    rmst <- tj[jr[1]]+area[jr[1]]
  } else rmst <- restriction
  IF_R <- -drop(B %*% area)
  IF <- cbind(SPD = IF_S,RMSTD = IF_R)
  list(value = c(SPD = S0,RMSTD = rmst),variance = colSums(IF^2),IF = IF,
       curve = data.frame(time = tj,survival = S_after))
}
wt_km_eff <- function(time_trt,status_trt,time_ctrl,status_ctrl,w_trt,w_ctrl) {
  T <- km_arm(time_trt,status_trt,w_trt)
  C <- km_arm(time_ctrl,status_ctrl,w_ctrl)
  list(delta = T$value-C$value,var = T$variance+C$variance,T = T,C = C)
}
cov_arm <- function(IF_u,IF_w) {
  if(!identical(dim(IF_u),dim(IF_w))) stop("Covariance requires the same participants and endpoints.")
  colSums(IF_u*IF_w)
}
trial_summary <- function(d,target_means,target_sds,active,native = NULL) {
  fit <- MAIC(d,"ID",c("age_z","female"),target_means,target_sds)
  w <- fit$the_data$weight.maic
  T <- d$arm == active
  C <- d$arm == "C"
  u <- if(is.null(native))
    wt_km_eff(d$time[T],d$status[T],d$time[C],d$status[C],rep(1,sum(T)),rep(1,sum(C)))
  else native
  if(inherits(u,"error")) stop(conditionMessage(u))
  v <- wt_km_eff(d$time[T],d$status[T],d$time[C],d$status[C],w[T],w[C])
  cov_T <- cov_arm(u$T$IF,v$T$IF)
  cov_C <- cov_arm(u$C$IF,v$C$IF)
  list(Du = u$delta,Dw = v$delta,Vu = u$var,Vw = v$var,
       Cov = cov_T+cov_C,Cov_active = cov_T,Cov_comparator = cov_C,
       ESS = ESS(w),rESS = ESS(w)/nrow(d))
}
study_membership <- function(d1,d2) {
  combined <- rbind(transform(d1,trial = 1),transform(d2,trial = 2))
  combined$S <- as.integer(combined$trial == 1)
  fit <- suppressWarnings(glm(ps_formula,data = combined,
                              family = binomial(link = "logit")))
  if(!isTRUE(fit$converged) || any(!is.finite(coef(fit))))
    stop("Study-membership logistic model did not converge or is singular.")
  e <- fitted(fit)
  if(any(!is.finite(e)) || any(e <= 0 | e >= 1))
    stop("Invalid study-membership probabilities; no weight clipping is applied.")
  list(e = e,S = combined$S,share = nrow(d1)/(nrow(d1)+nrow(d2)))
}
iptw_summary <- function(d1,d2,ps) {
  if(inherits(ps,"error")) stop(conditionMessage(ps))
  e <- ps$e
  ipw <- ifelse(ps$S == 1,1/e,1/(1-e))
  if(any(!is.finite(ipw)) || any(ipw <= 0)) stop("Invalid target-mixture IPTW weights.")
  w1 <- ipw[ps$S == 1]
  w2 <- ipw[ps$S == 0]
  T1 <- d1$arm == "A"; C1 <- d1$arm == "C"
  T2 <- d2$arm == "B"; C2 <- d2$arm == "C"
  a1 <- wt_km_eff(d1$time[T1],d1$status[T1],d1$time[C1],d1$status[C1],w1[T1],w1[C1])
  a2 <- wt_km_eff(d2$time[T2],d2$status[T2],d2$time[C2],d2$status[C2],w2[T2],w2[C2])
  list(estimate = a1$delta-a2$delta,variance = a1$var+a2$var)
}
make_results <- function(effect_measure,truth = calculate_truth(),nrep = nsim,
                         scheme = "sample_size") {
  measure <- effect_measure
  ans <- data.frame(simulation = seq_len(nrep),measure = measure,effect_measure = measure,
                    pooling_scheme = scheme,overlap = overlap,
                    time_horizon = if(measure == "SPD") landmark_time else tau,
                    n1 = n1,n2 = n2,lambda = lambda_size,
                    pooling_weight = NA_real_,
                    truth = truth[measure,"target"],
                    truth_P1 = truth[measure,"P1"],truth_P2 = truth[measure,"P2"],
                    truth_sample_size = truth[measure,"target"],
                    baseline_rate = lambda0,
                    reference_at_pooling_weight = NA_real_)
  for(nm in c("estimate_maic","variance_maic","SE_maic","ESS_12","ESS_21",
              "rESS_12","rESS_21","covariance_1","covariance_2",
              "covariance_1_active","covariance_1_comparator",
              "covariance_2_active","covariance_2_comparator",
              "estimate_iptw","variance_iptw","SE_iptw",
              "estimate_unadjusted","variance_unadjusted","SE_unadjusted",
              "censored_fraction1","censored_fraction2",
              "dropout_censored_fraction1","dropout_censored_fraction2",
              "administrative_censored_fraction1","administrative_censored_fraction2",
              "observed_event_fraction1","observed_event_fraction2")) ans[[nm]] <- NA_real_
  for(method in c("maic","iptw","unadjusted")) {
    ans[[paste0("failed_",method)]] <- TRUE
    ans[[paste0("error_",method)]] <- ""
    ans[[paste0("lower_",method)]] <- NA_real_
    ans[[paste0("upper_",method)]] <- NA_real_
  }
  ans
}
store_effect <- function(row,method,out) {
  if(inherits(out,"error")) {
    row[[paste0("error_",method)]] <- conditionMessage(out)
    return(row)
  }
  estimate <- unname(out["estimate"])
  variance <- unname(out["variance"])
  if(length(estimate) != 1 || length(variance) != 1 ||
     !is.finite(estimate) || !is.finite(variance) || variance <= 0) {
    row[[paste0("error_",method)]] <- "Invalid estimate or nonpositive variance."
    return(row)
  }
  row[,paste0(c("estimate_","variance_","SE_"),method)] <-
    c(estimate,variance,sqrt(variance))
  row[[paste0("failed_",method)]] <- FALSE
  row[[paste0("lower_",method)]] <- estimate-1.96*sqrt(variance)
  row[[paste0("upper_",method)]] <- estimate+1.96*sqrt(variance)
  row
}
validate_parameters <- function(nrep,files) {
  stopifnot(length(nrep) == 1,nrep >= 1,nrep == as.integer(nrep),
            n1 >= 4,n2 >= 4,n1 %% 2 == 0,n2 %% 2 == 0,
            sd_age1 > 0,sd_age2 > 0,p_female1 >= 0,p_female1 <= 1,
            p_female2 >= 0,p_female2 <= 1,lambda_size >= 0,lambda_size <= 1,
            weibull_shape > 0,lambda0 > 0,landmark_time > 0,tau > 0,
            calibration_time > 0,baseline_event_probability > 0,
            baseline_event_probability < 1,
            dropout_probability_at_5 >= 0,dropout_probability_at_5 < 1,
            admin_time >= max(landmark_time,tau),is.finite(admin_time),
            censor_rate1 >= 0,censor_rate2 >= 0,maic_balance_tolerance > 0,
            length(files) == 4,!anyDuplicated(files),
            all(c("sample_size_SPD","ess_SPD","sample_size_RMSTD","ess_RMSTD") %in% names(files)))
  if(abs(lambda_size-n1/(n1+n2)) > 1e-12)
    stop("lambda_size must equal n1/(n1+n2) for this sample-size target and IPTW benchmark.")
}
run_survival_simulation <- function(nrep = nsim,random_seed = seed,
                                    files = output_files,write_csv = TRUE) {
  validate_parameters(nrep,files)
  lambda0 <<- calibrate_lambda0()
  truth <- calculate_truth()
  set.seed(random_seed)
  results <- list()
  for(scheme in c("sample_size","ess")) for(measure in effect_measures) {
    key <- paste(scheme,measure,sep = "_")
    results[[key]] <- make_results(measure,truth,nrep,scheme)
    if(write_csv) write.table(results[[key]][FALSE,],file = files[[key]],
                             sep = ",",row.names = FALSE)
  }
  for(r in seq_len(nrep)) {
    trial1 <- sim_trial(n1,mean_age1,sd_age1,p_female1,"A")
    trial2 <- sim_trial(n2,mean_age2,sd_age2,p_female2,"B")
    target1 <- c(mean(trial1$age_z),mean(trial1$female))
    target2 <- c(mean(trial2$age_z),mean(trial2$female))
    sds1 <- if(match_age_sd) c(sqrt(mean((trial1$age_z-target1[1])^2)),NA) else c(NA,NA)
    sds2 <- if(match_age_sd) c(sqrt(mean((trial2$age_z-target2[1])^2)),NA) else c(NA,NA)
    T1 <- trial1$arm == "A"; C1 <- trial1$arm == "C"
    T2 <- trial2$arm == "B"; C2 <- trial2$arm == "C"
    u1 <- tryCatch(wt_km_eff(trial1$time[T1],trial1$status[T1],trial1$time[C1],
                           trial1$status[C1],rep(1,sum(T1)),rep(1,sum(C1))),error = identity)
    u2 <- tryCatch(wt_km_eff(trial2$time[T2],trial2$status[T2],trial2$time[C2],
                           trial2$status[C2],rep(1,sum(T2)),rep(1,sum(C2))),error = identity)
    s1 <- tryCatch(trial_summary(trial1,target2,sds2,"A",native = u1),error = identity)
    s2 <- tryCatch(trial_summary(trial2,target1,sds1,"B",native = u2),error = identity)
    maic_ok <- !inherits(s1,"error") && !inherits(s2,"error")
    ess_pooling_weight <- if(maic_ok) s2$ESS/(s1$ESS+s2$ESS) else NA_real_
    ps <- tryCatch(study_membership(trial1,trial2),error = identity)
    iptw <- tryCatch(iptw_summary(trial1,trial2,ps),error = identity)
    unadjusted <- tryCatch({
      if(inherits(u1,"error")) stop(conditionMessage(u1))
      if(inherits(u2,"error")) stop(conditionMessage(u2))
      list(estimate = (u1$T$value-u1$C$value)-(u2$T$value-u2$C$value),
           variance = u1$T$variance+u1$C$variance+u2$T$variance+u2$C$variance)
    },error = identity)
    for(scheme in c("sample_size","ess")) for(measure in effect_measures) {
      key <- paste(scheme,measure,sep = "_")
      row <- results[[key]][r,,drop = FALSE]
      pooling_weight <- if(scheme == "sample_size") lambda_size else ess_pooling_weight
      row$pooling_weight <- pooling_weight
      row$reference_at_pooling_weight <- pooling_weight*truth[measure,"P1"]+
        (1-pooling_weight)*truth[measure,"P2"]
      row$censored_fraction1 <- mean(trial1$status == 0)
      row$censored_fraction2 <- mean(trial2$status == 0)
      row$dropout_censored_fraction1 <- mean(trial1$censor_reason == "dropout")
      row$dropout_censored_fraction2 <- mean(trial2$censor_reason == "dropout")
      row$administrative_censored_fraction1 <- mean(trial1$censor_reason == "administrative")
      row$administrative_censored_fraction2 <- mean(trial2$censor_reason == "administrative")
      row$observed_event_fraction1 <- mean(trial1$status == 1)
      row$observed_event_fraction2 <- mean(trial2$status == 1)
      if(!inherits(s1,"error")) row[,c("ESS_12","rESS_12")] <- c(s1$ESS,s1$rESS)
      if(!inherits(s2,"error")) row[,c("ESS_21","rESS_21")] <- c(s2$ESS,s2$rESS)
      if(maic_ok) {
        estimate <- pooling_weight*(s1$Du[measure]-s2$Dw[measure])+
          (1-pooling_weight)*(s1$Dw[measure]-s2$Du[measure])
        variance <- pooling_weight^2*(s1$Vu[measure]+s2$Vw[measure])+
          (1-pooling_weight)^2*(s1$Vw[measure]+s2$Vu[measure])+
          2*pooling_weight*(1-pooling_weight)*(s1$Cov[measure]+s2$Cov[measure])
        row <- store_effect(row,"maic",c(estimate = unname(estimate),variance = unname(variance)))
        row[,c("covariance_1","covariance_2")] <- c(s1$Cov[measure],s2$Cov[measure])
        row[,c("covariance_1_active","covariance_1_comparator",
               "covariance_2_active","covariance_2_comparator")] <-
          c(s1$Cov_active[measure],s1$Cov_comparator[measure],
            s2$Cov_active[measure],s2$Cov_comparator[measure])
      } else {
        row$error_maic <- paste(c(
          if(inherits(s1,"error")) paste0("P1 to P2: ",conditionMessage(s1)),
          if(inherits(s2,"error")) paste0("P2 to P1: ",conditionMessage(s2))),collapse = "; ")
      }
      for(method in c("iptw","unadjusted")) {
        z <- if(method == "unadjusted") unadjusted else iptw
        out <- if(inherits(z,"error")) z else
          c(estimate = unname(z$estimate[measure]),variance = unname(z$variance[measure]))
        row <- store_effect(row,method,out)
      }
      results[[key]][r,] <- row
      if(write_csv) write.table(row,file = files[[key]],sep = ",",row.names = FALSE,
                               col.names = FALSE,append = TRUE)
    }
    if(progress_every > 0 && (r %% progress_every == 0 || r == nrep))
      message("Completed ",r," / ",nrep," replicates.")
  }
  attr(results,"truth") <- truth
  results
}
if(run_on_source) {
  simulation_results <- run_survival_simulation()
  results_sample_size <- setNames(lapply(effect_measures,function(m)
    simulation_results[[paste0("sample_size_",m)]]),effect_measures)
  results_ess <- setNames(lapply(effect_measures,function(m)
    simulation_results[[paste0("ess_",m)]]),effect_measures)
  results_sample_size_SPD <- results_sample_size$SPD
  results_ess_SPD <- results_ess$SPD
  results_sample_size_RMSTD <- results_sample_size$RMSTD
  results_ess_RMSTD <- results_ess$RMSTD
  truth_values <- attr(simulation_results,"truth")
}

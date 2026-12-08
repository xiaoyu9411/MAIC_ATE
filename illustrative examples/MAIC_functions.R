
#helper functions
maic_outcome <- function(outcome) {
  if(length(outcome) != 1L || !is.character(outcome)) stop("Specify one outcome type.")
  outcome <- tolower(outcome)
  if(!outcome %in% c("continuous","binary","survival"))
    stop("outcome must be 'continuous', 'binary', or 'survival'.")
  outcome
}

maic_scalar <- function(x,name,lower = -Inf,upper = Inf,integer = FALSE) {
  if(!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < lower || x > upper ||
     (integer && x != floor(x))) stop("Invalid ",name,".")
  invisible(x)
}

maic_columns <- function(data,columns) {
  if(!is.data.frame(data) || !nrow(data)) stop("data must be a nonempty data.frame.")
  if(any(!columns %in% names(data)))
    stop("Missing data columns: ",paste(setdiff(columns,names(data)),collapse = ", "),".")
}

maic_weights <- function(w,n) {
  if(!is.numeric(w) || length(w) != n || any(!is.finite(w)) || any(w < 0) || max(w) <= 0)
    stop("Weights must be finite, nonnegative, aligned with data rows, and have positive total.")
  w <- w/max(w)
  w/sum(w)
}

ESS <- function(weights) {
  w <- maic_weights(weights,length(weights))
  1/sum(w^2)
}

maic_covariate_summary <- function(data,covariates,match_sd = character()) {
  if(!is.character(covariates) || !length(covariates) || anyDuplicated(covariates))
    stop("covariates must be distinct numeric column names.")
  maic_columns(data,covariates)
  if(!all(match_sd %in% covariates)) stop("match_sd must be a subset of covariates.")
  if(nrow(data) < 2L) stop("At least two rows are required.")
  if(any(!vapply(data[covariates],is.numeric,logical(1))) ||
     any(!is.finite(as.matrix(data[covariates]))))
    stop("Calibration covariates must be finite numeric columns without missing values; encode categorical predictors consistently as numeric indicators.")
  means <- vapply(data[covariates],mean,numeric(1))
  sds <- setNames(rep(NA_real_,length(covariates)),covariates)
  if(length(match_sd)) sds[match_sd] <- vapply(data[match_sd],stats::sd,numeric(1))
  new_maic_covariates(means,sds,nrow(data))
}

new_maic_covariates <- function(means,sds = NULL,n) {
  maic_scalar(n,"covariate-summary n",lower = 2,integer = TRUE)
  if(!is.numeric(means) || !length(means) || is.null(names(means)) ||
     any(!nzchar(names(means))) || anyDuplicated(names(means)) || any(!is.finite(means)))
    stop("means must be a finite numeric vector with distinct covariate names.")
  if(is.null(sds)) sds <- setNames(rep(NA_real_,length(means)),names(means))
  if(!is.numeric(sds) || !identical(names(sds),names(means)) ||
     any(!is.na(sds) & (!is.finite(sds) | sds < 0)))
    stop("sds must have the same names/order as means; NA means do not match that SD.")
  structure(list(means = means,sds = sds,n = n),class = "maic_covariates")
}

weight <- function(start,X,accuracy) {
  normalized <- function(alpha) {
    z <- drop(X %*% alpha)
    e <- exp(z-max(z))
    e/sum(e)
  }
  objective <- function(alpha) {
    z <- drop(X %*% alpha)
    max(z)+log(sum(exp(z-max(z))))
  }
  gradient <- function(alpha) drop(crossprod(X,normalized(alpha)))
  fit <- stats::optim(start,objective,gradient,method = "BFGS",
                      control = list(maxit = 10000,reltol = accuracy))
  if(fit$convergence != 0 || any(!is.finite(fit$par))) stop("MAIC calibration did not converge.")
  list(w = normalized(fit$par),alpha = fit$par,converge = fit$convergence)
}

MAIC <- function(the_data,id = NULL,match_mean,agg_means,agg_sds,
                 accuracy = 1e-12,balance_tolerance = 1e-6,target_n = NULL) {
  maic_scalar(accuracy,"optimization accuracy",lower = .Machine$double.eps)
  maic_scalar(balance_tolerance,"balance tolerance",lower = .Machine$double.eps)
  maic_columns(the_data,c(id,match_mean))
  if(!is.character(match_mean) || anyNA(match_mean) || any(!nzchar(match_mean)) ||
     length(match_mean) != length(agg_means) || length(match_mean) != length(agg_sds) ||
     anyDuplicated(match_mean) || !length(match_mean)) stop("Invalid MAIC targets.")
  if((!is.null(names(agg_means)) && !identical(names(agg_means),match_mean)) ||
     (!is.null(names(agg_sds)) && !identical(names(agg_sds),match_mean)))
    stop("Named agg_means and agg_sds must have the same names and order as match_mean.")
  if(!is.numeric(agg_means) || !is.numeric(agg_sds))
    stop("Aggregate means and SDs must be numeric vectors (NA SD means no SD matching).")
  if(any(!vapply(the_data[match_mean],is.numeric,logical(1)))) stop("MAIC covariates must be numeric.")
  raw <- as.matrix(the_data[match_mean])
  if(any(!is.finite(raw)) || any(!is.finite(agg_means))) stop("MAIC requires complete finite covariates and means.")
  if(any(!is.na(agg_sds) & (!is.finite(agg_sds) | agg_sds < 0))) stop("Invalid target SDs.")
  target <- as.numeric(agg_means)
  j <- which(!is.na(agg_sds))
  if(length(j)) {
    maic_scalar(target_n,"target trial sample size",lower = 2,integer = TRUE)
    raw <- cbind(raw,raw[,j,drop = FALSE]^2)
    target <- c(target,agg_means[j]^2 + (target_n-1)/target_n * agg_sds[j]^2)
    colnames(raw) <- c(match_mean,paste0(match_mean[j],"_sq"))
  }
  centered <- sweep(raw,2,target,"-")
  scales <- apply(raw,2,stats::sd)
  constant <- scales == 0
  if(any(constant) && any(abs(centered[,constant,drop = FALSE]) > balance_tolerance))
    stop("A constant covariate cannot be calibrated to a different target.")
  keep <- !constant
  if(any(keep)) {
    X <- sweep(centered[,keep,drop = FALSE],2,scales[keep],"/")
    fit <- weight(rep(0,ncol(X)),X,accuracy)
    w <- fit$w
  } else w <- rep(1/nrow(the_data),nrow(the_data))
  if(any(!is.finite(w)) || any(w <= 0)) stop("Invalid exponential-tilting weights.")
  achieved <- drop(crossprod(w,raw))
  errors <- achieved-target
  if(any(abs(errors) > balance_tolerance*pmax(1,abs(target))))
    stop("MAIC failed moment balance; check overlap and target feasibility.")
  the_data$weight.maic <- w
  list(the_data = the_data,balance = data.frame(moment = colnames(raw),
       target = target,achieved = achieved,error = errors),ESS = ESS(w))
}

maic_fit_weights <- function(data,target,weights,balance_tolerance) {
  if(!is.null(weights)) {
    if(is.character(weights) && length(weights) == 1L) {
      maic_columns(data,weights)
      weights <- data[[weights]]
    }
    return(list(weights = maic_weights(weights,nrow(data)),balance = NULL,
                method = "supplied fixed weights"))
  }
  if(is.null(target)) stop("Provide own weights or the opposite trial's aggregate covariates.")
  internal <- data
  internal$maic_row_id <- seq_len(nrow(data))
  fit <- MAIC(internal,"maic_row_id",names(target$means),target$means,target$sds,
              balance_tolerance = balance_tolerance,target_n = target$n)
  list(weights = fit$the_data$weight.maic,balance = fit$balance,method = "estimated MAIC")
}

maic_mean_arm <- function(Y,w,binary = FALSE) {
  if(!is.numeric(Y) || length(Y) < 2L || any(!is.finite(Y)))
    stop("Each arm needs at least two complete numeric outcomes.")
  if(binary && any(!Y %in% c(0,1))) stop("Binary outcomes must be coded 0/1.")
  a <- maic_weights(w,length(Y))
  mu <- sum(a*Y)
  IF <- a*(Y-mu)
  list(value = mu,variance = sum(IF^2),IF = IF,sd = sqrt(sum(a*(Y-mu)^2)))
}

km_arm <- function(time,status,w,t0,restriction) {
  maic_scalar(t0,"t0",lower = .Machine$double.eps)
  maic_scalar(restriction,"tau",lower = .Machine$double.eps)
  n <- length(time)
  if(!is.numeric(time) || n < 2L || length(status) != n || any(!is.finite(time)) ||
     any(time < 0) || any(!status %in% c(0,1))) stop("Invalid survival observations.")
  w <- maic_weights(w,n)
  h <- max(t0,restriction)
  if(!any(time >= h & w > 0)) stop("No positive-weight risk-set support through the analysis horizon.")
  tj <- sort(unique(time[status == 1 & time <= h]))
  if(!length(tj)) return(list(value = c(survival = 1,rmst = restriction),
    variance = c(survival = 0,rmst = 0),IF = matrix(0,n,2,
    dimnames = list(NULL,c("survival","rmst")))))
  at_risk <- outer(time,tj,">=")
  event <- outer(time,tj,"==") & (status == 1)
  R <- drop(crossprod(w,at_risk)); d <- drop(crossprod(w,event))
  if(any(R <= 0) || any(R-d <= 0))
    stop("An event exhausts its weighted risk set; the specified product-limit derivative is undefined.")
  q <- d/R
  S <- cumprod(1-q)
  B <- sweep(event-sweep(at_risk,2,q,"*"),1,w,"*")
  B <- sweep(B,2,R-d,"/")
  j0 <- which(tj <= t0)
  S0 <- if(length(j0)) S[max(j0)] else 1
  IF_S <- if(length(j0)) -S0*rowSums(B[,j0,drop = FALSE]) else rep(0,n)
  jr <- which(tj <= restriction)
  area <- rep(0,length(tj))
  if(length(jr)) {
    area[jr] <- rev(cumsum(rev(S[jr]*diff(c(tj[jr],restriction)))))
    rmst <- tj[jr[1]]+area[jr[1]]
  } else rmst <- restriction
  IF_R <- -drop(B %*% area)
  IF <- cbind(survival = IF_S,rmst = IF_R)
  list(value = c(survival = S0,rmst = rmst),variance = colSums(IF^2),IF = IF)
}

cov_arm <- function(IF_u,IF_w) {
  if(length(IF_u) != length(IF_w)) stop("Influence contributions must refer to the same participants.")
  sum(IF_u*IF_w)
}

new_maic_summary <- function(outcome,arms,n_total = NULL,covariates = NULL,
                             t0 = NULL,tau = NULL,active_label = "active",comparator_label = "comparator",
                             ess_weighted = NA_real_,
                             target = NULL) {
  outcome <- maic_outcome(outcome)
  labels <- c(active_label,comparator_label)
  if(length(active_label) != 1L || length(comparator_label) != 1L ||
     !is.character(labels) || anyNA(labels) || any(!nzchar(labels)) ||
     active_label == comparator_label || active_label == "comparator" || comparator_label == "active")
    stop("Provide distinct, nonempty active/comparator labels with unambiguous roles.")
  if(!is.data.frame(arms)) stop("arms must be a data.frame of summary-level quantities.")
  needed <- c("arm","n","estimate_u","estimate_w")
  if(any(!needed %in% names(arms))) stop("Missing arm summary columns: ",paste(setdiff(needed,names(arms)),collapse = ", "))
  if(!"endpoint" %in% names(arms)) {
    if(outcome == "survival") stop("Survival arm summaries need endpoint='survival' or 'rmst'.")
    arms$endpoint <- if(outcome == "continuous") "mean" else "risk"
  }
  arms$arm <- as.character(arms$arm); arms$endpoint <- as.character(arms$endpoint)
  arms$arm[arms$arm == active_label] <- "active"
  arms$arm[arms$arm == comparator_label] <- "comparator"
  endpoints <- switch(outcome,continuous = "mean",binary = "risk",survival = c("survival","rmst"))
  if(any(!arms$arm %in% c("active","comparator")) || any(!arms$endpoint %in% endpoints) ||
     anyDuplicated(paste(arms$arm,arms$endpoint))) stop("Invalid or duplicate arm/endpoint summary rows.")
  for(e in unique(arms$endpoint)) if(!setequal(arms$arm[arms$endpoint == e],c("active","comparator")))
    stop("Each reported endpoint needs active and comparator rows.")
  if(!is.numeric(arms$n) || any(!is.finite(arms$n)) || any(arms$n < 2 | arms$n != floor(arms$n)))
    stop("Arm n must be the actual analyzed source-arm sample size, at least 2.")
  for(a in c("active","comparator")) if(length(unique(arms$n[arms$arm == a])) != 1L)
    stop("Source-arm n must be consistent across endpoints.")
  n_analyzed <- sum(arms$n[match(c("active","comparator"),arms$arm)])
  if(is.null(n_total)) n_total <- n_analyzed
  maic_scalar(n_total,"total trial n",lower = n_analyzed,integer = TRUE)
  for(nm in c("variance_u","variance_w","cov_uw","sd_u","sd_w","ess_arm"))
    if(!nm %in% names(arms)) arms[[nm]] <- NA_real_
  for(nm in c("estimate_u","estimate_w","variance_u","variance_w","cov_uw","sd_u","sd_w","ess_arm")) {
    if(!is.numeric(arms[[nm]]) || any(!is.na(arms[[nm]]) & !is.finite(arms[[nm]])))
      stop("Invalid numeric summary column: ",nm,".")
  }
  if(anyNA(arms$estimate_u) || anyNA(arms$estimate_w)) stop("Both native and weighted point estimates are required.")
  for(nm in c("variance_u","variance_w","sd_u","sd_w"))
    if(any(arms[[nm]] < 0,na.rm = TRUE)) stop(nm," cannot be negative.")
  if(outcome == "binary" || (outcome == "survival" && any(arms$endpoint == "survival"))) {
    j <- if(outcome == "binary") rep(TRUE,nrow(arms)) else arms$endpoint == "survival"
    if(any(arms$estimate_u[j] < 0 | arms$estimate_u[j] > 1 | arms$estimate_w[j] < 0 | arms$estimate_w[j] > 1))
      stop("Risks and survival probabilities must lie in [0,1].")
  }
  if(outcome == "survival") {
    if(any(arms$endpoint == "survival")) maic_scalar(t0,"reported survival landmark",lower = .Machine$double.eps)
    if(any(arms$endpoint == "rmst")) {
      maic_scalar(tau,"reported RMST restriction",lower = .Machine$double.eps)
      j <- arms$endpoint == "rmst"
      if(any(arms$estimate_u[j] < 0 | arms$estimate_u[j] > tau | arms$estimate_w[j] < 0 | arms$estimate_w[j] > tau))
        stop("RMST estimates must lie in [0,tau].")
    }
  }
  if(!is.null(covariates) && !inherits(covariates,"maic_covariates")) stop("Invalid source covariate summaries.")
  if(!is.null(target) && !inherits(target,"maic_covariates")) stop("Invalid calibration target.")
  if(!is.na(ess_weighted)) maic_scalar(ess_weighted,"overall weighted ESS",lower = 1,upper = n_analyzed+1e-8)
  arms <- arms[c("arm","endpoint","n","estimate_u","estimate_w","variance_u","variance_w",
                 "cov_uw","sd_u","sd_w","ess_arm")]
  structure(list(outcome = outcome,n_total = n_total,n_analyzed = n_analyzed,arms = arms,
    covariates = covariates,t0 = t0,tau = tau,active_label = active_label,
    comparator_label = comparator_label,ess_weighted = ess_weighted,
    target = target,variance_convention = "fixed-weight HC0"),
    class = "maic_trial_summary")
}

trial_summary <- function(d,w,outcome,active,comparator,arm = "arm",
                          outcome_col = "Y",time_col = "time",status_col = "status",
                          t0 = NULL,tau = NULL,n_total = NULL,covariates = NULL,target = NULL) {
  outcome <- maic_outcome(outcome)
  maic_columns(d,arm)
  arms_in_data <- as.character(d[[arm]])
  if(anyNA(arms_in_data) || !setequal(unique(arms_in_data),c(active,comparator)) || active == comparator)
    stop("Data must contain exactly the specified active and common-comparator arms.")
  w <- maic_weights(w,nrow(d))
  if(outcome != "survival") maic_columns(d,outcome_col) else {
    maic_columns(d,c(time_col,status_col))
    if(is.null(t0)) t0 <- tau
    if(is.null(tau)) tau <- t0
    if(is.null(t0) || is.null(tau)) stop("Supply t0 and/or tau for survival outcomes.")
  }
  rows <- list()
  for(role in c("active","comparator")) {
    label <- if(role == "active") active else comparator
    j <- arms_in_data == label
    nj <- sum(j)
    if(nj < 2L) stop("Each trial arm needs at least two participants.")
    if(outcome == "survival") {
      u <- km_arm(d[[time_col]][j],d[[status_col]][j],rep(1,nj),t0,tau)
      v <- km_arm(d[[time_col]][j],d[[status_col]][j],w[j],t0,tau)
      for(e in c("survival","rmst")) rows[[length(rows)+1L]] <- data.frame(
        arm = role,endpoint = e,n = nj,estimate_u = unname(u$value[e]),estimate_w = unname(v$value[e]),
        variance_u = unname(u$variance[e]),variance_w = unname(v$variance[e]),
        cov_uw = cov_arm(u$IF[,e],v$IF[,e]),sd_u = NA_real_,sd_w = NA_real_,ess_arm = ESS(w[j]))
    } else {
      u <- maic_mean_arm(d[[outcome_col]][j],rep(1,nj),outcome == "binary")
      v <- maic_mean_arm(d[[outcome_col]][j],w[j],outcome == "binary")
      rows[[length(rows)+1L]] <- data.frame(arm = role,endpoint = if(outcome == "continuous") "mean" else "risk",
        n = nj,estimate_u = u$value,estimate_w = v$value,variance_u = u$variance,variance_w = v$variance,
        cov_uw = cov_arm(u$IF,v$IF),sd_u = stats::sd(d[[outcome_col]][j]),
        sd_w = v$sd,ess_arm = ESS(w[j]))
    }
  }
  new_maic_summary(outcome,do.call(rbind,rows),n_total,covariates,t0,tau,active,comparator,
                    ESS(w),target = target)
}

maic_trial_summary <- function(data,outcome,active,comparator,arm = "arm",
  outcome_col = "Y",time_col = "time",status_col = "status",target = NULL,weights = NULL,
  covariates = NULL,match_sd = NULL,t0 = NULL,tau = NULL,n_total = NULL,
  include_covariance = TRUE,include_weighted_sd = TRUE,balance_tolerance = 1e-6) {
  outcome <- maic_outcome(outcome)
  if(is.null(covariates) && !is.null(target)) covariates <- names(target$means)
  if(is.null(match_sd)) match_sd <- if(is.null(target)) character() else names(target$sds)[!is.na(target$sds)]
  aggregates <- if(is.null(covariates)) NULL else maic_covariate_summary(data,covariates,match_sd)
  fit <- maic_fit_weights(data,target,weights,balance_tolerance)
  report <- trial_summary(data,fit$weights,outcome,active,comparator,arm,outcome_col,
                          time_col,status_col,t0,tau,n_total,aggregates,target)
  if(!include_covariance) report$arms$cov_uw <- NA_real_
  if(!include_weighted_sd) report$arms$sd_w <- NA_real_
  w <- maic_weights(fit$weights,nrow(data))
  w_relative <- w * length(w)
  weight_five <- unname(stats::quantile(w_relative,c(0,0.25,0.5,0.75,1)))
  report$weight_diagnostics <- data.frame(
    n = length(w),ESS = ESS(w),rESS = ESS(w)/length(w),
    mean_weight = mean(w_relative),
    min_weight = weight_five[1],q1_weight = weight_five[2],
    median_weight = weight_five[3],q3_weight = weight_five[4],
    max_weight = weight_five[5])
  report$balance <- fit$balance
  report$effects <- maic_trial_contrasts(report)$effects
  report
}

maic_trial_contrasts <- function(report) {
  if(!inherits(report,"maic_trial_summary"))
    stop("report must be a maic_trial_summary object.")
  measures <- switch(report$outcome,continuous = "MD",
                     binary = c("RD","logRR","logOR"),
                     survival = c("SPD","RMSTD"))
  endpoint_for <- function(m) switch(m,MD = "mean",RD = "risk",logRR = "risk",
                                      logOR = "risk",SPD = "survival",RMSTD = "rmst")
  transform <- function(x,m) {
    if(m == "logRR") return(log(x))
    if(m == "logOR") return(qlogis(x))
    x
  }
  derivative <- function(x,m) {
    if(m == "logRR") return(1/x)
    if(m == "logOR") return(1/(x*(1-x)))
    rep(1,length(x))
  }
  effect_rows <- list()
  comparison <- paste(report$active_label,"vs",report$comparator_label)
  z <- stats::qnorm(0.975)
  for(m in measures) {
    e <- endpoint_for(m)
    a <- report$arms[report$arms$endpoint == e,,drop = FALSE]
    a <- a[match(c("active","comparator"),a$arm),,drop = FALSE]
    if(nrow(a) != 2L || anyNA(a$arm)) stop("Missing arm summary for ",m,".")
    u <- a$estimate_u
    w <- a$estimate_w
    boundary_u <- (m == "logRR" && any(u <= 0)) ||
                  (m == "logOR" && any(u <= 0 | u >= 1))
    boundary_w <- (m == "logRR" && any(w <= 0)) ||
                  (m == "logOR" && any(w <= 0 | w >= 1))
    valid <- c(native = !boundary_u,MAIC = !boundary_w)
    gradients <- list(native = if(valid["native"]) derivative(u,m) else rep(NA_real_,2),
                      MAIC = if(valid["MAIC"]) derivative(w,m) else rep(NA_real_,2))
    variance_native <- if(valid["native"]) sum(gradients$native^2 * a$variance_u) else NA_real_
    variance_maic <- if(valid["MAIC"]) sum(gradients$MAIC^2 * a$variance_w) else NA_real_
    for(method in c("native","MAIC")) {
      is_native <- method == "native"
      estimates <- if(is_native) u else w
      var <- if(is_native) variance_native else variance_maic
      ok <- valid[method] && is.finite(var) && var >= -1e-10
      est <- if(ok) transform(estimates[1],m)-transform(estimates[2],m) else NA_real_
      var <- if(ok) max(0,var) else NA_real_
      se <- if(ok) sqrt(var) else NA_real_
      lower <- if(ok) est-z*se else NA_real_
      upper <- if(ok) est+z*se else NA_real_
      ratio <- m %in% c("logRR","logOR")
      effect_rows[[length(effect_rows)+1L]] <- data.frame(
        comparison = comparison,measure = m,
        method = if(is_native) "Native (unadjusted)" else "MAIC-weighted",
        estimate = est,variance = var,SE = se,CI_lower = lower,CI_upper = upper,
        ratio = if(ratio && ok) exp(est) else NA_real_,
        ratio_lower = if(ratio && ok) exp(lower) else NA_real_,
        ratio_upper = if(ratio && ok) exp(upper) else NA_real_,
        note = if(!valid[method]) "Boundary risk; log contrast undefined" else
               if(!ok) "Variance unavailable" else "")
    }
  }
  list(effects = do.call(rbind,effect_rows))
}

print.maic_trial_summary <- function(x,...) {
  cat("Trial summary:",x$active_label,"versus",x$comparator_label,";",x$outcome,
      "; total n =",x$n_total,"\n")
  if(is.null(x$effects)) x$effects <- maic_trial_contrasts(x)$effects
  cat("\nNative and MAIC-weighted treatment effects (95% CIs):\n")
  print(x$effects,row.names = FALSE,...)
  cat("\nArm-level native and weighted summaries:\n")
  print(x$arms,row.names = FALSE,...)
  if(!is.null(x$weight_diagnostics)) {
    cat("\nMAIC weight diagnostics:\n")
    print(x$weight_diagnostics,row.names = FALSE,...)
  }
  if(!is.null(x$balance)) {
    cat("\nCovariate moment balance:\n")
    print(x$balance,row.names = FALSE,...)
  }
  invisible(x)
}

maic_ate_from_reports <- function(own,competitor,lambda,
                                  own_active = NULL,competitor_active = NULL,
                                  comparator = NULL) {
  if(!inherits(own,"maic_trial_summary") || !inherits(competitor,"maic_trial_summary"))
    stop("Both inputs must be trial summary reports generated by maic_trial_summary().")
  if(own$outcome != competitor$outcome)
    stop("The two reports must have the same outcome type.")
  outcome <- own$outcome
  if(is.null(own_active)) own_active <- own$active_label
  if(is.null(competitor_active)) competitor_active <- competitor$active_label
  if(is.null(comparator)) comparator <- own$comparator_label
  if(!identical(own_active,own$active_label) || !identical(competitor_active,competitor$active_label) ||
     !identical(comparator,own$comparator_label) ||
     !identical(comparator,competitor$comparator_label) || own_active == competitor_active)
    stop("Check own/competitor active-treatment labels and the common comparator.")
  if(outcome == "survival") {
    if(!isTRUE(all.equal(own$t0,competitor$t0,tolerance = 1e-10)) ||
       !isTRUE(all.equal(own$tau,competitor$tau,tolerance = 1e-10)))
      stop("Survival reports must use the same landmark t0 and restriction tau.")
  }
  n_own <- own$n_total
  n_competitor <- competitor$n_total
  maic_scalar(n_own,"own trial sample size",lower = 2,integer = TRUE)
  maic_scalar(n_competitor,"competitor trial sample size",lower = 2,integer = TRUE)
  maic_scalar(lambda,"mixture share for own population",lower = 0,upper = 1)
  endpoints <- switch(outcome,continuous = "mean",binary = "risk",
                      survival = c("survival","rmst"))
  extract_arm <- function(report,endpoint,role) {
    j <- which(report$arms$endpoint == endpoint & report$arms$arm == role)
    if(length(j) != 1L) stop("A report is missing an arm or endpoint: ",endpoint," / ",role)
    report$arms[j,,drop = FALSE]
  }
  vnames <- c("estimate_u","estimate_w","variance_u","variance_w","cov_uw")
  for(report in list(own,competitor)) {
    if(!all(vnames %in% names(report$arms)) ||
       any(!is.finite(as.matrix(report$arms[vnames]))))
      stop("Each report needs complete arm-level native/weighted estimates, variances and covariances.")
    if(!setequal(unique(report$arms$endpoint),endpoints))
      stop("Both reports must contain the required endpoints for the selected outcome.")
    if(any(report$arms$variance_u < 0 | report$arms$variance_w < 0))
      stop("Arm-level variances must be nonnegative.")
    bound <- sqrt(report$arms$variance_u * report$arms$variance_w)
    if(any(abs(report$arms$cov_uw) > bound + 1e-7*pmax(1,bound)))
      stop("An arm covariance is inconsistent with its native and weighted variances.")
  }
  measures <- switch(outcome,continuous = "MD",
                     binary = c("RD","logRR","logOR"),
                     survival = c("SPD","RMSTD"))
  measure_endpoint <- function(m) if(m == "MD") "mean" else if(m == "RMSTD") "rmst" else
    if(m == "SPD") "survival" else "risk"
  risk_transform <- function(x,m) {
    if(m == "logRR") return(log(x))
    if(m == "logOR") return(qlogis(x))
    x
  }
  risk_derivative <- function(x,m) {
    if(m == "logRR") return(1/x)
    if(m == "logOR") return(1/(x*(1-x)))
    rep(1,length(x))
  }
  effect_row <- function(v,m,method) {
    values <- v$mean
    variances <- v$variance
    if(m == "logRR" && any(values <= 0) ||
       m == "logOR" && any(values <= 0 | values >= 1))
      return(data.frame(measure = m,method = method,estimate = NA_real_,
                        variance = NA_real_,SE = NA_real_,CI_lower = NA_real_,
                        CI_upper = NA_real_,ratio = NA_real_,ratio_lower = NA_real_,
                        ratio_upper = NA_real_,note = "Boundary risk; log contrast undefined"))
    signs <- if(nrow(v) == 4L) c(1,-1,-1,1) else c(1,-1)
    theta <- sum(signs*risk_transform(values,m))
    var <- sum(risk_derivative(values,m)^2 * variances)
    if(!is.finite(var) || var < -1e-10) stop("Invalid effect variance.")
    var <- max(0,var)
    se <- sqrt(var)
    z <- stats::qnorm(0.975)
    lower <- theta-z*se
    upper <- theta+z*se
    is_ratio <- m %in% c("logRR","logOR")
    data.frame(measure = m,method = method,estimate = theta,
               variance = var,SE = se,CI_lower = lower,CI_upper = upper,
               ratio = if(is_ratio) exp(theta) else NA_real_,
               ratio_lower = if(is_ratio) exp(lower) else NA_real_,
               ratio_upper = if(is_ratio) exp(upper) else NA_real_,note = "")
  }
  arm_records <- list()
  result_rows <- list()
  component_rows <- list()
  for(endpoint in endpoints) {
    parts <- list(extract_arm(own,endpoint,"active"),
                  extract_arm(own,endpoint,"comparator"),
                  extract_arm(competitor,endpoint,"active"),
                  extract_arm(competitor,endpoint,"comparator"))
    arms <- do.call(rbind,parts)
    arm_data <- data.frame(trial = c("own","own","competitor","competitor"),
      treatment = c(own_active,comparator,competitor_active,comparator),
      endpoint = endpoint,n = arms$n,
      native = arms$estimate_u,weighted = arms$estimate_w,
      variance_native = arms$variance_u,variance_weighted = arms$variance_w,
      covariance = arms$cov_uw,
      sd_native = arms$sd_u,sd_weighted = arms$sd_w,
      ess_arm = arms$ess_arm)
    coeff_u <- c(lambda,lambda,1-lambda,1-lambda)
    coeff_w <- 1-coeff_u
    arm_data$pooled <- coeff_u*arm_data$native + coeff_w*arm_data$weighted
    arm_data$variance_pooled <- coeff_u^2*arm_data$variance_native +
      coeff_w^2*arm_data$variance_weighted +
      2*coeff_u*coeff_w*arm_data$covariance
    if(any(arm_data$variance_pooled < -1e-10)) stop("Negative pooled arm variance.")
    arm_data$variance_pooled <- pmax(arm_data$variance_pooled,0)
    arm_records[[endpoint]] <- arm_data
    options <- list(
      Bucher = data.frame(mean = arm_data$native,variance = arm_data$variance_native),
      MAIC_own = data.frame(mean = c(arm_data$native[1:2],arm_data$weighted[3:4]),
                           variance = c(arm_data$variance_native[1:2],arm_data$variance_weighted[3:4])),
      MAIC_competitor = data.frame(mean = c(arm_data$weighted[1:2],arm_data$native[3:4]),
                           variance = c(arm_data$variance_weighted[1:2],arm_data$variance_native[3:4])),
      MAIC_pooled = data.frame(mean = arm_data$pooled,variance = arm_data$variance_pooled))
    for(m in measures[vapply(measures,measure_endpoint,character(1)) == endpoint]) {
      for(method in names(options))
        result_rows[[length(result_rows)+1L]] <- effect_row(options[[method]],m,method)
      for(t in 1:2) for(state in c("native","weighted")) {
        which_arms <- if(t == 1L) 1:2 else 3:4
        e <- data.frame(mean = arm_data[[state]][which_arms],
                        variance = arm_data[[paste0("variance_",state)]][which_arms])
        row <- effect_row(e,m,paste0(if(t == 1L) "own" else "competitor","_",state))
        row$trial <- if(t == 1L) "own" else "competitor"
        row$component <- if(t == 1L) paste0(own_active," vs ",comparator) else paste0(competitor_active," vs ",comparator)
        component_rows[[length(component_rows)+1L]] <- row
      }
    }
  }
  results <- do.call(rbind,result_rows)
  results$lambda_own <- lambda
  results$n_own <- n_own
  results$n_competitor <- n_competitor
  results <- results[c("measure","method","estimate","SE","variance","CI_lower","CI_upper",
                       "ratio","ratio_lower","ratio_upper","lambda_own","n_own","n_competitor","note")]
  components <- do.call(rbind,component_rows)
  arm_level <- do.call(rbind,arm_records)
  diagnostics <- do.call(rbind,lapply(1:2,function(i) {
    report <- list(own,competitor)[[i]]
    dd <- report$weight_diagnostics
    get_weight_stat <- function(name) {
      if(is.null(dd) || !name %in% names(dd) || !nrow(dd)) NA_real_ else dd[[name]][1]
    }
    data.frame(trial = if(i == 1L) "own" else "competitor",direction = if(i == 1L) "Own to competitor" else "Competitor to own",
      active = report$active_label,n_total = report$n_total,n_analyzed = report$n_analyzed,
      ESS = if(is.null(dd)) report$ess_weighted else get_weight_stat("ESS"),
      rESS = if(is.null(dd)) report$ess_weighted/report$n_analyzed else get_weight_stat("rESS"),
      mean_weight = get_weight_stat("mean_weight"),
      min_weight = get_weight_stat("min_weight"),
      q1_weight = get_weight_stat("q1_weight"),
      median_weight = get_weight_stat("median_weight"),
      q3_weight = get_weight_stat("q3_weight"),
      max_weight = get_weight_stat("max_weight"))
  }))
  balance_tables <- lapply(1:2,function(i) {
    d <- list(own,competitor)[[i]]$balance
    if(is.null(d) || !nrow(d)) return(NULL)
    data.frame(trial = if(i == 1L) "own" else "competitor",direction = if(i==1L) "Own to competitor" else "Competitor to own",d)
  })
  balance <- do.call(rbind,balance_tables)
  structure(list(outcome = outcome,lambda = lambda,n_own = n_own,n_competitor = n_competitor,
    own_label = own_active,competitor_label = competitor_active,comparator = comparator,
    t0 = own$t0,tau = own$tau,
    estimates = results,trial_contrasts = components,arm_level = arm_level,
    diagnostics = diagnostics,balance = balance,
    variance_convention = "Fixed-weight/target-moment HC0; cov(native,weighted) included"),
    class = "maic_ate_result")
}

print.maic_ate_result <- function(x,...) {
  cat("\nReciprocal MAIC ATE (",x$own_label," vs ",x$competitor_label,")\n",sep = "")
  cat("Outcome:",x$outcome," | N own =",x$n_own,"| N competitor =",x$n_competitor,
      "| Own-population mixture share =",format(x$lambda,digits = 5),"\n")
  cat("\nTreatment effect estimates and 95% confidence intervals:\n")
  show <- x$estimates[c("measure","method","estimate","SE","CI_lower","CI_upper","ratio","ratio_lower","ratio_upper")]
  nums <- vapply(show,is.numeric,logical(1))
  show[nums] <- lapply(show[nums],round,digits = 4)
  print(show,row.names = FALSE,...)
  cat("\nReciprocal MAIC weight diagnostics (weights scaled to mean 1):\n")
  print(x$diagnostics[c("direction","n_total","ESS","rESS","mean_weight","min_weight",
                         "q1_weight","median_weight","q3_weight","max_weight")],
        row.names = FALSE,...)
  invisible(x)
}

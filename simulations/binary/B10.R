nsim <- 10000
seed <- 612
effect_measures <- c("RD","logRR","logOR")
output_file_size <- setNames(paste0("B10_binary_",effect_measures,"_sample_size_weighted.csv"),
                             effect_measures)
output_file_ess <- setNames(paste0("B10_binary_",effect_measures,"_ESS_weighted.csv"),
                            effect_measures)
include_age_squared <- TRUE
match_age_sd <- FALSE
n1 <- 150
n2 <- 300
mean_age1 <- 60
sd_age1 <- 8
p_female1 <- 0.50
mean_age2 <- 68
sd_age2 <- 8
p_female2 <- 0.7
lambda_size <- n1/(n1+n2)
q_C <- 0.8
age_center <- 40
b_age <- 0.05
b_female <- -0.12
b_A <- -2.10
b_B <- -2.50
b_ageA <- 0.03
b_femaleB <- 0.50
library(sandwich)
library(WeightIt)
set.seed(seed)
stopifnot(nsim>=1,nsim==as.integer(nsim),n1>=4,n2>=4,n1%%2==0,n2%%2==0,
          sd_age1>0,sd_age2>0,p_female1>=0,p_female1<=1,
          p_female2>=0,p_female2<=1,q_C>0,q_C<1,
          identical(effect_measures,c("RD","logRR","logOR")),
          !anyDuplicated(c(output_file_size,output_file_ess)))
population_risk <- function(active, mean_age, sd_age, p_female, intercept) {
  IA <- as.numeric(active=="A"); IB <- as.numeric(active=="B")
  risk_f <- function(f) {
    integrate(function(z) {
      age_c <- mean_age+sd_age*z-age_center
      eta <- intercept+b_age*age_c+b_female*f+b_A*IA+b_B*IB+
        b_ageA*age_c*IA+b_femaleB*f*IB
      plogis(eta)*dnorm(z)
    }, lower=-Inf, upper=Inf, rel.tol=1e-10,
       abs.tol=1e-12, subdivisions=1000)$value
  }
  (1-p_female)*risk_f(0)+p_female*risk_f(1)
}
b0 <- uniroot(function(intercept) {
  population_risk("C",mean_age1,sd_age1,p_female1,intercept)-q_C
}, interval=c(-40,40), tol=1e-11)$root
stopifnot(abs(population_risk("C",mean_age1,sd_age1,p_female1,b0)-q_C)<1e-8)
risk_P1 <- setNames(vapply(c("A","B","C"),function(t)
  population_risk(t,mean_age1,sd_age1,p_female1,b0),numeric(1)),c("A","B","C"))
risk_P2 <- setNames(vapply(c("A","B","C"),function(t)
  population_risk(t,mean_age2,sd_age2,p_female2,b0),numeric(1)),c("A","B","C"))
risk_target <- lambda_size*risk_P1+(1-lambda_size)*risk_P2
truth_effect <- function(p,effect_measure) {
  A <- unname(p["A"]); B <- unname(p["B"])
  switch(effect_measure,RD=A-B,
         logRR=log(A)-log(B),logOR=qlogis(A)-qlogis(B))
}
truth1 <- setNames(vapply(effect_measures,function(m) truth_effect(risk_P1,m),
                         numeric(1)),effect_measures)
truth2 <- setNames(vapply(effect_measures,function(m) truth_effect(risk_P2,m),
                         numeric(1)),effect_measures)
truth_size <- setNames(vapply(effect_measures,function(m) truth_effect(risk_target,m),
                             numeric(1)),effect_measures)
ps_formula <- if(include_age_squared) {
  S ~ age_z + I(age_z^2) + female
} else {
  S ~ age_z + female
}
sim_trial <- function(n,mean_age,sd_age,p_female,active) {
  age <- rnorm(n,mean_age,sd_age)
  female <- rbinom(n,1,p_female)
  arm <- sample(rep(c(active,"C"),each=n/2))
  IA <- as.numeric(arm=="A"); IB <- as.numeric(arm=="B")
  eta <- b0+b_age*(age-age_center)+b_female*female+b_A*IA+b_B*IB+
    b_ageA*(age-age_center)*IA+b_femaleB*female*IB
  Y <- rbinom(n,1,plogis(eta))
  data.frame(ID=seq_len(n),age=age,age_z=(age-mean_age1)/sd_age1,
             female=female,arm=arm,Y=Y)
}
MAIC <- function(the_data,id,match_mean,agg_means,agg_sds,
                 accuracy=1e-12) {
  X <- as.matrix(the_data[,match_mean,drop=FALSE])
  target <- agg_means
  match_sds <- which(!is.na(agg_sds))
  if(length(match_sds)) {
    X <- cbind(X,X[,match_sds,drop=FALSE]^2)
    target <- c(target,agg_means[match_sds]^2+agg_sds[match_sds]^2)
  }
  X <- sweep(X,2,target,"-")
  Answers <- weight(rep(0,ncol(X)),X,accuracy)
  w <- Answers$w/sum(Answers$w)
  if(Answers$converge!=0 || any(!is.finite(w)) || any(w<=0) ||
     max(abs(drop(crossprod(X,w))))>1e-5)
    stop("MAIC calibration failed convergence or moment balance.")
  the_data$weight.maic <- w
  list(the_data=the_data)
}
weight <- function(start,X,accuracy) {
  objective <- function(x,X) sum(exp(X %*% x))
  gradient <- function(x,X) drop(crossprod(X,exp(X %*% x)))
  fit <- optim(start,objective,gradient,method="BFGS",X=X,
               control=list(maxit=100000,reltol=accuracy))
  list(w=drop(exp(X %*% fit$par)),alpha=fit$par,converge=fit$convergence)
}
ESS <- function(weights) sum(weights)^2/sum(weights^2)
glm_risks <- function(fit,X) {
  if(!fit$converged || any(!is.finite(coef(fit)))) stop("Outcome GLM failed.")
  p <- plogis(drop(X %*% coef(fit)))
  if(any(p<=0 | p>=1)) stop("Outcome GLM has a boundary risk.")
  J <- X*p*(1-p)
  V <- J %*% vcovHC(fit,type="HC0") %*% t(J)
  if(any(!is.finite(V))) stop("Invalid GLM risk covariance.")
  list(p=p,V=diag(V))
}
wt_glm_eff <- function(Y_trt,Y_ctrl,w_trt,w_ctrl) {
  df <- data.frame(Y=c(Y_trt,Y_ctrl),
                   T=c(rep(1,length(Y_trt)),rep(0,length(Y_ctrl))),
                   w=c(w_trt,w_ctrl))
  if(any(!is.finite(df$w)) || any(df$w<=0)) stop("Invalid outcome weights.")
  if(length(unique(Y_trt))<2 || length(unique(Y_ctrl))<2)
    stop("Zero/all-event arm: ordinary logistic estimate is on the boundary.")
  fit <- withCallingHandlers(
    glm(Y~T,family=binomial(link="logit"),data=df,weights=w),
    warning=function(e) if(grepl("non-integer #successes",conditionMessage(e),fixed=TRUE))
      invokeRestart("muffleWarning"))
  risks <- glm_risks(fit,rbind(c(1,1),c(1,0)))
  c(pT=risks$p[1],pC=risks$p[2],VT=risks$V[1],VC=risks$V[2])
}
cov_arm <- function(Y,w) {
  pw <- weighted.mean(Y,w)
  pw*(1-pw)/length(Y)
}
trial_summary <- function(d,target_means,target_sds,active,native=NULL) {
  fit <- MAIC(d,"ID",c("age_z","female"),target_means,target_sds)
  w <- fit$the_data$weight.maic
  T <- d$arm==active; C <- d$arm=="C"
  u <- if(is.null(native)) wt_glm_eff(d$Y[T],d$Y[C],rep(1,sum(T)),rep(1,sum(C))) else native
  if(inherits(u,"error")) stop(conditionMessage(u))
  v <- wt_glm_eff(d$Y[T],d$Y[C],w[T],w[C])
  c(pTu=unname(u["pT"]),pCu=unname(u["pC"]),
    pTw=unname(v["pT"]),pCw=unname(v["pC"]),
    VTu=unname(u["VT"]),VCu=unname(u["VC"]),
    VTw=unname(v["VT"]),VCw=unname(v["VC"]),
    CovT=cov_arm(d$Y[T],w[T]),CovC=cov_arm(d$Y[C],w[C]),
    ESS=ESS(w),rESS=ESS(w)/nrow(d))
}
anchored_eff <- function(p,V,effect_measure) {
  signs <- c(1,-1,-1,1)
  if(any(!is.finite(p)) || any(!is.finite(V)) || any(V<0))
    stop("Invalid arm risks or variances.")
  if(effect_measure=="RD") {
    estimate <- sum(signs*p); variance <- sum(V)
    SE <- sqrt(variance); lower <- estimate-1.96*SE; upper <- estimate+1.96*SE
  } else {
    if(any(p<=0 | p>=1)) stop("Undefined log RR/OR at a boundary risk.")
    is_rr <- effect_measure=="logRR"
    link_p <- if(is_rr) log(p) else qlogis(p)
    derivative <- if(is_rr) 1/p else 1/(p*(1-p))
    estimate <- sum(signs*link_p)
    variance <- sum(V*derivative^2)
    SE <- sqrt(variance); lower <- estimate-1.96*SE; upper <- estimate+1.96*SE
  }
  out <- c(estimate=estimate,variance=variance,SE=SE,lower=lower,upper=upper)
  if(any(!is.finite(out)) || SE<=0) stop("Invalid effect, SE, or CI.")
  out
}
store_effect <- function(row,method,out) {
  if(inherits(out,"error")) row[[paste0("error_",method)]] <- conditionMessage(out) else {
    for(nm in names(out)) row[[paste0(nm,"_",method)]] <- unname(out[nm])
    row[[paste0("failed_",method)]] <- FALSE
  }
  row
}
make_results <- function(effect_measure) {
  results <- data.frame(simulation=seq_len(nsim),n1=n1,n2=n2,
    effect_measure=effect_measure,q_C=q_C,b0=b0,lambda=NA_real_,
    truth=unname(truth_size[effect_measure]),truth_P1=unname(truth1[effect_measure]),
    truth_P2=unname(truth2[effect_measure]),truth_sample_size=unname(truth_size[effect_measure]))
  for(nm in c("ESS_12","ESS_21","rESS_12","rESS_21","covariance_1","covariance_2"))
    results[[nm]] <- NA_real_
  for(method in c("maic","iptw","unadjusted")) {
    for(prefix in c("estimate_","variance_","SE_","lower_","upper_"))
      results[[paste0(prefix,method)]] <- NA_real_
    results[[paste0("failed_",method)]] <- TRUE
    results[[paste0("error_",method)]] <- ""
  }
  results
}
results <- setNames(lapply(effect_measures,make_results),effect_measures)
results_sample_size <- results
results_ess <- results
for(m in effect_measures) {
  write.table(results[[m]][FALSE,],file=output_file_size[m],sep=",",row.names=FALSE)
  write.table(results[[m]][FALSE,],file=output_file_ess[m],sep=",",row.names=FALSE)
}
for(r in seq_len(nsim)) {
  trial1 <- sim_trial(n1,mean_age1,sd_age1,p_female1,"A")
  trial2 <- sim_trial(n2,mean_age2,sd_age2,p_female2,"B")
  target1 <- c(mean(trial1$age_z),mean(trial1$female))
  target2 <- c(mean(trial2$age_z),mean(trial2$female))
  sds1 <- c(if(match_age_sd) sqrt(mean((trial1$age_z-target1[1])^2)) else NA_real_,NA)
  sds2 <- c(if(match_age_sd) sqrt(mean((trial2$age_z-target2[1])^2)) else NA_real_,NA)
  u1 <- tryCatch(wt_glm_eff(trial1$Y[trial1$arm=="A"],trial1$Y[trial1$arm=="C"],
                           rep(1,n1/2),rep(1,n1/2)),error=identity)
  u2 <- tryCatch(wt_glm_eff(trial2$Y[trial2$arm=="B"],trial2$Y[trial2$arm=="C"],
                           rep(1,n2/2),rep(1,n2/2)),error=identity)
  s1 <- tryCatch(trial_summary(trial1,target2,sds2,"A",native=u1),error=identity)
  s2 <- tryCatch(trial_summary(trial2,target1,sds1,"B",native=u2),error=identity)
  maic_ok <- !inherits(s1,"error") && !inherits(s2,"error")
  lambda_ess <- if(maic_ok) unname(s2["ESS"]/(s1["ESS"]+s2["ESS"])) else NA_real_
  combined <- rbind(transform(trial1,trial=1),transform(trial2,trial=2))
  combined$S <- as.integer(combined$trial==1)
  combined$arm_A <- as.integer(combined$arm=="A")
  combined$arm_B <- as.integer(combined$arm=="B")
  W_fit <- tryCatch(weightit(ps_formula,data=combined,method="glm",
                            estimand="ATE",stabilize=FALSE),error=identity)
  iptw <- tryCatch({
    if(inherits(W_fit,"error")) stop(conditionMessage(W_fit))
    combined$ipw <- W_fit$weights
    if(any(!is.finite(combined$ipw)) || any(combined$ipw<=0)) stop("Invalid IPTW weights.")
    groups <- interaction(combined$trial,combined$arm,drop=TRUE)
    if(any(vapply(split(combined$Y,groups),function(y) length(unique(y))<2,logical(1))))
      stop("Zero/all-event arm: ordinary logistic estimate is on the boundary.")
    fit_ipw <- withCallingHandlers(
      glm(Y~arm_A+arm_B+as.factor(trial),family=binomial(link="logit"),
          data=combined,weights=ipw),
      warning=function(e) if(grepl("non-integer #successes",conditionMessage(e),fixed=TRUE))
        invokeRestart("muffleWarning"))
    newdata <- data.frame(arm_A=c(1,0,0,0),arm_B=c(0,0,1,0),trial=c(1,1,2,2))
    X <- model.matrix(~arm_A+arm_B+as.factor(trial),data=newdata)
    glm_risks(fit_ipw,X)
  },error=identity)
  unadjusted <- tryCatch({
    if(inherits(u1,"error")) stop(conditionMessage(u1))
    if(inherits(u2,"error")) stop(conditionMessage(u2))
    list(p=c(u1["pT"],u1["pC"],u2["pT"],u2["pC"]),
         V=c(u1["VT"],u1["VC"],u2["VT"],u2["VC"]))
  },error=identity)
  for(scheme in c("sample_size","ess")) {
    lambda <- if(scheme=="sample_size") lambda_size else lambda_ess
    if(maic_ok) {
      p <- c(lambda*s1["pTu"]+(1-lambda)*s1["pTw"],
             lambda*s1["pCu"]+(1-lambda)*s1["pCw"],
             lambda*s2["pTw"]+(1-lambda)*s2["pTu"],
             lambda*s2["pCw"]+(1-lambda)*s2["pCu"])
      V <- c(lambda^2*s1["VTu"]+(1-lambda)^2*s1["VTw"]+2*lambda*(1-lambda)*s1["CovT"],
             lambda^2*s1["VCu"]+(1-lambda)^2*s1["VCw"]+2*lambda*(1-lambda)*s1["CovC"],
             lambda^2*s2["VTw"]+(1-lambda)^2*s2["VTu"]+2*lambda*(1-lambda)*s2["CovT"],
             lambda^2*s2["VCw"]+(1-lambda)^2*s2["VCu"]+2*lambda*(1-lambda)*s2["CovC"])
    }
    for(m in effect_measures) {
      row <- results[[m]][r,,drop=FALSE]
      row$lambda <- lambda
      if(!inherits(s1,"error")) row[,c("ESS_12","rESS_12")] <- s1[c("ESS","rESS")]
      if(!inherits(s2,"error")) row[,c("ESS_21","rESS_21")] <- s2[c("ESS","rESS")]
      if(maic_ok) {
        row <- store_effect(row,"maic",tryCatch(anchored_eff(p,V,m),error=identity))
        row$covariance_1 <- unname(s1["CovT"]+s1["CovC"])
        row$covariance_2 <- unname(s2["CovT"]+s2["CovC"])
      } else row$error_maic <- paste(c(
        if(inherits(s1,"error")) paste0("P1 to P2: ",conditionMessage(s1)),
        if(inherits(s2,"error")) paste0("P2 to P1: ",conditionMessage(s2))),collapse="; ")
      iptw_eff <- tryCatch({
        if(inherits(iptw,"error")) stop(conditionMessage(iptw))
        anchored_eff(iptw$p,iptw$V,m)
      },error=identity)
      unadjusted_eff <- tryCatch({
        if(inherits(unadjusted,"error")) stop(conditionMessage(unadjusted))
        anchored_eff(unadjusted$p,unadjusted$V,m)
      },error=identity)
      row <- store_effect(row,"iptw",iptw_eff)
      row <- store_effect(row,"unadjusted",unadjusted_eff)
      if(scheme=="sample_size") results_sample_size[[m]][r,] <- row else
        results_ess[[m]][r,] <- row
      file <- if(scheme=="sample_size") output_file_size[m] else output_file_ess[m]
      write.table(row,file=file,sep=",",row.names=FALSE,col.names=FALSE,append=TRUE)
    }
  }
}

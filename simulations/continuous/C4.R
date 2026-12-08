nsim <- 10000
seed <- 612
output_file_size <- "C4_continuous_sample_size_weighted.csv"
output_file_ess <- "C4_continuous_ESS_weighted.csv"
include_age_squared <- TRUE
match_age_sd <- FALSE
n1 <- 150
n2 <- 300
mean_age1 <- 60
sd_age1 <- 8
p_female1 <- 0.50
mean_age2 <- 62
sd_age2 <- 8
p_female2 <- 0.55
lambda_size <- n1/(n1+n2)
b0 <- 27
b_age <- -0.20
b_female <- 2
b_A <- 8
b_B <- 5
b_ageA <- 0.10
b_femaleB <- -1
age_center <- 40
sigma <- 5
library(dplyr)
library(sandwich)
library(limSolve)
library(WeightIt)
set.seed(seed)
stopifnot(nsim>=1, nsim==as.integer(nsim), n1>=4, n2>=4,
          n1%%2==0, n2%%2==0, sd_age1>0, sd_age2>0, sigma>0,
          p_female1>=0, p_female1<=1, p_female2>=0, p_female2<=1,
          output_file_size!=output_file_ess)
truth1 <- b_A-b_B+b_ageA*(mean_age1-age_center)-b_femaleB*p_female1
truth2 <- b_A-b_B+b_ageA*(mean_age2-age_center)-b_femaleB*p_female2
truth_size <- lambda_size*truth1+(1-lambda_size)*truth2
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
  Y <- b0+b_age*(age-age_center)+b_female*female+b_A*IA+b_B*IB+
    b_ageA*(age-age_center)*IA+b_femaleB*female*IB+rnorm(n,0,sigma)
  data.frame(ID=seq_len(n),age=age,age_z=(age-mean_age1)/sd_age1,female=female,arm=arm,Y=Y)
}
MAIC<-function(the_data, id, match_mean, agg_means, agg_sds,
               accuracy=sqrt(.Machine$double.eps)) {
  the_data_o<-the_data
  match_sds<-which(1*(is.na(agg_sds))==0)
  also_match_var<-match_mean[match_sds]
  vars_keep<-c(id, match_mean)
  the_data_m<-dplyr::select(the_data, vars_keep)
  complete_case<-complete.cases(the_data_m)
  the_data_m<-na.omit(the_data_m)
  if(length(also_match_var)>0) {
    the_data_v<-dplyr::select(the_data_m, also_match_var)
    the_data_v<-the_data_v^2
    sq_list<-paste(also_match_var, "sq", sep="_")
    colnames(the_data_v)<-sq_list
    the_data_m<-cbind(the_data_m, the_data_v)
  }
  M1<-matrix(agg_means, nrow=nrow(the_data_m), ncol=length(match_mean), byrow=TRUE)
  if(length(also_match_var)>0) {
    mom2<-agg_means^2+agg_sds^2
    mom2<-mom2[!is.na(mom2)]
    M2<-matrix(mom2, nrow=nrow(the_data_m), ncol=length(also_match_var), byrow=TRUE)
    M1<-cbind(M1, M2)
  }
  the_data_m[, 2:ncol(the_data_m)]<-the_data_m[, 2:ncol(the_data_m)]-M1
  X<-as.matrix(the_data_m[, 2:ncol(the_data_m)])
  start<-rep(0, ncol(X))
  Answers<-weight(start, X, accuracy)
  the_data_o$weight.maic<-0
  the_data_o$weight.maic[which(1*(complete_case)==1)]<-Answers$w
  the_data_o$weight.maic<-the_data_o$weight.maic/sum(the_data_o$weight.maic)
  n_complete_obs<-nrow(X)
  A_mat<-diag(n_complete_obs)
  B_vec<-rep(0, n_complete_obs)
  E_mat<-rbind(rep(1, n_complete_obs), t(X))
  F_vec<-c(1, rep(0, ncol(X)))
  G_mat<-A_mat
  H_vec<-rep(0, n_complete_obs)
  weights_optimal<-lsei(A=A_mat, B=B_vec, E=E_mat, F=F_vec, G=G_mat, H=H_vec)$X
  the_data_o$weight.opt<-0
  the_data_o$weight.opt[which(1*(complete_case)==1)]<-weights_optimal
  return(list(the_data=the_data_o))
}
weight<-function(start, X, accuracy) {
  objective<-function(x, X) return(sum(exp(X%*%x)))
  gradient<-function(x, X) return(t(exp(X%*%x))%*%X)
  max_res<-optim(par=start, fn=objective, gr=gradient, method="BFGS", X=X,
                 control=list(maxit=100000, reltol=accuracy))
  weights<-exp(X%*%max_res$par)
  L<-list(weights, max_res$par, max_res$convergence)
  names(L)<-c("w", "alpha", "converge")
  return(L)
}
ESS<-function(weights) ((sum(weights))^2)/sum(weights^2)
wt_lm_eff <- function(Y_trt,Y_ctrl,w_trt,w_ctrl) {
  d <- data.frame(Y=c(Y_trt,Y_ctrl),
                  T=c(rep(1,length(Y_trt)),rep(0,length(Y_ctrl))),
                  w=c(w_trt,w_ctrl))
  fit <- lm(Y~T,data=d,weights=w)
  c(delta=unname(coef(fit)["T"]),var=unname(vcovHC(fit,type="HC0")["T","T"]))
}
cov_arm <- function(Y,w) {
  mu_w <- weighted.mean(Y,w)
  sum(w*(Y-mu_w)^2)/(length(Y)*sum(w))
}
trial_summary <- function(d,target_means,target_sds,active) {
  fit <- MAIC(d,"ID",c("age_z","female"),target_means,target_sds)
  w <- fit$the_data$weight.maic
  if(any(!is.finite(w)) || any(w<=0)) stop("Invalid MAIC weights.")
  T <- d$arm==active; C <- d$arm=="C"
  u <- wt_lm_eff(d$Y[T],d$Y[C],rep(1,sum(T)),rep(1,sum(C)))
  v <- wt_lm_eff(d$Y[T],d$Y[C],w[T],w[C])
  ess <- ESS(w)
  c(Du=unname(u["delta"]),Dw=unname(v["delta"]),
    Vu=unname(u["var"]),Vw=unname(v["var"]),
    Cov=cov_arm(d$Y[T],w[T])+cov_arm(d$Y[C],w[C]),ESS=ess,rESS=ess/nrow(d))
}
results <- data.frame(simulation=seq_len(nsim),n1=n1,n2=n2,lambda=NA_real_,
                      truth=truth_size,truth_P1=truth1,truth_P2=truth2,
                      truth_sample_size=truth_size)
for(nm in c("estimate_maic","variance_maic","SE_maic","ESS_12","ESS_21",
            "rESS_12","rESS_21","covariance_1","covariance_2",
            "estimate_iptw","variance_iptw","SE_iptw",
            "estimate_unadjusted","variance_unadjusted","SE_unadjusted"))
  results[[nm]] <- NA_real_
results$failed_maic <- results$failed_iptw <- results$failed_unadjusted <- TRUE
results$error_maic <- results$error_iptw <- results$error_unadjusted <- ""
for(method in c("maic","iptw","unadjusted")) {
  results[[paste0("lower_",method)]] <- NA_real_
  results[[paste0("upper_",method)]] <- NA_real_
}
results_sample_size <- results
results_ess <- results
write.table(results[FALSE,],file=output_file_size,sep=",",row.names=FALSE)
write.table(results[FALSE,],file=output_file_ess,sep=",",row.names=FALSE)
for(r in seq_len(nsim)) {
  trial1 <- sim_trial(n1,mean_age1,sd_age1,p_female1,"A")
  trial2 <- sim_trial(n2,mean_age2,sd_age2,p_female2,"B")
  target1 <- c(mean(trial1$age_z),mean(trial1$female))
  target2 <- c(mean(trial2$age_z),mean(trial2$female))
  sds1 <- c(if(match_age_sd) sqrt(mean((trial1$age_z-target1[1])^2)) else NA_real_, NA)
  sds2 <- c(if(match_age_sd) sqrt(mean((trial2$age_z-target2[1])^2)) else NA_real_, NA)
  s1 <- tryCatch(trial_summary(trial1,target2,sds2,"A"),error=identity)
  s2 <- tryCatch(trial_summary(trial2,target1,sds1,"B"),error=identity)
  maic_ok <- !inherits(s1,"error") && !inherits(s2,"error")
  lambda_ess <- if(maic_ok) unname(s2["ESS"]/(s1["ESS"]+s2["ESS"])) else NA_real_
  combined <- rbind(transform(trial1,trial=1),transform(trial2,trial=2))
  combined$S <- as.integer(combined$trial==1)
  combined$arm_A <- as.integer(combined$arm=="A")
  combined$arm_B <- as.integer(combined$arm=="B")
  W_fit <- tryCatch(weightit(ps_formula,data=combined,method="glm",
                            estimand="ATE",stabilize=FALSE),error=identity)
  for(scheme in c("sample_size","ess")) {
    row <- results[r,,drop=FALSE]
    lambda <- if(scheme=="sample_size") lambda_size else lambda_ess
    row$lambda <- lambda
    row$truth <- truth_size
    if(!inherits(s1,"error")) row[,c("ESS_12","rESS_12")] <- s1[c("ESS","rESS")]
    if(!inherits(s2,"error")) row[,c("ESS_21","rESS_21")] <- s2[c("ESS","rESS")]
    if(maic_ok) {
      estimate <- lambda*(s1["Du"]-s2["Dw"])+(1-lambda)*(s1["Dw"]-s2["Du"])
      variance <- lambda^2*(s1["Vu"]+s2["Vw"])+
        (1-lambda)^2*(s1["Vw"]+s2["Vu"])+
        2*lambda*(1-lambda)*(s1["Cov"]+s2["Cov"])
      if(is.finite(estimate) && is.finite(variance) && variance>0) {
        row[,c("estimate_maic","variance_maic","SE_maic")] <- c(estimate,variance,sqrt(variance))
        row[,c("covariance_1","covariance_2")] <- c(s1["Cov"],s2["Cov"])
        row$failed_maic <- FALSE
      } else row$error_maic <- "Invalid estimate or variance."
    } else row$error_maic <- paste(c(
      if(inherits(s1,"error")) paste0("P1 to P2: ",conditionMessage(s1)),
      if(inherits(s2,"error")) paste0("P2 to P1: ",conditionMessage(s2))),collapse="; ")
    tryCatch({
      if(inherits(W_fit,"error")) stop(conditionMessage(W_fit))
      combined$ipw <- W_fit$weights
      if(any(!is.finite(combined$ipw)) || any(combined$ipw<=0)) stop("Invalid IPTW weights.")
      fit_ipw <- lm(Y~arm_A+arm_B+as.factor(trial),data=combined,weights=ipw)
      V <- vcovHC(fit_ipw,type="HC0")
      estimate <- unname(coef(fit_ipw)["arm_A"]-coef(fit_ipw)["arm_B"])
      variance <- V["arm_A","arm_A"]+V["arm_B","arm_B"]-2*V["arm_A","arm_B"]
      if(!is.finite(estimate) || !is.finite(variance) || variance<=0) stop("Invalid IPTW estimate or variance.")
      row[,c("estimate_iptw","variance_iptw","SE_iptw")] <- c(estimate,variance,sqrt(variance))
      row$failed_iptw <- FALSE
    },error=function(e) row$error_iptw <<- conditionMessage(e))
    tryCatch({
      u1 <- wt_lm_eff(trial1$Y[trial1$arm=="A"],trial1$Y[trial1$arm=="C"],rep(1,n1/2),rep(1,n1/2))
      u2 <- wt_lm_eff(trial2$Y[trial2$arm=="B"],trial2$Y[trial2$arm=="C"],rep(1,n2/2),rep(1,n2/2))
      estimate <- u1["delta"]-u2["delta"]; variance <- u1["var"]+u2["var"]
      if(!is.finite(estimate) || !is.finite(variance) || variance<=0) stop("Invalid unadjusted estimate or variance.")
      row[,c("estimate_unadjusted","variance_unadjusted","SE_unadjusted")] <- c(estimate,variance,sqrt(variance))
      row$failed_unadjusted <- FALSE
    },error=function(e) row$error_unadjusted <<- conditionMessage(e))
    for(method in c("maic","iptw","unadjusted")) {
      row[[paste0("lower_",method)]] <- row[[paste0("estimate_",method)]]-1.96*row[[paste0("SE_",method)]]
      row[[paste0("upper_",method)]] <- row[[paste0("estimate_",method)]]+1.96*row[[paste0("SE_",method)]]
    }
    if(scheme=="sample_size") results_sample_size[r,] <- row else results_ess[r,] <- row
  }
  write.table(results_sample_size[r,],file=output_file_size,sep=",",row.names=FALSE,
              col.names=FALSE,append=TRUE)
  write.table(results_ess[r,],file=output_file_ess,sep=",",row.names=FALSE,
              col.names=FALSE,append=TRUE)
}

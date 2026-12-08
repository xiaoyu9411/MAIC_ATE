outcome <- "binary"
own_ipd_file <- "trial1_A_C_binary.csv"
competitor_ipd_file <- "trial2_B_C_binary.csv"

arm_col <- "arm"
own_active <- "A"
competitor_active <- "B"
comparator <- "C"
outcome_col <- "Y"

covariates <- c("Age", "Female")
match_sd <- "Age"
n_own <- 150
n_competitor <- 300
lambda <- n_own / (n_own + n_competitor)

source("MAIC_functions.R")

d1 <- utils::read.csv(own_ipd_file, stringsAsFactors = FALSE)
d2 <- utils::read.csv(competitor_ipd_file, stringsAsFactors = FALSE)
n1 <- nrow(d1)
n2 <- nrow(d2)

target1 <- maic_covariate_summary(d1, covariates, match_sd = match_sd)
target2 <- maic_covariate_summary(d2, covariates, match_sd = match_sd)

fit1 <- maic_fit_weights(d1, target2, weights = NULL, balance_tolerance = 1e-6)
fit2 <- maic_fit_weights(d2, target1, weights = NULL, balance_tolerance = 1e-6)

report1 <- maic_trial_summary(
  data = d1, outcome = outcome, active = own_active, comparator = comparator,
  arm = arm_col, outcome_col = outcome_col,
  target = target2, weights = fit1$weights,
  covariates = covariates, match_sd = match_sd
)
report2 <- maic_trial_summary(
  data = d2, outcome = outcome, active = competitor_active, comparator = comparator,
  arm = arm_col, outcome_col = outcome_col,
  target = target1, weights = fit2$weights,
  covariates = covariates, match_sd = match_sd
)
report1$balance <- fit1$balance
report2$balance <- fit2$balance

ate <- maic_ate_from_reports(
  own = report1, competitor = report2, lambda = lambda,
  own_active = own_active, competitor_active = competitor_active, comparator = comparator
)

cat("\nCovariate summaries and MAIC weight diagnostics\n")
print(ate$diagnostics, row.names = FALSE)



library(WeightIt)
library(sandwich)

dall <- rbind(d1, d2)
dall$S <- rep(c(1L, 0L), c(n1, n2))
dall$az <- (dall$Age - mean(d1$Age)) / stats::sd(d1$Age)

ipw_fit <- WeightIt::weightit(S ~ az + I(az^2) + Female, data = dall,
                              method = "glm", estimand = "ATE")
dall$ipw <- ipw_fit$weights

cell_levels <- c(paste0("1", c(own_active, comparator)),
                 paste0("2", c(competitor_active, comparator)))
dall$cell <- factor(paste0(ifelse(dall$S == 1L, "1", "2"), dall[[arm_col]]),
                    levels = cell_levels)

out_fit <- stats::glm(
  stats::reformulate("cell", response = outcome_col, intercept = FALSE),
  family = stats::binomial(link = "logit"), weights = ipw, data = dall
)
b <- stats::coef(out_fit)
vb <- diag(sandwich::vcovHC(out_fit, type = "HC0"))
p_ipw <- stats::plogis(b)
V_ipw <- (p_ipw * (1 - p_ipw))^2 * vb

ipw_effect <- function(measure) {
  if(measure == "RD") {
    value <- p_ipw
    deriv <- rep(1, length(p_ipw))
  } else if(measure == "logRR") {
    value <- log(p_ipw)
    deriv <- 1 / p_ipw
  } else if(measure == "logOR") {
    value <- stats::qlogis(p_ipw)
    deriv <- 1 / (p_ipw * (1 - p_ipw))
  } else stop("Unsupported binary effect measure.")
  estimate <- sum(c(1, -1, -1, 1) * unname(value))
  variance <- sum(deriv^2 * V_ipw)
  SE <- sqrt(variance)
  z <- stats::qnorm(0.975)
  data.frame(measure = measure, method = "IPW_pooled", estimate = estimate,
             SE = SE, variance = variance,
             CI_lower = estimate - z * SE, CI_upper = estimate + z * SE)
}

ipw_results <- do.call(rbind, lapply(c("RD", "logRR", "logOR"), ipw_effect))
results <- rbind(
  ate$estimates[c("measure", "method", "estimate", "SE", "variance", "CI_lower", "CI_upper")],
  ipw_results[c("measure", "method", "estimate", "SE", "variance", "CI_lower", "CI_upper")]
)
results$method <- factor(results$method,
  levels = c("Bucher", "MAIC_own", "MAIC_competitor", "MAIC_pooled", "IPW_pooled"))
results <- results[order(match(results$measure, c("RD", "logRR", "logOR")), results$method), ]
rownames(results) <- NULL

cat("\nEffect of ", own_active, " versus ", competitor_active, "\n", sep = "")
print(transform(results,
  estimate = round(estimate, 2), SE = round(SE, 2),
  variance = round(variance, 2), CI_lower = round(CI_lower, 2),
  CI_upper = round(CI_upper, 2)), row.names = FALSE)


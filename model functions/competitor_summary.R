

# ------------------- INPUTS -------------------
outcome <- "binary"                  # "continuous", "binary", or "survival"
trial_file <- "trial2_B_C_binary.csv"   # IPD for the trial you are summarizing
report_file <- "trial2_report_binary.rds"   # full aggregate report
arm_summary_file <- "trial2_arm_level_binary.csv"  # summary file for ATE_summary.R
covariate_summary_file <- "trial2_covariates_binary.csv"

arm_col <- "arm"                     # column containing treatment-arm labels
active <- "B"                        # active treatment in THIS trial
comparator <- "C"                    # common comparator in THIS trial
outcome_col <- "Y"                   # continuous outcome or binary outcome (0/1)
time_col <- "time"                      # survival only
status_col <- "status"                  # survival only
t0 <- 5                                 # survival only, survival probability landmark
tau <- 5                                # survival only, time point for RMST

# Aggregate covariate summaries for the OPPOSITE (target) trial.
# Names must match the covariate column names in this trial's dataset.
# Match all supplied means; use NA for covariates without SD matching.
target_means <- c(Age = 59.0810812128955, Female = 0.526666666666667)
target_sds <- c(Age = 7.77573384836973, Female = NA_real_)
target_covariate_n <- 150            # target trial sample size for these summaries

source("MAIC_functions.R")

# ------------------- RUN ANALYSIS -------------------
local_data <-  read.csv(trial_file, stringsAsFactors = FALSE)
opposite_target <- new_maic_covariates(
  means = target_means,
  sds = target_sds,
  n = target_covariate_n
)
local_report <- maic_trial_summary(
  data = local_data,
  outcome = outcome,
  active = active,
  comparator = comparator,
  arm = arm_col,
  outcome_col = outcome_col,
  time_col = time_col,
  status_col = status_col,
  target = opposite_target,
  t0 = if(outcome == "survival") t0 else NULL,
  tau = if(outcome == "survival") tau else NULL
)
saveRDS(local_report, report_file)
arm_summary <- local_report$arms[,setdiff(names(local_report$arms),c("sd_u","sd_w","ess_arm")),drop = FALSE]
arm_summary$outcome <- local_report$outcome
arm_summary$n_total <- local_report$n_total
arm_summary$active_label <- local_report$active_label
arm_summary$comparator_label <- local_report$comparator_label
if(outcome == "survival") {
  arm_summary$t0 <- local_report$t0
  arm_summary$tau <- local_report$tau
}
arm_summary$ess_weighted <- local_report$ess_weighted
metadata_fields <- c("outcome", "n_total", "active_label", "comparator_label",
                     if(outcome == "survival") c("t0", "tau"), "ess_weighted")
metadata_fields <- intersect(metadata_fields, names(arm_summary))
arm_summary <- arm_summary[,c(metadata_fields,
                             setdiff(names(arm_summary), metadata_fields)),drop = FALSE]
if(nrow(arm_summary) > 1L) {
  for(nm in metadata_fields) arm_summary[[nm]][-1L] <- NA
}
 write.csv(arm_summary,arm_summary_file,row.names = FALSE,na = "")
if(!is.null(local_report$covariates)) {
  covariate_summary <- data.frame(
    covariate = names(local_report$covariates$means),
    mean = unname(local_report$covariates$means),
    sd = unname(local_report$covariates$sds),
    n = local_report$covariates$n
  )
   write.csv(covariate_summary,covariate_summary_file,row.names = FALSE,na = "")
}
print(local_report)
effects_file <- if(grepl("\\.[rR][dD][sS]$",report_file))
  sub("\\.[rR][dD][sS]$","_effects.csv",report_file) else paste0(report_file,"_effects.csv")
 write.csv(local_report$effects,effects_file,row.names = FALSE)
cat("Summary report saved to:",report_file,"\n")
cat("Arm-level CSV for ATE_summary.R saved to:",arm_summary_file,"\n")
if(!is.null(local_report$covariates)) cat("Covariate summary CSV saved to:",covariate_summary_file,"\n")
cat("Treatment effects saved to:",effects_file,"\n")

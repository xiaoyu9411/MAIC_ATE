
# ------------------- INPUTS -------------------
outcome <- "binary"                   # "continuous", "binary", or "survival"
own_input_type <- "ipd"               # "ipd" or "summary"
own_ipd_file <- "trial1_A_C_binary.csv"
own_summary_file <- "trial1_arm_level_binary.csv" #if own_ipd_type="ipd", own_summary_file=""
competitor_summary_file <- "trial2_arm_level_binary.csv"
competitor_covariates_file <- "trial2_covariates_binary.csv"
ate_report_file <- "pooled_ATE_binary.rds"  #name for output file
output_prefix <- "pooled_ATE_binary"  #name for output file

arm_col <- "arm"
own_active <- "A"
competitor_active <- "B"
comparator <- "C"
outcome_col <- "Y"                    # continuous or binary only
time_col <- "time"                      # survival only
status_col <- "status"                  # survival only
t0 <- 5                                 # survival only, survival probability landmark
tau <- 5                                # survival only, time for RMST

covariates <- c("Age","Female")      # covariates to match when own IPD are used
match_sd <- "Age"                    # subset for SD matching
n_own<-150
n_competitor<-300

lambda <- n_own/(n_own+n_competitor)                    

source("MAIC_functions.R")

# ------------------- RUN ANALYSIS -------------------
maic_scalar(lambda,"own-population mixture share",lower = 0,upper = 1)
if(!own_input_type %in% c("ipd","summary"))
  stop("own_input_type must be 'ipd' or 'summary'.")
if(!file.exists(competitor_summary_file))
  stop("Competitor arm-level CSV file not found: ",competitor_summary_file)
read_trial_report <- function(path,covariate_file = NULL) {
  if(grepl("\\.[cC][sS][vV]$",path)) {
    d <- read.csv(path,stringsAsFactors = FALSE,check.names = FALSE)
    required <- c("outcome","n_total","active_label","comparator_label",
                  "arm","endpoint","n","estimate_u","estimate_w",
                  "variance_u","variance_w","cov_uw")
    if(!nrow(d) || !all(required %in% names(d)))
      stop("Arm-level CSV is empty or lacks required columns: ",path)
    one <- function(name,default = NA) {
      if(!name %in% names(d)) return(default)
      x <- d[[name]]
      if(is.character(x)) {
        x <- trimws(x)
        x <- x[!is.na(x) & nzchar(x)]
      } else {
        x <- x[!is.na(x)]
      }
      x <- unique(x)
      if(!length(x)) return(default)
      if(length(x) != 1L) stop("Inconsistent ",name," across rows of ",path)
      x[1]
    }
    cov <- NULL
    if(!is.null(covariate_file)) {
      if(!file.exists(covariate_file))
        stop("Competitor covariate-summary CSV file not found: ",covariate_file)
      cov_data <-  read.csv(covariate_file,stringsAsFactors = FALSE)
      if(!nrow(cov_data) || !all(c("covariate","mean","sd","n") %in% names(cov_data)) ||
         anyNA(cov_data$covariate) || anyDuplicated(cov_data$covariate) ||
         anyNA(cov_data$mean) || anyNA(cov_data$n) || length(unique(cov_data$n)) != 1L)
        stop("Invalid covariate-summary CSV: ",covariate_file)
      sd_values <- suppressWarnings(as.numeric(cov_data$sd))
      if(any(!is.na(cov_data$sd) & is.na(sd_values)))
        stop("Invalid covariate SD in CSV: ",covariate_file)
      means <- setNames(cov_data$mean,cov_data$covariate)
      sds <- setNames(sd_values,cov_data$covariate)
      cov <- new_maic_covariates(means,sds,cov_data$n[1])
    }
    n_total_csv <- one("n_total")
    if(!is.numeric(n_total_csv) || length(n_total_csv) != 1L ||
       !is.finite(n_total_csv))
      stop("Invalid n_total in arm-level CSV: ",path)
    if(!is.null(cov) && cov$n != n_total_csv)
      stop("Covariate-summary n disagrees with arm-level n_total: ",path)
    outcome_csv <- one("outcome")
    t0_csv <- if(outcome_csv == "survival") one("t0") else NA_real_
    tau_csv <- if(outcome_csv == "survival") one("tau") else NA_real_
    ess_csv <- one("ess_weighted")
    arm_fields <- c("arm","endpoint","n","estimate_u","estimate_w",
                    "variance_u","variance_w","cov_uw")
    arms <- d[intersect(arm_fields,names(d))]
    for(nm in setdiff(names(arms),c("arm","endpoint"))) {
      raw <- arms[[nm]]
      numeric_values <- suppressWarnings(as.numeric(raw))
      if(any(!is.na(raw) & is.na(numeric_values)))
        stop("Invalid numeric arm-level column ",nm," in CSV: ",path)
      arms[[nm]] <- numeric_values
    }
    report <- new_maic_summary(
      outcome = one("outcome"),arms = arms,n_total = n_total_csv,
      covariates = cov,
      t0 = if(is.na(t0_csv)) NULL else t0_csv,
      tau = if(is.na(tau_csv)) NULL else tau_csv,
      active_label = one("active_label"),
      comparator_label = one("comparator_label"),
      ess_weighted = ess_csv
    )
    return(report)
  }
  report <- readRDS(path)
  if(inherits(report, "maic_trial_summary")) return(report)
  if(!is.list(report) || is.null(report$arms) ||
     is.null(report$outcome) || is.null(report$n_total) ||
     is.null(report$active_label) || is.null(report$comparator_label))
    stop("Invalid trial summary report: ",path)
  cov <- report$covariates
  if(!is.null(cov) && !inherits(cov, "maic_covariates")) {
    if(!is.list(cov) || is.null(cov$means) || is.null(cov$n))
      stop("Invalid covariate summary in report: ",path)
    cov <- new_maic_covariates(cov$means,cov$sds,cov$n)
  }
  summary <- new_maic_summary(
    outcome = report$outcome,arms = report$arms,n_total = report$n_total,
    covariates = cov,t0 = report$t0,tau = report$tau,
    active_label = report$active_label,
    comparator_label = report$comparator_label,
    ess_weighted = if(is.null(report$ess_weighted)) NA_real_ else report$ess_weighted
  )
  if(!is.null(report$balance)) summary$balance <- report$balance
  summary
}
competitor_report <- read_trial_report(
  competitor_summary_file,
  covariate_file = if(own_input_type == "ipd") competitor_covariates_file else NULL
)
if(competitor_report$outcome != maic_outcome(outcome))
  stop("Competitor outcome type differs from INPUTS.")
if(!identical(competitor_report$active_label,competitor_active) ||
   !identical(competitor_report$comparator_label,comparator))
  stop("Competitor treatment labels differ from INPUTS.")

if(own_input_type == "ipd") {
  if(!file.exists(own_ipd_file)) stop("Own IPD file not found: ",own_ipd_file)
  if(!inherits(competitor_report$covariates,"maic_covariates"))
    stop("Competitor report must contain its native covariate summaries to weight own IPD.")
  if(!is.character(covariates) || !length(covariates) || anyDuplicated(covariates) ||
     !all(match_sd %in% covariates))
    stop("Specify unique covariates and match_sd as a subset.")
  other_cov <- competitor_report$covariates
  if(!all(covariates %in% names(other_cov$means)))
    stop("Competitor report is missing one or more requested covariate means.")
  other_means <- other_cov$means[covariates]
  other_sds <- other_cov$sds[covariates]
  if(anyNA(other_means) || anyNA(other_sds[match_sd]))
    stop("Competitor report is missing a required mean or sample SD.")
  other_sds[!names(other_sds) %in% match_sd] <- NA_real_
  competitor_target <- new_maic_covariates(other_means,other_sds,other_cov$n)
  own_data <- read.csv(own_ipd_file,stringsAsFactors = FALSE)
  own_report <- maic_trial_summary(
    data = own_data,outcome = outcome,active = own_active,comparator = comparator,
    arm = arm_col,outcome_col = outcome_col,time_col = time_col,status_col = status_col,
    target = competitor_target,covariates = covariates,match_sd = match_sd,
    t0 = if(outcome == "survival") t0 else NULL,
    tau = if(outcome == "survival") tau else NULL
  )
  own_arm_summary <- own_report$arms[,setdiff(names(own_report$arms),c("sd_u","sd_w","ess_arm")),drop = FALSE]
  own_arm_summary$outcome <- own_report$outcome
  own_arm_summary$n_total <- own_report$n_total
  own_arm_summary$active_label <- own_report$active_label
  own_arm_summary$comparator_label <- own_report$comparator_label
  if(outcome == "survival") {
    own_arm_summary$t0 <- own_report$t0
    own_arm_summary$tau <- own_report$tau
  }
  own_arm_summary$ess_weighted <- own_report$ess_weighted
  metadata_fields <- c("outcome","n_total","active_label","comparator_label",
                       if(outcome == "survival") c("t0","tau"),"ess_weighted")
  metadata_fields <- intersect(metadata_fields,names(own_arm_summary))
  own_arm_summary <- own_arm_summary[,c(metadata_fields,
                            setdiff(names(own_arm_summary),metadata_fields)),drop = FALSE]
  if(nrow(own_arm_summary) > 1L) {
    for(nm in metadata_fields) own_arm_summary[[nm]][-1L] <- NA
  }
   write.csv(own_arm_summary,own_summary_file,row.names = FALSE,na = "")
} else {
  if(!file.exists(own_summary_file))
    stop("Own aggregate report not found: ",own_summary_file)
  own_report <- read_trial_report(own_summary_file)
}
if(own_report$outcome != maic_outcome(outcome))
  stop("Own outcome type differs from INPUTS.")
if(!identical(own_report$active_label,own_active) ||
   !identical(own_report$comparator_label,comparator))
  stop("Own treatment labels differ from INPUTS.")

own_report$weight_diagnostics <- NULL
competitor_report$weight_diagnostics <- NULL
ate <- maic_ate_from_reports(
  own = own_report,competitor = competitor_report,lambda = lambda,
  own_active = own_active,competitor_active = competitor_active,comparator = comparator
)
ate$diagnostics <- ate$diagnostics[c("trial","direction","active","n_total",
                                     "n_analyzed","ESS","rESS")]
ate$arm_level <- ate$arm_level[,setdiff(names(ate$arm_level),c("sd_native","sd_weighted","ess_arm")),drop = FALSE]

cat("\nTreatment effect estimates and 95% confidence intervals:\n")
print(ate$estimates,row.names = FALSE)
cat("\nMAIC ESS diagnostics:\n")
print(ate$diagnostics,row.names = FALSE)
cat("\nOwn and competitor native and weighted treatment contrasts:\n")
print(ate$trial_contrasts,row.names = FALSE)
cat("\nNative and MAIC-weighted arm-level statistics:\n")
print(ate$arm_level,row.names = FALSE)
if(!is.null(ate$balance)) {
  cat("\nAvailable MAIC covariate balance:\n")
  print(ate$balance,row.names = FALSE)
}

saveRDS(ate,ate_report_file)
write.csv(ate$estimates,paste0(output_prefix,"_effects.csv"),row.names = FALSE)
write.csv(ate$trial_contrasts,paste0(output_prefix,"_trial_contrasts.csv"),row.names = FALSE)
write.csv(ate$arm_level,paste0(output_prefix,"_arm_level.csv"),row.names = FALSE)
write.csv(ate$diagnostics,paste0(output_prefix,"_diagnostics.csv"),row.names = FALSE)
cat("\nPooled ATE report saved to:",ate_report_file,"\n")



# -------------------- SETTINGS --------------------
input_files <- c("survival_SPD_sample_size_weighted.csv",
                 "survival_RMSTD_sample_size_weighted.csv")

output_file <- "simulation_performance.csv"
# --------------------------------------------------

evaluate_performance <- function(data, dataset="data") {
  methods <- sub("^estimate_", "", grep("^estimate_", names(data), value=TRUE))
  required <- c("truth", paste0("SE_", methods),
                paste0("lower_", methods), paste0("upper_", methods))
  if(!length(methods) || !all(required %in% names(data)))
    stop("Missing truth, estimate, SE, or confidence interval columns: ", dataset)
  if(any(!is.finite(data$truth)) || length(unique(data$truth))>1)
    stop("Each dataset must have one finite, fixed truth: ", dataset)

  n <- nrow(data)
  truth <- if(n>0) data$truth[1] else NA_real_
  mean_finite <- function(x) {
    x <- x[is.finite(x)]
    if(length(x)) mean(x) else NA_real_
  }

  do.call(rbind, lapply(methods, function(method) {
    estimate <- data[[paste0("estimate_", method)]]
    SE <- data[[paste0("SE_", method)]]
    lower <- data[[paste0("lower_", method)]]
    upper <- data[[paste0("upper_", method)]]
    flag <- paste0("failed_", method)
    failed <- if(flag %in% names(data)) as.logical(data[[flag]]) else rep(FALSE,n)

  
    ok <- !is.na(failed) & !failed & is.finite(estimate) &
      is.finite(SE) & SE>0 & is.finite(lower) & is.finite(upper) & lower<=upper
    k <- sum(ok)
    error <- estimate[ok]-truth
    bias <- mean_finite(error)
    empirical_SD <- if(k>=2) sd(estimate[ok]) else NA_real_
    mean_SE <- mean_finite(SE[ok])

  
    relative_ESS <- function(column) {
      if(method=="maic" && column %in% names(data))
        mean_finite(data[[column]][ok]) else NA_real_
    }

    data.frame(
      dataset=dataset, method=method,
      n_completed=n, n_success=k, n_failed=n-k, truth=truth,
      bias=bias,
      relative_bias_pct=if(is.finite(truth) && truth!=0) 100*bias/truth else NA_real_,
      RMSE=if(k>0) sqrt(mean(error^2)) else NA_real_,
      empirical_SD=empirical_SD, mean_SE=mean_SE,
      variability_ratio=if(is.finite(empirical_SD) && empirical_SD>0)
        mean_SE/empirical_SD else NA_real_,
      coverage_95=if(k>0) mean(lower[ok]<=truth & upper[ok]>=truth) else NA_real_,
      failure_rate=if(n>0) (n-k)/n else NA_real_,
      mean_rESS_12=relative_ESS("rESS_12"),
      mean_rESS_21=relative_ESS("rESS_21")
    )
  }))
}


performance <- do.call(rbind, lapply(input_files, function(file) {
  evaluate_performance(read.csv(file), dataset=file)
}))
rownames(performance) <- NULL
print(performance, row.names=FALSE, digits=4)
write.csv(performance, output_file, row.names=FALSE)


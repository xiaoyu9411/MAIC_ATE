How to Use
The code in folders illustrative examples and simulations are to reproduce the results in paper. The code for our model is in the folder model functions. The analysis requires three R scripts: MAIC_functions.R, competitor_summary.R, and ATE_summary.R.
Step 1. Obtain the competitor's summary statistics
Option A: The competitor uses our R functions
We recommend that the competitor use competitor_summary.R to generate the required summaries. After specifying the outcome type, IPD file, treatment labels, and target covariate characteristics in the INPUTS section, run the script.
Two CSV files are generated:
•	Arm-level summary: Native and MAIC-weighted estimates, variances, and covariances for each treatment arm.
•	Covariate summary: Baseline covariate means, standard deviations, and sample size.
The competitor shares these CSV files without disclosing IPD.
Option B: The competitor calculates the summaries independently
The competitor may use other statistical software to calculate the required quantities and provide them using our CSV templates. The templates are avaliable in the folder model functions.
The arm-level CSV should contain:
outcome, n_total, active_label, comparator_label, arm, endpoint, n, estimate_u, estimate_w, variance_u, variance_w, cov_uw
Here, u denotes the native estimate and w denotes the MAIC-weighted estimate. cov_uw is the within-arm covariance between the native and weighted estimates.
Provide two rows (active and comparator) for continuous (endpoint = mean) or binary (endpoint = risk) outcomes. For survival outcomes, provide four rows covering survival and rmst, and include t0 (survival probability landmark) and tau (time for RMST) columns.
The optional ess_weighted column enables reporting of MAIC effective sample size diagnostics.
If the user will analyze their own IPD, the competitor must also provide a covariate-summary CSV with the columns:
covariate, mean, sd, n
The SD is the sample standard deviation. Missing SDs may be left blank for covariates whose SDs are not being matched.
Step 2. Calculate the pooled ATE
Edit the INPUTS section of ATE_summary.R:
•	Set own_input_type = "ipd" when using your own IPD, or "summary" when using your own arm-level CSV.
•	Specify the competitor's arm-level CSV. When using your own IPD, also specify the competitor's covariate-summary CSV.
•	Select the outcome type and treatment labels. For survival outcomes, specify the common t0 and tau.
•	Specify lambda, the proportion of the own trial population in the target mixture. For sample-size weighting, use lambda = n_own / (n_own + n_competitor).
Run ATE_summary.R to obtain the pooled treatment effect and its 95% confidence interval, both population-specific MAIC estimates, the unadjusted Bucher comparison, and available diagnostics.
Note: Place MAIC_functions.R in the working directory with the analysis scripts. The pooled calculation requires only the arm-level summaries from both trials; the competitor's IPD is not required.

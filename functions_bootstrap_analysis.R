# These functions assume the same variable definitions as
# R/weighted_functions.R. 

#' Calculate weighted risks and risk differences in one bootstrap sample
#'
#' @param df Analysis data frame for one scenario.
#' @param idx Row indices selected for this bootstrap replicate.
#' @param time_points Follow-up times at which to estimate risk.
#' @return A one-row data frame with risk and risk-difference estimates.

# 1. Function to compute propensity score and survival within each bootstrapped sample

compute_boot_risk <- function(df, 
				idx,
				time_points = c(30, 183, 365)) {
  
  boot_df <- as.data.frame(lapply(df, `[`, idx))  # fast subsetting
  
  
  # fit propensity score
  X_formula <- model.matrix(~ age*sex*nh_white, data = boot_df)
  
  ps_model <- glm.fit(
    x = X_formula,
    y = boot_df$nc_cohort,
    family = binomial(link = "logit")
  )

  # Get predicted probabilities
  boot_df$ps <- plogis(ps_model$linear.predictors)
  
  # Get marginal probabilities
  p_full <- mean(boot_df$nc_cohort)
  p_link <- 1-p_full
  
  ## Generate stabilized IOS weights within each replicate
  boot_df$ios_wt <- ifelse(boot_df$nc_cohort == 1, 
				1, 
				(p_link/p_full)*(boot_df$ps/(1- boot_df$ps)))
  
  
  ## Fit survival function
  boot_km <- survfit(Surv(event_time, died) ~ cohort, 
			data = boot_df, weights = boot_df$ios_wt)
  km_times <- summary(boot_km, times = time_points)
  
  ## Output the risks
  risk_df <- data.frame(
    time = km_times$time,
    strata = km_times$strata,
    risk = 1 - km_times$surv
  )
  
  risk_wide <- tidyr::pivot_wider(
    risk_df,
    names_from = strata,
    values_from = risk
  )
  
  ## Calculate the risk difference within each bootstrap sample
  risk_wide <- risk_wide %>%  mutate(RD = `cohort=nc` -  `cohort=link`) %>% 							select(-`cohort=nc`)

  colnames(risk_wide) <- c("time", "risk", "rd")
  
  risk_out <- pivot_longer(risk_wide, -time, names_to = "measure", values_to = "value") %>% 
    mutate(measure_label = paste(measure, time, sep = "_")) %>% 
    select(measure_label, value) %>% 
    pivot_wider(names_from = measure_label, values_from = value)
  
  return(risk_out)
}


## 2. For each column of idx_mat containing row indices run the compute_boot_risk function

library(pbmcapply)
run_bootstrap <- function(data, n_reps, n_cores) {
  
  # Make slim dataset
  df_slim <- data[, c("age", "sex", "nh_white", "nc_cohort", "cohort", "event_time", "died")]
  
  # number of rows
  n_row <- nrow(df_slim)
  
  
  set.seed(45756)
  idx_mat <- matrix(sample.int(n_row, size = n_row * n_reps, replace = TRUE),
                    nrow = n_row, ncol = n_reps)
  dim(idx_mat)
  any(duplicated(idx_mat[, 1]))
  
  
  boot_list <- pbmclapply(
    seq_len(ncol(idx_mat)),
    function(j) compute_boot_risk(df = df_slim, idx = idx_mat[, j]),
    mc.cores = n_cores
  )
  do.call(rbind, boot_list)
}



## 3. Get the percentile based confidence intervals from the output bootstrapped results

bootstrap_risk <- function(boot_risk, scenario_label) {
 
 
  # 95% CI using percentiles
  ci_95 <- apply(boot_risk, 2, quantile, probs = c(0.025, 0.975))
  
  # Combine into a neat table
  risk_summary <- data.frame(
    lower_CI = ci_95[1, ],
    upper_CI = ci_95[2, ]
  )
  
  risk_summary <- rownames_to_column(risk_summary, var = "rowname") %>% 
    separate(rowname, into = c("measure", "time"), sep = "_") %>%
    mutate(time = as.numeric(time))
  
  risk_summary <- risk_summary %>% mutate(scenario = scenario_label)
}


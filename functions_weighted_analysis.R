# weighted survival estimates, weight summaries, and weighted tables.

# Required columns:
#   age, sex, nh_white, nc_cohort, cohort, event_time, died
#
# Code definitions:
#   nc_cohort = 1: North Carolina Cohort 
#   nc_cohort = 0: Linked Data Cohort
#   age: integer age
#   event_time: Time to death or censoring
#   death = 1: death on or before December 31st 2019
#   death = 0: censored


#' Estimate IOS weights and weighted survival risks
#'
#' Fits a logistic propensity score model for membership in nc_cohort,
#' calculates stabilized IOS weights for the linked-data records, and
#' estimates weighted survival risks at 30, 183, and 365 days.


## Function for getting weighted survival point estimates

weighted_results <- function(data_subset) {

  
  # Estimate the probability of belonging to the full/random-sample cohort.
  # The * operator includes all main effects and interactions.
  ps_model <- stats::glm(
    nc_cohort ~ age * sex * nh_white,
    data = data_subset,
    family = stats::binomial(link = "logit")
  )

  # Predicted probability of nc_cohort = 1.
  data_subset$ps <- stats::predict(ps_model, type = "response")

  # Stabilized IOS weight:
  #   North Carolina cohort records receive weight 1;
  #   Linked cohort records receive the stabilized inverse odds weight.

  # Get marginal probabilities
  p_full <- mean(data_subset$nc_cohort)
  p_link <- 1 - p_full


  # Generate the stabilized inverse odds weights
  data_subset$ios_wt <- ifelse(
    data_subset$nc_cohort == 1,
    1,
    (p_link / p_full) * (data_subset$ps / (1 - data_subset$ps))
  )

  
  # Estimate weighted survival curves and summarize at the study time points.
  weighted_fit <- survfit(Surv(event_time, died) ~ cohort, 
				data= data_subset, weights = ios_wt) |> 
			summary(times = c(30, 183, 365))


  # Covert survival estimates and confidence intervals to cumulative incidence
  weighted_results <- bind_cols(weighted_fit$time, weighted_fit$n.risk, 
				weighted_fit$n.event, weighted_fit$n.censor, 
                                weighted_fit$surv, 1-weighted_fit$surv, 
				1-weighted_fit$upper, 
				1-weighted_fit$lower, 
				sub("^cohort=", "", weighted_fit$strata))
  col_names <- c("time", "n.risk", "n.event", "n.censor", 
		"surv", "risk", "lower_CI", "upper_CI", "cohort")
  colnames(weighted_results) <- col_names
  
  
  ### Get weighted results
  return(list(dataset = data_subset, datatable = weighted_results))
}


## Check distribution of inverse odds of sampling weights
ios_weight_dist <- function(dataset) {
  
  dataset %>% group_by(cohort) %>% summarise(n = n(), 
                                             min_ios_wt = min(ios_wt),
                                             median_ios_wt = median(ios_wt),
                                             mean_ios_wt = mean(ios_wt),
                                             max_ios_wt = max(ios_wt))
}


#' Create a weighted cohort characteristics table
#'
#' @param data_subset A data frame containing ios_wt, cohort, age, sex,
#'   and nh_white.
#' @return A data frame formatted from a ios-weighted Table 1.

weighted_tables <- function(data_subset) {
  
  # Create survey design object
  svy_design <- survey::svydesign(
    ids = ~1,                    # No clustering
    weights = ~ios_wt,           # Weights
    data = data_subset
  )
  
  wt_tab1 <- tableone::svyCreateTableOne(
    vars = c("age", "sex", "nh_white"),
    factorVars = c("sex", "nh_white"),
    data = svy_design,
    strata = "cohort",
    addOverall = TRUE,
    smd = TRUE
  )
  
  wt_tab1_df <- print(
    wt_tab1,
    smd = TRUE,
    quote = FALSE,
    noSpaces = TRUE,
    printToggle = FALSE
  )
  
  ## Format the weighted table
  wt_tab1_df <- as.data.frame(wt_tab1_df, check.names = FALSE)
  wt_tab1_df <- rownames_to_column(wt_tab1_df, var = "Variable")
  rownames(wt_tab1_df) <- NULL
  
  ### return the weighted table
  return(wt_tab1_df)
  
}







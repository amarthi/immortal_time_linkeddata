
# Summarize the results from the bootstrap resampling for risk and risk differences

## Run compute_boot_risks for each cohort of interest

## Apply the run bootstrap function
boot_risk_A <- run_bootstrap(hip_fracture_scen_A, n_reps=1999, n_cores=20)
boot_risk_C <- run_bootstrap(hip_fracture_scen_C, n_reps=1999, n_cores=20)
boot_risk_D <- run_bootstrap(hip_fracture_scen_D, n_reps=1999, n_cores=20)


# Check dimensions so we have n_reps
dim(boot_risk_A)
dim(boot_risk_C)
dim(boot_risk_D)


## Summarise bootstrapped risk estimates
risk_summary_scenA <- bootstrap_risk(boot_risk_A, "scenA")
risk_summary_scenC <- bootstrap_risk(boot_risk_C, "scenC")
risk_summary_scenD <- bootstrap_risk(boot_risk_D, "scenD")


# Combine rows to summarize the bootstrapped confidence intervals
bootstrap_risk_summary <- rbind(risk_summary_scenA,
                                risk_summary_scenC,
                                risk_summary_scenD)

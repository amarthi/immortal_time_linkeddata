# Get weighted survival point estimates, weight summaries, and weighted tables.
# Requires R/weighted_functions.R

### Subset to specific scenarios
hip_fracture_scen_A <- hip_fx_nc %>% filter(scen_A_ffs == 1)
hip_fracture_scen_C <- hip_fx_nc %>% filter(scen_C_ffs == 1)
hip_fracture_scen_D <- hip_fx_nc %>% filter(scen_D_ffs == 1)


### Check numbers in each of the scenarios match the expected numbers
table(hip_fracture_scen_A$cohort, useNA = "always")
table(hip_fracture_scen_C$cohort, useNA = "always")
table(hip_fracture_scen_D$cohort, useNA = "always")

## Apply the weighting function
weighted_results_output_scen_A <- weighted_results(hip_fracture_scen_A)
weighted_results_output_scen_C <- weighted_results(hip_fracture_scen_C)
weighted_results_output_scen_D <- weighted_results(hip_fracture_scen_D)


## Get weighted datasets
w_dataset_scen_A <- weighted_results_output_scen_A$dataset
w_dataset_scen_C <- weighted_results_output_scen_C$dataset
w_dataset_scen_D <- weighted_results_output_scen_D$dataset


## Get weighted results
w_results_scen_A <- weighted_results_output_scen_A$datatable
w_results_scen_C <- weighted_results_output_scen_C$datatable
w_results_scen_D <- weighted_results_output_scen_D$datatable


### Weighted_results - point estimates, not to be used for confidence intervals
weighted_risk <- rbind(w_results_scen_A %>% mutate(scenario = "scen_A"),
                       w_results_scen_C %>% mutate(scenario = "scen_C"),
                       w_results_scen_D %>% mutate(scenario = "scen_D"))


# ---------- Get table of IOS weights ----------

## Get distribution of weights
ios_weight_dist(w_dataset_scen_A) %>% mutate(scenario = "scen_A")
ios_weight_dist(w_dataset_scen_C) %>% mutate(scenario = "scen_C")
ios_weight_dist(w_dataset_scen_D) %>% mutate(scenario = "scen_D")

## Bind rows to make a summary table
weights_dist <- rbind(ios_weight_dist(w_dataset_scen_A) %>% mutate(scenario = "scen_A"),
                      ios_weight_dist(w_dataset_scen_C) %>% mutate(scenario = "scen_C"),
                      ios_weight_dist(w_dataset_scen_D) %>% mutate(scenario = "scen_D"))


# ---------- Get weighted table 1 ----------

## Make weighted tables
wt_tab1_scen_A <- weighted_tables(w_dataset_scen_A)
wt_tab1_scen_C <- weighted_tables(w_dataset_scen_C)
wt_tab1_scen_D <- weighted_tables(w_dataset_scen_D)


## Stack the tables
weighted_table1 <- rbind(wt_tab1_scen_A %>% mutate(scenario = "scen_A"),
                         wt_tab1_scen_C %>% mutate(scenario = "scen_C"),
                         wt_tab1_scen_D %>% mutate(scenario = "scen_D"))
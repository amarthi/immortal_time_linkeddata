**Analysis code for paper: Immortal time considerations in the use of linked data** 



This repository contains R code for estimating weighted survival risks and risk differences across selected hip-fracture analysis scenarios. The code was also used to generated weighted cohort characteristics and uses bootstrap resampling to estimate percentile confidence intervals.



**Analysis overview**



The scripts are designed to:

* Select records for scenarios A (Full Linked cohort), C (Linkage Period Only), and D (Post Linkage Date) from the original hip fracture cohort
* Estimate inverse odds weights using a logistic regression model for membership in the North Carolina cohort vs the linked cohort on age, sex, race, and their interactions.
* Estimate weighted survival risks at 30, 183, and 365 days.
* Summarize the distribution of weights and produce weighted cohort characteristic tables.
* Use bootstrap resampling to estimate 95% percentile confidence intervals for risks and risk differences. The bootstrap uses 1,999 replicates and a fixed random seed in each scenario. The scripts was written to be run on a server using multiple cores.



**Repository contents**



README.md — this file.

\[01\_functions.R] — analysis functions, such as IOS weight estimation, weighted tables, and bootstrap calculations.

\[02\_run\_analysis.R] — scenario selection and execution of the analysis.





**Required R packages**



The code uses functions from these packages:

dplyr

survival

survey

tableone

tibble

tidyr

pbmcapply

RhpcBLASctl




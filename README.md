# Bayesian Microeconometrics Tallinn

This folder contains the lecture slides and companion R and Stan examples for the Bayesian Microeconometrics course in Tallinn.

## Getting started

1. Open [BayesianMicroeconometricsTallinn.Rproj](Code/BayesianMicroeconometricsTallinn.Rproj) in RStudio. This sets the working directory to `Code/`.
2. In a fresh R session with internet access, run the following command in the R console.

   ```r
   source("install_course_packages.R")
   ```

   The script installs the course packages into a project-specific `renv` library and records their versions in `renv.lock`. The folder includes Windows ZIP archives for `bayesrdd`, `bdid`, and `betel2`. On macOS or Linux, obtain the corresponding source archives. On Windows, install the version of Rtools that matches your R version for the Stan and BETEL examples. See the [R environment guide](Code/README.md) for archive links and instructions for restoring the environment.
3. Run the examples from `Code/` so their relative paths resolve. For example, run the sleep experiment with the following commands.

   ```r
   source("1_PhDSleepExperiment/sleep_experiment.R")
   results <- run_sleep_experiment("1_PhDSleepExperiment")
   ```

## Lecture slides

1. [Bayesian foundations](Slides/1_BayesianFoundations.pdf)
2. [Conjugate models](Slides/2_ConjugateModels.pdf)
3. [Markov chain Monte Carlo](Slides/3_MCMC.pdf)
4. [Univariate models](Slides/4_UnivariateModels.pdf)
5. [Preliminaries for causal inference](Slides/5_CausalInferencePreliminary.pdf)
6. [Instrumental variables](Slides/6_InstrumentalVariables.pdf)
7. [Difference-in-differences](Slides/7_DiD.pdf)
8. [Regression discontinuity designs](Slides/8_RDD.pdf)
9. [Distinctive features of Bayesian analysis](Slides/9_BayesianDistintive.pdf)

## Worked examples

| Topic | Materials |
| --- | --- |
| Ph.D. students' sleep experiment | [R script, walkthrough, and figures](Code/1_PhDSleepExperiment/) for Bayesian inference on the average treatment effect. |
| Utilities demand | [R script, workbook, and walkthrough](Code/2_UtilitiesExample/) for estimating electricity, water, and gas demand and calculating elasticities. |
| Univariate models | [R scripts, Stan model, data, and walkthrough](Code/3_UnivariateModels/) for hospitalization probit, simulated logit, and ordered probit. |
| Instrumental variables | [Vitamin A and 401(k) examples](Code/4_InstrumentalVariable/), including instrumental-variable quantile regression and Bayesian exponentially tilted empirical likelihood (BETEL). |
| Staggered difference-in-differences | [R script](Code/5_DiD/DiD_staggered.R) on minimum wages and teen employment. Run `source("5_DiD/DiD_staggered.R")`. |
| Fuzzy regression discontinuity | [R script](Code/6_RDD/FRDDsimulation_simple.R) with simulated data and a Gibbs sampler. Run `source("6_RDD/FRDDsimulation_simple.R")`. |

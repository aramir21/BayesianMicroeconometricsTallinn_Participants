# Ph.D. students' sleep experiment

A base R teaching example for a hypothetical randomized programme. The outcome
is sleeping at least six hours per day. There are 15 successes among 52 controls
and 26 among 52 treated students.

## Run in RStudio

With `Code` as your working directory, paste these lines into the **Console**.

```r
source("PhDSleepExperiment/sleep_experiment.R")
results <- run_sleep_experiment("PhDSleepExperiment")
results$prior_a
results$threshold_summary
```

The script prints the results and saves five slide PDFs in
`PhDSleepExperiment/figures/`. From a terminal, you can also run
`Rscript PhDSleepExperiment/sleep_experiment.R`.

## Read the example in order

1. **Expert A.** Fit a Beta prior to the two elicited probabilities. Add the
   control successes and failures to the Beta shape parameters.
2. **Expert B.** Multiply each elicited prior mass by the likelihood at that
   value. Divide by the sum to get posterior masses.
3. **Treatment.** Start with Beta(1, 1). The treatment data give Beta(27, 27)
   under both expert scenarios.
4. **Effect.** Draw the control and treatment probabilities independently and
   subtract them pairwise. These differences are draws of the average treatment
   effect, tau = theta_1 - theta_0. Random assignment, consistency, and no
   interference support the causal interpretation.
5. **Cutoff.** Count the fraction of differences above the cutoff. In R,
   `mean(tau_a > 0.10)` is the fraction above 10 percentage points. Repeat
   with draws from the arm priors to see how the data change this probability.

The default cutoffs are 0, 10, and 20 percentage points. To see just 10 pp, run
`run_sleep_experiment("PhDSleepExperiment", thresholds = 0.10)`. With the default
seed and 200,000 draws per scenario, the posterior estimates for that cutoff
are about 87.75% for Expert A and 88.79% for Expert B.

## Figures

The three arm figures show the Beta distributions or discrete probability
masses used in the updates. The two ATE figures show smoothed densities from
the same simulations used for the summaries. The filenames match the slide
placeholders.

# Bayesian probit for hospitalization

The example uses the local file `2HealthMed.csv`. It has 12,975 observations
and 404 hospitalizations. The regression uses the same outcome and ten
coefficients as the original template.

## Run in RStudio

From the `Code` directory, install `bayesm`, `MASS`, and `truncnorm` if needed, then run:

```r
source("3_UnivariateModels/hospitalization_probit.R")
results <- run_hospitalization_probit()
results$comparison
```

The table gives posterior means and equal-tailed 95% credible intervals for
both implementations. The two chains each run 10,000 iterations, discard
the first 2,000, and keep all remaining draws. The separate seeds let the
two chains draw independently, so the summaries can differ due to Monte
Carlo variation. Inspect individual draws in `results$draws`.

## The two Gibbs updates

Let `z = X beta + e`, with standard normal errors, and let `Hosp = 1` when
`z > 0`. Both samplers use the same `N(0, I)` prior for `beta`.

1. Draw each latent `z` from a normal with mean `X beta` and variance one.
   Retain values above zero for hospitalizations and below zero for the other
   observations. A single `truncnorm::rtruncnorm()` call uses the corresponding
   mean and truncation bounds for each observation.
2. Given `z`, draw the regression coefficients from their normal
   conditional posterior. Its covariance is `B_n = (A + X'X)^(-1)`, and
   its mean is `B_n (A b0 + X'z)`. Only the mean changes across iterations.

The `bayesm` implementation applies the same data-augmentation scheme.
See the [package documentation](https://www.stat.ethz.ch/CRAN/web/packages/bayesm/refman/bayesm.html#rbprobitGibbs).

## Simulated logit

The logit example simulates 10,000 binary outcomes with coefficients
\(0.5,\ 0.8,\ -1.2\). It uses the same design matrix and independent
\(N(0,1000)\) coefficient priors in the hand-written random-walk Metropolis
sampler, MCMCpack, and Stan. Here 1000 is the prior **variance**.

From the `Code` directory in RStudio:

```r
source("3_UnivariateModels/logit_simulation.R")
results <- run_logit_simulation()
results$comparison
plot_logit_chain(results$draws$Metropolis, coefficient = "x2")
```

The full run requires MASS, MCMCpack, and RStan. The Stan model is written
as `stan_code` inside the R script and fitted with `rstan::stan()`.
The fit prints its coefficient summary and HMC diagnostics before the
draws are extracted. See the [RStan guide](https://mc-stan.org/rstan/articles/rstan.html).
The equivalent `logit_simulation.stan` is available for direct CmdStan runs.
To run the hand-written sampler on its own, use
`run_logit_simulation(methods = "Metropolis")`. That path requires only MASS.

The Metropolis example starts at the maximum likelihood estimate and uses a
fixed proposal covariance based on the curvature there. The acceptance rate
uses all post-burn-in transitions. The returned draws are unthinned so the
autocorrelation plot shows dependence between consecutive retained iterations.
Each Metropolis implementation keeps 5,000 draws after burn-in. Stan uses
four chains with 1,250 retained draws per chain after warmup. The comparison
table gives the true coefficients, posterior means, and equal-tailed 95%
credible intervals. Stan's summary also reports R-hat and effective sample sizes.

## Ordered probit

From the `Code` directory in RStudio:

```r
source("3_UnivariateModels/ordered_probit.R")
health <- run_ordered_probit_health()
plot_visit_cates(health$draws$scratch)
```

The **application** compares `bayesm::rordprobitGibbs()` and the R sampler
on the local `2HealthMed.csv`. The six outcome categories represent zero
through four preventive visits and five or more visits. Both use
`SHI`, `Female`, `Age`, and `Age2`, unit latent error variance, and a
first cutoff fixed at zero. The model has no intercept. The prior variances
are 1000 for each coefficient and 1 for each log cutoff gap. Each method
retains every fifth draw after discarding the first 10,000 iterations by
default. The comparison reports coefficients and cutoffs side by side.
The R sampler uses infinite outer bounds. The package uses -100 and 100.

The plot uses draws from the R sampler. For each visit category, it shows
the posterior mean and equal-tailed 95% credible interval for the change in
predicted probability, in percentage points, when a 29-year-old woman's
`SHI` changes from 0 to 1. With conditional exchangeability given age and
gender, consistency, and overlap at this profile, these differences are
conditional average treatment effects on the visit-category indicators.

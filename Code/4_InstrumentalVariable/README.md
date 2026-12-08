# Vitamin A supplementation and one-sided noncompliance

From the `Code` directory in RStudio:

```r
source("4_InstrumentalVariable/vitamin_a.R")
results <- run_vitamin_a()
plot_vitamin_a(results)
```

The script uses the six supplied counts directly and requires only base R.
`Z` is assignment, `D` is supplement receipt, and `Y` is the binary outcome.
Among those assigned to receive the supplement, receipt reveals who complies.
Among controls, neither type receives the supplement, so type is latent.

Each Gibbs iteration alternates between updating the Beta posteriors for
the complier share and outcome rates, and reallocating the two control
outcome cells between compliers and never-takers. A binomial draw gives
the number of compliers in each cell.

The unrestricted model allows separate outcome rates for never-takers by
assignment. The exclusion model pools their counts, assuming assignment
has no effect on their outcome when they receive no supplement. Both
report the posterior contrast in the probability of `Y = 1` between
assigned and control compliers. With randomized assignment, consistency,
one-sided noncompliance and exclusion for compliers, this contrast is the
causal effect of supplement receipt among compliers. Read the sign using
the coding of `Y`. The histogram axes use percentage points.

## 401(k) eligibility and participation

From the `Code` directory in RStudio:

```r
source("4_InstrumentalVariable/401k_iv.R")
results <- run_401k_iv()
results$summary
results$iv_comparison
plot_401k_iv(results)
```

The script uses the local `401k.csv` and needs MCMCpack and bayesm. Net financial assets
(`net_tfa`) are measured in thousands of dollars. Both equations use the
same controls from the template. Eligibility (`e401`) is the excluded
instrument for participation (`p401`).

1. **Reduced form.** Use `MCMCpack::MCMCregress()` to regress assets on
   eligibility and the controls. The coefficient on eligibility gives the
   direct ITT. The model uses the priors from the template.
2. **Gaussian IV.** `bayesm::rivGibbs()` fits the two equations with jointly
   normal errors. Its `z` argument contains eligibility and the controls,
   and its `w` argument contains the outcome controls.
3. **IV with mixture errors.** `bayesm::rivDP()` uses a Dirichlet-process
   mixture for the joint errors and the package defaults for its priors.
   It uses the same nonconstant controls and excludes explicit intercepts
   from both designs because the mixture supplies the error means.
   `results$iv_comparison` includes the DP estimates, and
   `results$riv_dp$fit` holds the full package output.
   `results$riv_dp$log` holds the captured message output, including
   any Cholesky warnings written to R's message stream.
The reduced-form ITT is the change associated with eligibility.
Its causal interpretation requires conditional exogeneity. The IV coefficient
is a constant participation effect under the structural model and requires
instrument relevance, conditional exogeneity, and exclusion. The Gaussian
first stage is a working approximation for binary participation. The
coefficient has a model-based interpretation distinct from the nonparametric
complier LATE. The plots show posterior densities for the reduced-form ITT and Gaussian IV effect, with dashed means.

## 401(k) instrumental-variable quantile regression

From `Code` in RStudio:

```r
source("4_InstrumentalVariable/401k_ivqr.R")
results <- run_401k_ivqr()
results$comparison
plot_401k_ivqr(results)
```

The example uses the local `401k.csv` to estimate the IV participation
coefficient at the 90th quantile. It uses quantreg to initialise the
Metropolis sampler and scale its proposal. Assets are in thousands of
dollars and income is in units of 10,000 dollars. Each coefficient has
an independent zero-mean normal prior with variance 1000 in these units.

For each candidate coefficient vector, multiply each instrument by tau
minus the indicator that the outcome is below or equal to its fitted
quantile. Average these moments over observations. Their weighted
quadratic form gives the log criterion. Add the log prior and sample
with random-walk Metropolis.

The intervals summarize the quasi-posterior. The participation
coefficient is a structural quantile contrast under the IV quantile
model and its identifying assumptions, including a valid excluded
instrument and rank similarity.

## 401(k) BETEL

From `Code` in RStudio:

```r
source("4_InstrumentalVariable/401k_ivbetel.R")
results <- run_401k_ivbetel()
plot_401k_ivbetel(results)
```

The example uses all observations in the local `401k.csv` and independent Student-t priors with
five degrees of freedom, mean zero, and standard deviation sqrt(1000) for
each coefficient. Assets are in thousands of dollars, age is in decades
relative to age 40, and income is in units of 10,000 dollars.

Install betel2 from its
[developer page](https://siddharthachib.org/rpackages/betel2/) and make sure
an R C++ toolchain is available. The package uses the controls as moment
instruments and eligibility as the excluded instrument. Its optimizer
works on a smaller internal outcome scale, with the prior transformed
accordingly and draws converted back to thousands of dollars.

The sampler calls `betel2::betelsingleblockr()` with a Student-t independence
proposal with 15 degrees of freedom, centred at 2SLS with the robust 2SLS
covariance as its scale matrix. `results$summary` gives the posterior mean
and equal-tailed 95% credible interval for the participation coefficient.
`results$draws` holds the retained coefficient draws.

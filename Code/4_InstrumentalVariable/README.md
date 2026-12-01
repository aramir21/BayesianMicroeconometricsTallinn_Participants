# Vitamin A supplementation and one-sided noncompliance

From the `Code` directory in RStudio:

```r
source("6_InstrumentalVariable/vitamin_a.R")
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
source("6_InstrumentalVariable/401k_iv.R")
results <- run_401k_iv()
results$summary
results$diagnostics
results$iv_comparison
plot_401k_iv(results)
```

The script uses the local `401k.csv` and needs MCMCpack, MASS, and bayesm. Net financial assets
(`net_tfa`) are measured in thousands of dollars. Both equations use the
same controls from the template. Eligibility (`e401`) is the excluded
instrument for participation (`p401`).

1. **Reduced form.** Use `MCMCpack::MCMCregress()` to regress assets on
   eligibility and the controls. The coefficient on eligibility gives the
   direct ITT. The model uses the priors from the template.
2. **IV Gibbs sampler.** Draw the structural coefficients, draw the first-stage
   coefficients, then draw the error precision from its Wishart conditional.
   The two coefficient updates account for the correlation between the errors.
   The script also fits the same Gaussian IV model with `bayesm::rivGibbs()`.
   Its `z` argument contains eligibility and the controls. The `w` argument
   contains the outcome controls. Both fits use the same priors, expressed
   with a Wishart on precision in the scratch code and an inverse-Wishart
   on covariance in bayesm.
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
complier LATE. The plots show posterior densities with dashed means.

## 401(k) with plausibly exogenous eligibility

```r
source("6_InstrumentalVariable/401k_iv.R")
sensitivity <- run_401k_plausible()
sensitivity$summary
```

This exercise adds a direct eligibility effect to the outcome equation
and retains the original Gaussian first stage. Following Conley, Hansen,
and Rossi (2012, Section III.D), it puts an independent normal prior on
the direct effect. The Gibbs sampler draws that coefficient jointly
with the other outcome coefficients. The sensitivity run uses only MASS.

The defaults compare exact exclusion, a zero-centred prior with a
standard deviation of 2, and a positive-centred prior with mean 2 and
standard deviation (4/\sqrt{12}). All prior values are in thousands of
dollars. Pass paired `prior_mean` and `prior_sd` vectors to try other
assumptions. Each element of `sensitivity$draws` contains the corresponding
participation and direct-effect draws. The accompanying Beamer frames are
in `401k_plausibly_exogenous_frames.tex`.

## 401(k) with a binary first stage

```r
source("6_InstrumentalVariable/401k_iv_binary.R")
results <- run_401k_iv_binary()
results$summary
```

This model uses the same data and controls as the Gaussian IV example and
requires MASS and truncnorm. The eligibility gate sets participation
to zero when `e401 = 0`. The latent participation index uses the controls
only. Eligible households receive truncated normal latent draws. Ineligible
households receive untruncated normal draws conditional on the outcome.

The code follows the five Gibbs steps from the slides. It reports the
constant structural participation coefficient in thousands of dollars
and the average change in probit participation probability when eligibility
changes. A causal interpretation relies on conditional
instrument exogeneity, relevance, and exclusion.

## 401(k) instrumental-variable quantile regression

From `Code` in RStudio:

```r
source("6_InstrumentalVariable/401k_ivqr.R")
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
source("6_InstrumentalVariable/401k_ivbetel.R")
results <- run_401k_ivbetel()
results$comparison
```

The example uses the local `401k.csv`. Both implementations use all
observations, the same IV moments, and independent Student-t priors with
five degrees of freedom, mean zero, and standard deviation sqrt(1000) for
each coefficient. Assets are in thousands of dollars, age is in decades
relative to age 40, and income is in units of 10,000 dollars.

For the package fit, install betel2 from its
[developer page](https://siddharthachib.org/rpackages/betel2/) and make sure
an R C++ toolchain is available. The package uses the controls as moment
instruments and eligibility as the excluded instrument. Its optimizer
works on a smaller internal outcome scale, with the prior transformed
accordingly and draws converted back to thousands of dollars. The scratch fit
uses `mvtnorm` for its Student-t proposal and can run on its own with
`run_401k_ivbetel(run_package = FALSE)`.

Both fits use a Student-t independence proposal with 15 degrees of
freedom, centred at 2SLS with the robust 2SLS covariance as its scale
matrix. The package fit calls `betelsingleblockr()`.

The scratch sampler starts at 2SLS, finds the tilted weights for each
candidate by Newton's method, and makes a Metropolis decision using
the difference in log target values plus the log proposal-density ratio
of the current draw to the candidate. The comparison reports the posterior mean and
equal-tailed 95% credible interval for the participation coefficient.
Use `plot_401k_ivbetel(results)` to compare the retained traces.

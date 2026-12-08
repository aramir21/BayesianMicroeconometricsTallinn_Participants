# Bayesian demand for electricity, water, and gas

This teaching example uses the local workbook
`DataFinalEstimationV4_Three_Utilities.xlsx`. The **Data** sheet contains 5,779
households. The **Dictionary** sheet documents the variable definitions.
The shares are already normalized within the three-utility bundle. Prices
and bundle expenditure are already in logs. Zero shares remain in the sample
because the dependent variables are shares in levels.

## Run in RStudio

Install `readxl` and `MASS` if needed. Both models use
`MASS::mvrnorm()` for the coefficient draws. With `Code` as your working
directory, paste into the Console:

```r
source("2_UtilitiesExample/utilities_easi.R")
results <- run_utilities_example()
```

The runner fits the univariate electricity model and prints its table
before fitting and printing the multivariate system. To pause between
the models, source the script and run these blocks in order.

```r
data <- readxl::read_excel(
  "2_UtilitiesExample/DataFinalEstimationV4_Three_Utilities.xlsx", sheet = "Data"
)
prepared <- prepare_utilities(data)
set.seed(10101)
electricity <- fit_electricity(prepared)
print(electricity$elasticities, row.names = FALSE, digits = 4)
```

```r
system <- fit_utility_system(prepared)
print(system$elasticities, row.names = FALSE, digits = 4)
```

The two tables report posterior means and equal-tailed 95% credible intervals
from 10,000 draws. The combined run stores the tables in `results$electricity`
and `results$system`, and the draws in `results$elasticity_draws`.

## Model

Let `x` be nominal expenditure on the three utilities, `p_j` the price of
utility `j`, and `wbar_j` its sample mean budget share. The fixed-weight log
Stone index is `sum_j wbar_j * log(p_j)`. Subtract it from `log(x)` to obtain
`y`, the real-expenditure proxy for utility in this linear approximate EASI
specification. The weights are held fixed in estimation and when taking
derivatives. See [Lewbel and Pendakur (2009)](https://www.aeaweb.org/articles?id=10.1257/aer.99.3.827).

Each share equation includes an intercept, a linear term in `y`, the
electricity and water log prices relative to gas, and the household controls
from the workbook. Relative prices impose homogeneity. Part 1 fits the
electricity share with a normal–inverse-gamma prior. Part 2 jointly fits
electricity and water with a matrix-normal–inverse-Wishart prior. Since the
three shares sum to one, the gas equation is exactly one minus the other
two. Estimating all three residuals with a full-rank covariance would
contradict that identity. The script uses an inverse-Wishart scale of
`0.01 * I` for the share outcomes and draws coefficients conditional on each
covariance draw. The system imposes adding-up and homogeneity. It leaves
Slutsky symmetry and curvature unrestricted.

## From share slopes to quantity elasticities

Quantity is `q_i = w_i * x / p_i`. Let `b_i` be the slope on `y` and
`gamma_ij` the log-price slope holding `y` fixed. The gas price slope is
minus the sum of the other two price slopes. At the mean shares, each
posterior draw gives:

```text
Expenditure:           1 + b_i / wbar_i
Marshallian price:     (gamma_ij - b_i * wbar_j) / wbar_i - 1{i = j}
```

The price elasticity holds nominal bundle expenditure fixed. The term
`-b_i * wbar_j` accounts for the change in real expenditure when price
`j` changes. The own-price formula also subtracts one because quantity
divides spending on the good by its price. The expenditure elasticity
refers to the three-utility budget, so it is conditional on that budget
allocation and does not measure response to household income.

The separate electricity equation gives an own-price elasticity of about
-0.833 and an expenditure elasticity of 0.975. In the joint system, the
own-price posterior means are -0.833 for electricity, -0.730 for water,
and -0.871 for gas. These are model-based estimates. A causal price
interpretation requires exogenous prices and expenditure conditional on
the included controls.

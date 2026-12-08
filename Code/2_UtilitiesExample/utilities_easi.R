# Bayesian linear approximate EASI for electricity, water, and gas.
# In the RStudio Console, from Code:
# source("2_UtilitiesExample/utilities_easi.R")
# results <- run_utilities_example()

# Shared data setup and elasticity formulas --------------------------------

prepare_utilities <- function(data) {
  goods <- c("Electricity", "Water", "Gas")
  W <- as.matrix(data[c("electricity_share", "water_share", "gas_share")])
  P <- as.matrix(data[c("log_electricity_price", "log_water_price", "log_gas_price")])
  w_bar <- setNames(colMeans(W), goods)

  # Fixed-share log Stone index and approximate utility (real expenditure).
  # Prices and nominal three-utility expenditure are already in logs.
  log_stone <- drop(P %*% w_bar)
  y <- data$log_utility_expenditure - log_stone

  # Relative prices impose price homogeneity. Gas is the reference price.
  X <- cbind(intercept = 1, y = y,
             p_electricity = P[, 1] - P[, 3],
             p_water = P[, 2] - P[, 3],
             as.matrix(data[c("household_members", "head_age", "head_gender", "stratum_5",
                              "stratum_6", "education_1", "education_2", "education_3", "education_5", "altitude_2")]))
  list(X = X, W = W, mean_shares = w_bar)
}

# For utility i, q_i = w_i * x / p_i, where x is nominal spending
# on the three utilities. Thus log(q_i) = log(w_i) + log(x) - log(p_i).
# Convert each share derivative to a log-share derivative by dividing by
# w_bar[i], the sample mean share at which the elasticities are evaluated.
#
# The share equation has slope b_i on y = log(x) - sum_j w_bar[j] * log(p_j).
# With the Stone weights fixed, a one-unit change in log(x) at fixed prices
# changes y by one. The expenditure elasticity is 1 + b_i / w_bar[i],
# where the 1 comes from the direct effect of log(x) on log(q_i).
#
# Holding x and household controls fixed, d y / d log(p_j) = -w_bar[j].
# The share response to log(p_j) is gamma_ij - b_i * w_bar[j], where
# gamma_ij is the direct price slope holding y fixed. Since gas is the
# reference price, its direct slope is minus the sum of the other two.
# The Marshallian price elasticity is
# (gamma_ij - b_i * w_bar[j]) / w_bar[i] - 1{i = j}.
# The own-price subtraction comes from differentiating -log(p_i).
elasticity_draws <- function(coefficients, good, w_bar) {
  b <- coefficients[, "y"]
  gamma_e <- coefficients[, "p_electricity"]
  gamma_w <- coefficients[, "p_water"]
  gamma <- cbind(gamma_e, gamma_w, -gamma_e - gamma_w)

  # Each row of outer(b, w_bar) multiplies one posterior draw of b_i
  # by the three mean shares. Column j corresponds to price p_j.
  price <- (gamma - outer(b, w_bar)) / w_bar[good]
  price[, good] <- price[, good] - 1
  colnames(price) <- names(w_bar)
  cbind(price, Expenditure = 1 + b / w_bar[good])
}

summarize_elasticities <- function(draws, good) {
  bounds <- apply(draws, 2, quantile, probs = c(.025, .975), names = FALSE)
  data.frame(utility = good, with_respect_to = colnames(draws),
             mean = colMeans(draws), lower = bounds[1, ], upper = bounds[2, ],
             row.names = NULL)
}

# 1. Univariate model: electricity share ----------------------------------

fit_electricity <- function(prepared, S = 10000) {
  X <- prepared$X
  W <- prepared$W
  n <- nrow(X)
  k <- ncol(X)

  # beta | sigma2 ~ N(b_0, sigma2 B_0), sigma2 ~ IG(a_0/2, d_0/2).
  w_e <- W[, 1]
  a_0 <- d_0 <- 0.001
  b_0 <- rep(0, k)
  B_0 <- 1000 * diag(k)
  B_0_inv <- diag(1 / diag(B_0))
  # Posterior precision (in units of 1/sigma2) is B_0_inv + X'X.
  # crossprod(X) computes X'X. chol2inv() inverts the precision
  # using its Cholesky factor, giving B_n and covariance sigma2 * B_n.
  B_n <- chol2inv(chol(B_0_inv + crossprod(X)))
  b_n <- drop(B_n %*% (B_0_inv %*% b_0 + crossprod(X, w_e)))
  a_n <- a_0 + n
  residual <- w_e - drop(X %*% b_n)
  d_n <- d_0 + sum(residual^2) +
    drop(crossprod(b_n - b_0, B_0_inv %*% (b_n - b_0)))

  # Draw a variance, then draw coefficients conditional on that variance.
  sigma2 <- 1 / rgamma(S, shape = a_n / 2, rate = d_n / 2)
  beta <- matrix(NA_real_, S, k)
  for (s in seq_len(S)) {
    beta[s, ] <- MASS::mvrnorm(n = 1, mu = b_n, Sigma = sigma2[s] * B_n)
  }
  colnames(beta) <- colnames(X)

  draws <- elasticity_draws(beta, 1, prepared$mean_shares)
  list(elasticities = summarize_elasticities(draws, "Electricity"),
       draws = draws, beta = beta, sigma2 = sigma2)
}

utilities_data <- readxl::read_excel(
  "2_UtilitiesExample/DataFinalEstimationV4_Three_Utilities.xlsx",
  sheet = "Data"
)
prepared <- prepare_utilities(utilities_data)

set.seed(10101)
electricity <- fit_electricity(prepared)
print(electricity$elasticities, row.names = FALSE, digits = 4)

# 2. Multivariate model: three utility shares -----------------------------

fit_utility_system <- function(prepared, S = 10000) {
  X <- prepared$X
  W <- prepared$W
  w_bar <- prepared$mean_shares
  goods <- names(w_bar)
  n <- nrow(X)
  k <- ncol(X)

  # Estimate electricity and water jointly. Recover gas by adding up.
  # B | Sigma ~ MN(B0, V0, Sigma), Sigma ~ IW(a0, Psi0).
  Y <- W[, 1:2]
  m <- ncol(Y)
  B0 <- matrix(0, k, m)
  V0 <- 1000 * diag(k)
  V0_inv <- diag(1 / diag(V0))
  a0 <- m
  Psi0 <- 0.01 * diag(m)
  Vn <- chol2inv(chol(V0_inv + crossprod(X)))
  Bn <- Vn %*% (V0_inv %*% B0 + crossprod(X, Y))
  residuals <- Y - X %*% Bn
  Psin <- Psi0 + crossprod(residuals) + crossprod(Bn - B0, V0_inv %*% (Bn - B0))
  an <- a0 + n

  # Inverse-Wishart draw via its Wishart precision, then matrix-normal draw.
  precision <- rWishart(S, an, chol2inv(chol(Psin)))
  # B[s, j, i] stores coefficient j for utility i in posterior draw s.
  # Dimensions are S posterior draws, k regressors (columns of X),
  # and 3 share equations (electricity, water, and gas).
  B <- array(NA_real_, c(S, k, 3), dimnames = list(NULL, colnames(X), goods))
  Sigma <- array(NA_real_, c(2, 2, S), dimnames = list(goods[1:2], goods[1:2], NULL))
  for (s in seq_len(S)) {
    Sigma[, , s] <- chol2inv(chol(precision[, , s]))
    # Stack the coefficient columns to draw vec(B) as one normal vector.
    # Its conditional covariance is Sigma (x) Vn, the Kronecker product.
    B_draw <- MASS::mvrnorm(n = 1, mu = as.vector(Bn),
                            Sigma = kronecker(Sigma[, , s], Vn))
    B[s, , 1:2] <- matrix(B_draw, nrow = k, ncol = m)
  }
  # For each draw, impose w_gas = 1 - w_electricity - w_water.
  # Negate the sum of the electricity and water coefficients, then add
  # one to the gas intercept. The three intercepts sum to one, and the
  # coefficients on each other regressor sum to zero.
  B[, , 3] <- -(B[, , 1] + B[, , 2])
  B[, "intercept", 3] <- 1 + B[, "intercept", 3]

  draws <- list(
    Electricity = elasticity_draws(B[, , 1], 1, w_bar),
    Water = elasticity_draws(B[, , 2], 2, w_bar),
    Gas = elasticity_draws(B[, , 3], 3, w_bar)
  )
  elasticities <- rbind(summarize_elasticities(draws$Electricity, "Electricity"),
                        summarize_elasticities(draws$Water, "Water"),
                        summarize_elasticities(draws$Gas, "Gas"))
  list(elasticities = elasticities, draws = draws, B = B, Sigma = Sigma)
}

utility_system <- fit_utility_system(prepared)
print(utility_system$elasticities, row.names = FALSE, digits = 4)

# Run both models ---------------------------------------------------------

fit_utilities_easi <- function(data, S = 10000, seed = 10101) {
  set.seed(seed)
  prepared <- prepare_utilities(data)
  cat("Households:", nrow(prepared$X), "\nMean budget shares\n")
  print(prepared$mean_shares, digits = 4)

  electricity <- fit_electricity(prepared, S)
  cat("\nUnivariate model: electricity elasticities\n")
  print(electricity$elasticities, row.names = FALSE, digits = 4)

  system <- fit_utility_system(prepared, S)
  cat("\nMultivariate model: electricity, water, and gas elasticities\n")
  print(system$elasticities, row.names = FALSE, digits = 4)

  invisible(list(electricity = electricity$elasticities, system = system$elasticities,
                 mean_shares = prepared$mean_shares,
                 elasticity_draws = list(electricity = electricity$draws, system = system$draws),
                 beta = electricity$beta, sigma2 = electricity$sigma2,
                 B = system$B, Sigma = system$Sigma))
}

run_utilities_example <- function(folder = "2_UtilitiesExample", S = 10000, seed = 10101) {
  data <- readxl::read_excel(file.path(folder, "DataFinalEstimationV4_Three_Utilities.xlsx"),
                             sheet = "Data")
  fit_utilities_easi(data, S = S, seed = seed)
}

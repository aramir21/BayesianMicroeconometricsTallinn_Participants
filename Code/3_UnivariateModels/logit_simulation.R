# Simulated logit: compare MCMCpack, a Metropolis loop, and Stan.
# In the RStudio Console, with Code as the working directory:
# source("3_UnivariateModels/logit_simulation.R")
# results <- run_logit_simulation()

simulate_logit <- function(N = 10000L, seed = 10101L) {
  set.seed(seed)
  data <- data.frame(x2 = rnorm(N), x3 = rnorm(N))
  truth <- c("(Intercept)" = 0.5, x2 = 0.8, x3 = -1.2)
  X <- model.matrix(~ x2 + x3, data)
  data$Y <- rbinom(N, size = 1, prob = plogis(drop(X %*% truth)))
  list(data = data, X = X, truth = truth)
}

# 1. Random-walk Metropolis in R -------------------------------------------
fit_logit_metropolis <- function(y, X, prior_sd = sqrt(1000), tune = 1,
                                 iterations = 500L, burnin = 1000L,
                                 seed = 10102L) {
  set.seed(seed)
  k <- ncol(X)
  mle <- glm.fit(X, y, family = binomial())
  beta <- coef(mle)

  # The Gaussian random walk uses a fixed covariance based on the
  # likelihood curvature at the MLE plus the Gaussian prior precision.
  information <- crossprod(X, mle$weights * X)
  prior_precision <- diag(k) / prior_sd^2
  proposal_cov <- tune^2 * solve(information + prior_precision)

  log_posterior <- function(beta) {
    eta <- drop(X %*% beta)
    # Use the log logistic CDF at eta for y = 1 and at -eta for y = 0.
    log_likelihood <- sum(plogis((2 * y - 1) * eta, log.p = TRUE))
    log_likelihood + sum(dnorm(beta, mean = 0, sd = prior_sd, log = TRUE))
  }

  log_current <- log_posterior(beta)
  total <- burnin + iterations
  draws <- matrix(NA_real_, total, k, dimnames = list(NULL, colnames(X)))
  accepted <- logical(total) # Vector full of FALSE

  for (s in seq_len(total)) {
    candidate <- MASS::mvrnorm(n = 1, mu = beta, Sigma = proposal_cov)
    log_candidate <- log_posterior(candidate)
    # Symmetric proposal: accept with min(1, posterior candidate/current).
    if (log(runif(1)) < log_candidate - log_current) {
      beta <- candidate
      log_current <- log_candidate
      accepted[s] <- TRUE
    }
    draws[s, ] <- beta
  }

  keep <- burnin + seq_len(iterations)
  list(draws = draws[keep, , drop = FALSE], acceptance_rate = mean(accepted[keep]))
}

# 2. MCMCpack ------------------------------------------------------------
fit_logit_mcmcpack <- function(data, prior_sd, tune, iterations, burnin, seed) {
  fit <- MCMCpack::MCMClogit(
    Y ~ x2 + x3, data = data, b0 = rep(0, 3), B0 = diag(3) / prior_sd^2,
    tune = tune, mcmc = iterations, burnin = burnin, thin = 1, seed = seed
  )
  as.matrix(fit)
}

# 3. Stan (NUTS) ---------------------------------------------------------
stan_code <- "
data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] X;
  array[N] int<lower=0, upper=1> y;
  real<lower=0> prior_sd;
}
parameters {
  vector[K] beta;
}
model {
  beta ~ normal(0, prior_sd);
  // Equivalent to y ~ bernoulli_logit(X * beta).
  // The separate intercept is 0 because the first column of X is ones,
  // so beta[1] is the estimated intercept.
  y ~ bernoulli_logit_glm(X, 0, beta);
}
"

fit_logit_stan <- function(y, X, prior_sd, seed,
                          chains = 4L, iter = 2000L, warmup = 500L) {
  stan_data <- list(N = nrow(X), K = ncol(X), X = X, y = y, prior_sd = prior_sd)
  fit <- rstan::stan(
    model_code = stan_code,
    data = stan_data,
    chains = chains,
    iter = iter,
    warmup = warmup,
    seed = seed,
    refresh = 0
  )
  print(fit, pars = "beta", probs = c(.025, .5, .975))
  rstan::check_hmc_diagnostics(fit)

  post <- rstan::extract(fit, pars = "beta")
  draws <- post$beta
  colnames(draws) <- colnames(X)
  list(draws = draws, fit = fit)
}

# 4. Compare posterior summaries -----------------------------------------
run_logit_simulation <- function(methods = c("Metropolis", "MCMCpack", "Stan"),
                                 seed = 10101L) {
  example <- simulate_logit(seed = seed)
  y <- example$data$Y
  X <- example$X
  prior_sd <- sqrt(1000)
  iterations <- 5000L
  burnin <- 1000L
  tune <- 1
  draws <- list()
  acceptance_rate <- NULL
  stan_fit <- NULL

  if ("Metropolis" %in% methods) {
    fit <- fit_logit_metropolis(y, X, prior_sd, tune, iterations, burnin, seed + 1L)
    draws$Metropolis <- fit$draws
    acceptance_rate <- fit$acceptance_rate
    cat("Metropolis acceptance rate after burn-in:", round(acceptance_rate, 3), "\n")
  }
  if ("MCMCpack" %in% methods) {
    draws$MCMCpack <- fit_logit_mcmcpack(example$data, prior_sd, tune,
                                        iterations, burnin, seed + 2L)
  }
  if ("Stan" %in% methods) {
    fit <- fit_logit_stan(y, X, prior_sd, seed + 3L)
    draws$Stan <- fit$draws
    stan_fit <- fit$fit
  }

  summarize <- function(samples, method) {
    bounds <- apply(samples, 2, quantile, c(.025, .975), names = FALSE)
    data.frame(method = method, coefficient = colnames(X),
               truth = unname(example$truth), mean = unname(colMeans(samples)),
               lower = bounds[1, ], upper = bounds[2, ], row.names = NULL)
  }
  comparison <- do.call(rbind, Map(summarize, draws, names(draws)))
  print(comparison, row.names = FALSE, digits = 4)
  invisible(list(comparison = comparison, draws = draws, acceptance_rate = acceptance_rate,
                 stan_fit = stan_fit, data = example$data))
}

# # Trace, density, and autocorrelation for one coefficient of a single chain.
# plot_logit_chain <- function(draws, coefficient = "x2") {
#   values <- draws[, coefficient]
#   old_par <- par(mfrow = c(1, 3))
#   on.exit(par(old_par))
#   plot(values, type = "l", xlab = "Iteration", ylab = coefficient, main = "Trace")
#   plot(density(values), xlab = coefficient, main = "Posterior density")
#   acf(values, main = "Autocorrelation")
# }
# 
# plot_logit_chain(results$draws$Metropolis, coefficient = "x2")

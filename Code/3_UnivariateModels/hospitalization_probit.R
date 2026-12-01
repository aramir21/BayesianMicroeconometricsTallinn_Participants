# Bayesian probit for hospitalization: bayesm versus a Gibbs loop in R.
# From Code in RStudio:
# source("UnivariateModels/hospitalization_probit.R")
# results <- run_hospitalization_probit()

# 1. Package implementation ------------------------------------------------
fit_probit_bayesm <- function(y, X, b0, A, iterations) {
  fit <- bayesm::rbprobitGibbs(
    Data = list(y = y, X = X),
    Prior = list(betabar = b0, A = A),
    Mcmc = list(R = iterations, keep = 1, nprint = 0)
  )
  fit$betadraw
}

# 2. Gibbs sampler with latent outcomes ------------------------------------
fit_probit_gibbs <- function(y, X, b0, A, iterations) {
  # beta | z ~ N(b_n, B_n). Only b_n changes as z changes.
  B_n <- chol2inv(chol(A + crossprod(X)))
  prior_term <- drop(A %*% b0)
  beta <- b0
  draws <- matrix(NA_real_, nrow = iterations, ncol = ncol(X))

  # Hospitalization requires z > 0; otherwise z is below zero.
  lower <- ifelse(y == 1, 0, -Inf)
  upper <- ifelse(y == 1, Inf, 0)

  for (s in seq_len(iterations)) {
    # Draw one latent outcome per observation, using its own mean and bounds.
    latent_mean <- drop(X %*% beta)
    z <- truncnorm::rtruncnorm(n = length(y), a = lower, b = upper,
                              mean = latent_mean, sd = 1)

    # Draw beta | z from its multivariate normal posterior conditional.
    b_n <- drop(B_n %*% (prior_term + crossprod(X, z)))
    beta <- MASS::mvrnorm(n = 1, mu = b_n, Sigma = B_n)
    draws[s, ] <- beta
  }

  draws
}

# 3. Compare both samplers on the same data and prior -----------------------
run_hospitalization_probit <- function(folder = "UnivariateModels",
                                      iterations = 10000L, burnin = 2000L,
                                      seed = 10101L) {
  data <- read.csv(file.path(folder, "2HealthMed.csv"))
  y <- data$Hosp
  X <- with(data, cbind(Intercept = 1, SHI, Female, Age, Age2))
  b0 <- rep(0, ncol(X))
  A <- diag(ncol(X))  # Prior precision. beta ~ N(0, I).

  set.seed(seed)
  bayesm_draws <- fit_probit_bayesm(y, X, b0, A, iterations)
  set.seed(seed + 1L)
  gibbs_draws <- fit_probit_gibbs(y, X, b0, A, iterations)

  keep <- seq.int(burnin + 1L, iterations)
  bayesm_draws <- bayesm_draws[keep, , drop = FALSE]
  gibbs_draws <- gibbs_draws[keep, , drop = FALSE]
  colnames(bayesm_draws) <- colnames(gibbs_draws) <- colnames(X)

  summarize <- function(draws) {
    bounds <- apply(draws, 2, quantile, probs = c(.025, .975), names = FALSE)
    cbind(mean = colMeans(draws), lower = bounds[1, ], upper = bounds[2, ])
  }
  comparison <- cbind(bayesm = summarize(bayesm_draws),
                      Gibbs = summarize(gibbs_draws))
  colnames(comparison) <- c("bayesm_mean", "bayesm_lower", "bayesm_upper",
                            "gibbs_mean", "gibbs_lower", "gibbs_upper")

  cat("Observations:", length(y), "| Hospitalizations:", sum(y),
      "| Retained draws per sampler:", length(keep), "\n")
  print(comparison, digits = 4)
  invisible(list(comparison = comparison,
                 draws = list(bayesm = bayesm_draws, gibbs = gibbs_draws)))
}

if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  folder <- dirname(normalizePath(sub("^--file=", "", script_arg)))
  run_hospitalization_probit(folder)
}

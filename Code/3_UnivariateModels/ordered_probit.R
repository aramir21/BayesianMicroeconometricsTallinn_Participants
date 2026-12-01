# Ordered probit: compare bayesm and Metropolis-within-Gibbs on
# preventive visits in 2HealthMed.
# In RStudio, source this file from Code and run either function below.

# source("UnivariateModels/ordered_probit.R")
# health <- run_ordered_probit_health()
# health$comparison


summarize_ordered_probit <- function(draws) {
  bounds <- apply(draws, 2, quantile, c(.025, .975), names = FALSE)
  cbind(mean = colMeans(draws), lower = bounds[1, ], upper = bounds[2, ])
}

# Predict exactly three visits (category 4) for a 29-year-old woman.
predict_three_visits <- function(draws) {
  eta_without <- draws[, "Female"] + 29 * draws[, "Age"] + 29^2 * draws[, "Age2"]
  eta_with <- eta_without + draws[, "SHI"]
  lower <- draws[, "cutoff_3"]
  upper <- draws[, "cutoff_4"]

  without_shi <- pnorm(upper - eta_without) - pnorm(lower - eta_without)
  with_shi <- pnorm(upper - eta_with) - pnorm(lower - eta_with)
  cbind(without_shi, with_shi, difference = with_shi - without_shi)
}

# Plot existing CATE draws in percentage points.
plot_three_visits_cate <- function(prediction_draws) {
  bayesm <- density(100 * prediction_draws$bayesm[, "difference"])
  scratch <- density(100 * prediction_draws$scratch[, "difference"])
  colors <- c("#0072B2", "#D55E00")

  plot(bayesm, col = colors[1], lwd = 2,
       xlim = range(bayesm$x, scratch$x),
       ylim = c(0, max(bayesm$y, scratch$y)),
       main = "CATE for a 29-year-old woman",
       xlab = "Change in probability of exactly three visits (percentage points)")
  lines(scratch, col = colors[2], lwd = 2, lty = 2)
  abline(v = 0, col = "grey60", lty = 3)
  legend("topright", c("bayesm", "Scratch Gibbs"), col = colors,
         lty = c(1, 2), lwd = 2, bty = "n")
}

# Plot the posterior from the scratch Gibbs sampler alone.
plot_scratch_cate <- function(scratch_draws) {
  effect <- 100 * predict_three_visits(scratch_draws)[, "difference"]
  posterior <- density(effect)
  interval <- quantile(effect, c(.025, .975), names = FALSE)
  posterior_mean <- mean(effect)
  shaded_x <- c(interval[1], posterior$x[posterior$x > interval[1] &
                                          posterior$x < interval[2]], interval[2])
  shaded_y <- approx(posterior$x, posterior$y, xout = shaded_x)$y

  old_par <- par(mar = c(4.2, 4.3, 3.8, 1), las = 1, bty = "l")
  on.exit(par(old_par))
  plot(posterior, type = "n", ylim = c(0, max(posterior$y) * 1.08),
       main = "Effect of subsidised insurance on exactly three visits",
       xlab = "Change in probability (percentage points)", ylab = "Posterior density")
  polygon(c(shaded_x[1], shaded_x, tail(shaded_x, 1)), c(0, shaded_y, 0),
          col = "#CFE8F3", border = NA)
  lines(posterior, col = "#176589", lwd = 2.5)
  abline(v = posterior_mean, col = "#176589", lty = 2)
  axis(1, at = interval, labels = FALSE, tcl = -.3, col.ticks = "#176589")
  mtext(sprintf("29-year-old woman  |  Mean %.2f pp  |  95%% CrI [%.2f, %.2f] pp",
                posterior_mean, interval[1], interval[2]),
        side = 3, line = .3, cex = .8)
}

# Each row is a posterior draw; columns are visit categories in order.
predict_visit_cates <- function(scratch_draws) {
  eta0 <- scratch_draws[, "Female"] + 29 * scratch_draws[, "Age"] +
    29^2 * scratch_draws[, "Age2"]
  eta1 <- eta0 + scratch_draws[, "SHI"]
  cutoffs <- cbind(-Inf, scratch_draws[, paste0("cutoff_", 1:5)], Inf)
  cdf0 <- pnorm(cutoffs - eta0)
  cdf1 <- pnorm(cutoffs - eta1)
  difference <- (cdf1[, 2:7] - cdf1[, 1:6]) - (cdf0[, 2:7] - cdf0[, 1:6])
  colnames(difference) <- c("0 visits", "1 visit", "2 visits", "3 visits",
                            "4 visits", "5+ visits")
  difference
}

plot_visit_cates <- function(scratch_draws) {
  estimates <- summarize_ordered_probit(100 * predict_visit_cates(scratch_draws))
  rows <- rev(seq_len(nrow(estimates)))
  colors <- ifelse(estimates[, "mean"] >= 0, "#0072B2", "#B84B00")

  old_par <- par(mar = c(4.4, 7, 4, 1.2), las = 1, bty = "n")
  on.exit(par(old_par))
  plot(estimates[, "mean"], rows, type = "n", yaxt = "n",
       xlim = range(0, estimates[, c("lower", "upper")]),
       xlab = "Change in probability (percentage points)", ylab = "",
       main = "Subsidised insurance and preventive visits")
  axis(2, at = rows, labels = rownames(estimates), tick = FALSE)
  abline(v = 0, col = "grey50", lty = 2)
  segments(estimates[, "lower"], rows, estimates[, "upper"], rows,
           col = colors, lwd = 2.5)
  points(estimates[, "mean"], rows, pch = 19, col = colors, cex = 1.2)
  mtext("29-year-old woman | Posterior means and 95% credible intervals",
        side = 3, line = .3, cex = .8)
  invisible(estimates)
}

# 1. Preventive visits in 2HealthMed ---------------------------------------
run_ordered_probit_health <- function(folder = "UnivariateModels",
                                     burnin = 10000L, iterations = 50000L,
                                     thin = 5L, seed = 10101L, tune = 1) {
  set.seed(seed)
  data <- read.csv(file.path(folder, "2HealthMed.csv"))
  y <- data$MedVisPrevOr
  X <- with(data, cbind(SHI, Female, Age, Age2))
  k <- ncol(X)
  L <- max(y)
  beta_var <- 1000
  gamma_var <- 1
  prior <- list(betabar = rep(0, k), A = diag(k) / beta_var,
                dstarbar = rep(0, L - 2L), Ad = diag(L - 2L) / gamma_var)

  fit <- bayesm::rordprobitGibbs(
    Data = list(y = y, X = X, k = L),
    Prior = prior,
    Mcmc = list(R = burnin + iterations, keep = thin,
                s = 1 / sqrt(L - 2L), nprint = 0)
  )

  # bayesm stores iterations thin, 2 * thin, and so on.
  keep <- seq_len(nrow(fit$betadraw)) * thin > burnin
  bayesm_draws <- cbind(fit$betadraw[keep, , drop = FALSE],
                        fit$cutdraw[keep, , drop = FALSE])
  colnames(bayesm_draws) <- c(colnames(X), paste0("cutoff_", seq_len(L - 1L)))

  scratch <- fit_ordered_probit_gibbs(
    y, X, iterations, burnin, tune, seed = seed + 1L,
    beta_var = beta_var, gamma_var = gamma_var, thin = thin
  )
  comparison <- cbind(summarize_ordered_probit(bayesm_draws),
                      summarize_ordered_probit(scratch$draws))
  colnames(comparison) <- c("bayesm_mean", "bayesm_lower", "bayesm_upper",
                            "scratch_mean", "scratch_lower", "scratch_upper")
  prediction_draws <- list(bayesm = predict_three_visits(bayesm_draws),
                           scratch = predict_three_visits(scratch$draws))
  prediction_summary <- cbind(summarize_ordered_probit(prediction_draws$bayesm),
                              summarize_ordered_probit(prediction_draws$scratch))
  colnames(prediction_summary) <- colnames(comparison)
  print(table(y))
  print(comparison, digits = 4)
  cat("Cutoff acceptance rate reported by bayesm:", round(fit$accept, 3), "\n",
      "Scratch cutoff acceptance after burn-in:", round(scratch$acceptance_rate, 3), "\n")
  cat("\nProbability of exactly three visits for a 29-year-old woman\n")
  print(prediction_summary, digits = 4)

  invisible(list(summary = comparison, comparison = comparison,
                 draws = list(bayesm = bayesm_draws, scratch = scratch$draws),
                 acceptance_rate = c(bayesm = fit$accept, scratch = scratch$acceptance_rate),
                 prediction = list(summary = prediction_summary, draws = prediction_draws)))
}

# Fix the first cutoff at zero. Positive gaps keep the rest ordered.
ordered_probit_cutoffs <- function(gamma) c(0, cumsum(exp(gamma)))

ordered_probit_loglik <- function(y, eta, log_gaps) {
  cutoffs <- ordered_probit_cutoffs(log_gaps)
  if (any(!is.finite(cutoffs)) || any(diff(cutoffs) <= 0)) return(-Inf)
  bounds <- c(-Inf, cutoffs, Inf)
  lower <- bounds[y] - eta
  upper <- bounds[y + 1L] - eta

  # Each category probability is the difference of two normal CDFs.
  probability <- pnorm(upper) - pnorm(lower)
  sum(log(probability))
}

# 2. Metropolis-within-Gibbs ----------------------------
fit_ordered_probit_gibbs <- function(y, X, iterations, burnin, tune, seed,
                                     beta_var, gamma_var, thin = 1L) {
  k <- ncol(X)
  gaps <- seq_len(max(y) - 2L)
  gap_index <- k + gaps

  # Use the maximum-likelihood estimates to start the chain and the
  # cutoff block of the likelihood curvature to scale the proposal.
  # Scale optimizer steps for regressors like Age2. Coefficients and
  # priors remain in the original units throughout.
  parscale <- c(1 / sqrt(colMeans(X^2)), rep(1, length(gaps)))
  mle <- optim(rep(0, k + length(gaps)), function(par) {
    value <- ordered_probit_loglik(y, drop(X %*% par[seq_len(k)]), par[gap_index])
    # Give trial points with zero category probabilities a finite penalty.
    if (is.finite(value)) -value else 1e20
  }, method = "BFGS", hessian = TRUE, control = list(parscale = parscale))
  beta <- mle$par[seq_len(k)]
  gamma <- mle$par[gap_index]

  # Independent zero-mean Gaussian priors on beta and gamma.
  prior_precision <- diag(k) / beta_var
  B_n <- chol2inv(chol(prior_precision + crossprod(X)))
  V_gamma <- chol2inv(chol(
    mle$hessian[gap_index, gap_index] + diag(length(gaps)) / gamma_var
  ))
  proposal_cov <- tune^2 * V_gamma

  # log p(gamma | beta, y, X), up to a constant, with y_star integrated out.
  log_gamma_posterior <- function(gamma, eta) {
    ordered_probit_loglik(y, eta, gamma) +
      sum(dnorm(gamma, sd = sqrt(gamma_var), log = TRUE))
  }

  set.seed(seed)
  total <- burnin + iterations
  terms <- c(colnames(X), paste0("cutoff_", seq_len(max(y) - 1L)))
  draws <- matrix(NA_real_, total, length(terms), dimnames = list(NULL, terms))
  accepted <- logical(total)

  for (s in seq_len(total)) {
    eta <- drop(X %*% beta)

    # Step 1. Update gamma | beta, y by a symmetric Gaussian random walk.
    gamma_candidate <- MASS::mvrnorm(1, mu = gamma, Sigma = proposal_cov)
    log_ratio <- log_gamma_posterior(gamma_candidate, eta) -
      log_gamma_posterior(gamma, eta)
    if (log(runif(1)) < log_ratio) {
      gamma <- gamma_candidate
      accepted[s] <- TRUE
    }

    # Step 2. Draw fresh latent outcomes using the updated cutoffs.
    cutoffs <- ordered_probit_cutoffs(gamma)
    bounds <- c(-Inf, cutoffs, Inf)
    y_star <- truncnorm::rtruncnorm(length(y), a = bounds[y], b = bounds[y + 1L],
                                     mean = eta, sd = 1)

    # Step 3. Update beta conditional on the latent outcomes.
    b_n <- drop(B_n %*% crossprod(X, y_star))
    beta <- MASS::mvrnorm(1, mu = b_n, Sigma = B_n)
    draws[s, ] <- c(beta, cutoffs)
  }

  post_burnin <- burnin + seq_len(iterations)
  keep <- post_burnin[post_burnin %% thin == 0L]
  list(draws = draws[keep, , drop = FALSE],
       acceptance_rate = mean(accepted[post_burnin]))
}

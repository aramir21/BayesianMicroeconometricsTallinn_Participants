# 401(k): instrumental-variable quantile regression at tau = 0.90.
# From Code in RStudio:
# source("4_InstrumentalVariable/401k_ivqr.R")
# results <- run_401k_ivqr(tau=0.9, step_size = 0.2)

ivqr_log_kernel <- function(y, X, Z, tau, prior_sd = sqrt(1000)) {
  n <- length(y)
  # Weight the sample moments by [tau * (1 - tau) * Z'Z / n]^{-1}.
  # This matrix is fixed, so compute it once before sampling.
  weight <- chol2inv(chol(tau * (1 - tau) * crossprod(Z) / n))

  function(beta) {
    index <- drop(X %*% beta)
    score <- tau - (y <= index)
    moment <- drop(crossprod(Z, score)) / n
    log_criterion <- -0.5 * n * sum(moment * drop(weight %*% moment))
    log_prior <- sum(dnorm(beta, mean = 0, sd = prior_sd, log = TRUE))
    log_criterion + log_prior
  }
}

sample_ivqr <- function(log_kernel, start, proposal_cov,
                        draws = 10000L, burnin = 10000L,
                        step_size = 2.4 / sqrt(length(start))) {
  stopifnot(is.numeric(step_size), length(step_size) == 1L,
            is.finite(step_size), step_size > 0)
  k <- length(start)
  total <- burnin + draws
  beta <- start
  log_current <- log_kernel(beta)
  samples <- matrix(NA_real_, total, k, dimnames = list(NULL, names(start)))
  accepted <- logical(total)

  # A Gaussian proposal increment has covariance step_size^2 * proposal_cov.
  proposal_root <- chol(proposal_cov)
  for (s in seq_len(total)) {
    increment <- drop(rnorm(k) %*% proposal_root)
    candidate <- beta + step_size * increment
    log_candidate <- log_kernel(candidate)
    if (log(runif(1)) < log_candidate - log_current) {
      beta <- candidate
      log_current <- log_candidate
      accepted[s] <- TRUE
    }
    samples[s, ] <- beta

    # Adjust the size of proposals during burn-in, then hold it fixed.
    if (s <= burnin && s %% 100L == 0L) {
      recent_rate <- mean(accepted[(s - 99L):s])
      if (recent_rate > .35) step_size <- step_size * 1.25
      if (recent_rate < .15) step_size <- step_size / 1.25
    }
  }

  keep <- burnin + seq_len(draws)
  list(draws = samples[keep, , drop = FALSE],
       acceptance_rate = mean(accepted[keep]))
}

run_401k_ivqr <- function(folder = "4_InstrumentalVariable", tau = .90,
                           draws = 10000L, burnin = 10000L, seed = 10101L,
                           step_size = 2.4 / sqrt(ncol(X))) {
  data <- read.csv(file.path(folder, "401k.csv"))
  data$assets <- data$net_tfa / 1000
  data$inc_10k <- data$inc / 10000
  formula <- assets ~ p401 + age + inc_10k + fsize + educ +
    marr + twoearn + db + pira + hown
  X <- model.matrix(formula, data)
  Z <- X
  Z[, "p401"] <- data$e401
  colnames(Z)[colnames(Z) == "p401"] <- "e401"

  # Use ordinary quantile regression to initialise the IV sampler.
  qr <- quantreg::rq(formula, data = data, tau = tau)
  prior_sd <- sqrt(1000)
  # Use the design for the proposal shape. The residual density at zero
  # supplies an initial scale, which Metropolis adjusts during burn-in.
  residual_density <- density(residuals(qr))
  f0 <- approx(residual_density$x, residual_density$y, xout = 0)$y
  proposal_cov <- (tau * (1 - tau) / f0^2) * chol2inv(chol(crossprod(X)))
  set.seed(seed + 1L)
  iv <- sample_ivqr(
    ivqr_log_kernel(data$assets, X, Z, tau, prior_sd),
    start = coef(qr)[colnames(X)], proposal_cov = proposal_cov,
    draws = draws, burnin = burnin, step_size = step_size
  )

  limits <- apply(iv$draws, 2, quantile, c(.025, .975), names = FALSE)
  iv_summary <- cbind(mean = colMeans(iv$draws), lower = limits[1, ], upper = limits[2, ])
  comparison <- rbind(iv_quantile = iv_summary["p401", ])
  cat("Participation coefficient at tau =", tau, "(thousands of dollars)\n")
  print(comparison, digits = 4)
  cat("IVQR acceptance rate after burn-in:", round(iv$acceptance_rate, 3), "\n")

  invisible(list(tau = tau, comparison = comparison, iv_summary = iv_summary,
                 iv_draws = iv$draws,
                 acceptance_rate = iv$acceptance_rate))
}

plot_401k_ivqr <- function(results) {
  effect <- results$iv_draws[, "p401"]
  old_par <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.7, 1))
  on.exit(par(old_par))
  plot(effect, type = "l", col = "#0072B2", main = "IV quantile trace",
       xlab = "Retained iteration", ylab = "Participation coefficient ($1,000)")
  plot(density(effect), col = "#0072B2", lwd = 2, main = "IV quantile quasi-posterior",
       xlab = "Participation coefficient ($1,000)", ylab = "Density")
  abline(v = mean(effect), col = "#B84B00", lty = 2)
}

# plot_401k_ivqr(results)


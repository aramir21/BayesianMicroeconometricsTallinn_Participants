# 401(k): direct reduced-form regression and Gaussian IV Gibbs sampling.
# From Code in RStudio:
# source("6_InstrumentalVariable/401k_iv.R")
# results <- run_401k_iv()
# plot_401k_iv(results)
# sensitivity <- run_401k_plausible()
# sensitivity$summary

fit_401k_reduced_form <- function(y, W, draws, burnin, seed) {
  # W contains the intercept. The eligibility coefficient is the direct ITT.
  fit <- MCMCpack::MCMCregress(
    y ~ W - 1, burnin = burnin, mcmc = draws, thin = 1, seed = seed,
    B0 = 0, c0 = .001, d0 = .001
  )
  beta <- as.matrix(fit)[, seq_len(ncol(W)), drop = FALSE]
  colnames(beta) <- colnames(W)
  beta
}

fit_401k_gibbs <- function(y, participation, X, W, draws = 5000L, burnin = 1000L,
                          direct_mean = 0, direct_sd = 0) {
  # W contains eligibility and the controls. Exact exclusion is the default.
  # Subtract the prior mean of the direct effect. When its SD is positive,
  # the outcome regression estimates its deviation from that mean.
  eligibility <- W[, "e401"]
  y <- y - direct_mean * eligibility
  B0_inv <- diag(1e-5, ncol(X))
  if (direct_sd > 0) {
    X <- cbind(X, eligibility_direct = eligibility)
    B0_inv <- diag(c(rep(1e-5, ncol(X) - 1L), 1 / direct_sd^2))
  }
  G0_inv <- diag(1e-5, ncol(W))
  nu0 <- 3
  Psi0 <- nu0 * 1000 * diag(2)  # Wishart scale for the error precision.
  Psi0_inv <- solve(Psi0)
  XtX <- crossprod(X)
  WtW <- crossprod(W)

  beta <- lm.fit(X, y)$coefficients
  gamma <- lm.fit(W, participation)$coefficients
  u <- y - drop(X %*% beta)
  v <- participation - drop(W %*% gamma)
  Sigma <- crossprod(cbind(u, v)) / length(y)

  total <- burnin + draws
  betas <- matrix(NA_real_, total, ncol(X), dimnames = list(NULL, colnames(X)))
  gammas <- matrix(NA_real_, total, ncol(W), dimnames = list(NULL, colnames(W)))
  sigmas <- matrix(NA_real_, total, 3, dimnames = list(NULL, c("sigma11", "sigma12", "sigma22")))

  for (s in seq_len(total)) {
    # 1. Structural coefficients: condition on the first-stage residual v.
    a <- Sigma[1, 2] / Sigma[2, 2]
    omega1 <- Sigma[1, 1] - a * Sigma[1, 2]
    Bn <- chol2inv(chol(B0_inv + XtX / omega1))
    bn <- drop(Bn %*% crossprod(X, y - a * v)) / omega1
    beta <- MASS::mvrnorm(1, mu = bn, Sigma = Bn)
    u <- y - drop(X %*% beta)

    # 2. First-stage coefficients: condition on the new structural residual u.
    b <- Sigma[1, 2] / Sigma[1, 1]
    omega2 <- Sigma[2, 2] - b * Sigma[1, 2]
    Gn <- chol2inv(chol(G0_inv + WtW / omega2))
    gn <- drop(Gn %*% crossprod(W, participation - b * u)) / omega2
    gamma <- MASS::mvrnorm(1, mu = gn, Sigma = Gn)
    v <- participation - drop(W %*% gamma)

    # 3. Draw the error precision from its Wishart conditional and invert.
    Psi_n <- chol2inv(chol(Psi0_inv + crossprod(cbind(u, v))))
    Omega <- rWishart(1, df = nu0 + length(y), Sigma = Psi_n)[, , 1]
    Sigma <- chol2inv(chol(Omega))

    betas[s, ] <- beta
    gammas[s, ] <- gamma
    sigmas[s, ] <- c(Sigma[1, 1], Sigma[1, 2], Sigma[2, 2])
  }

  keep <- burnin + seq_len(draws)
  beta_draws <- betas[keep, , drop = FALSE]
  if (direct_sd > 0) {
    beta_draws[, "eligibility_direct"] <- beta_draws[, "eligibility_direct"] + direct_mean
  }
  list(beta = beta_draws, gamma = gammas[keep, , drop = FALSE],
       sigma = sigmas[keep, , drop = FALSE])
}

run_401k_plausible <- function(folder = "6_InstrumentalVariable",
                               prior_mean = c(0, 0, 2),
                               prior_sd = c(0, 2, 4 / sqrt(12)),
                               draws = 5000L, burnin = 1000L, seed = 10101L) {
  stopifnot(length(prior_mean) == length(prior_sd), length(prior_sd) > 0,
            all(is.finite(prior_mean)), all(is.finite(prior_sd) & prior_sd >= 0))
  data <- read.csv(file.path(folder, "401k.csv"))
  y <- data$net_tfa / 1000
  controls <- with(data, cbind(Intercept = 1, age, inc, fsize, educ,
                               marr, twoearn, db, pira, hown))
  X <- cbind(p401 = data$p401, controls)
  W <- cbind(e401 = data$e401, controls)

  set.seed(seed)
  posterior <- lapply(seq_along(prior_sd), function(j) {
    fit <- fit_401k_gibbs(y, data$p401, X, W, draws, burnin,
                        direct_mean = prior_mean[j], direct_sd = prior_sd[j])
    direct <- if (prior_sd[j] == 0) rep(prior_mean[j], draws) else
      fit$beta[, "eligibility_direct"]
    cbind(beta = fit$beta[, "p401"], direct = direct)
  })

  # One row per prior. All asset effects are in thousands of dollars.
  intervals <- t(vapply(posterior, function(x) {
    quantile(x[, "beta"], c(.025, .975), names = FALSE)
  }, numeric(2)))
  summary <- data.frame(
    prior_mean = prior_mean, prior_sd = prior_sd,
    beta_mean = vapply(posterior, function(x) mean(x[, "beta"]), numeric(1)),
    lower = intervals[, 1], upper = intervals[, 2],
    prob_positive = vapply(posterior, function(x) mean(x[, "beta"] > 0), numeric(1))
  )
  print(summary, row.names = FALSE, digits = 4)
  invisible(list(summary = summary, draws = posterior))
}

fit_401k_rivgibbs <- function(y, participation, controls, W, draws, burnin) {
  nu0 <- 3
  # rivGibbs uses z as its entire first-stage design. Its w enters only
  # the outcome equation, so explicitly include the controls in z.
  fit <- bayesm::rivGibbs(
    Data = list(y = y, x = participation, w = controls, z = W),
    Prior = list(md = rep(0, ncol(W)), Ad = diag(1e-5, ncol(W)),
                 mbg = rep(0, ncol(controls) + 1L), Abg = diag(1e-5, ncol(controls) + 1L),
                 nu = nu0, V = diag(1 / (nu0 * 1000), 2)),
    Mcmc = list(R = burnin + draws, keep = 1, nprint = 0)
  )

  # bayesm puts an inverse-Wishart prior on Sigma. Its scale V is the
  # inverse of Psi0, the scratch sampler's Wishart scale on precision.
  keep <- burnin + seq_len(draws)
  beta <- as.vector(fit$betadraw)[keep]
  first_stage <- as.matrix(fit$deltadraw)[keep, match("e401", colnames(W))]
  effects <- cbind(participation_effect = beta, first_stage = first_stage)
  list(effects = effects, fit = fit)
}

fit_401k_rivdp <- function(y, participation, controls, W, draws, burnin) {
  # The mixture supplies the error means. Omit the explicit intercept
  # from both equations, keeping eligibility only in the first stage.
  w <- controls[, colnames(controls) != "Intercept", drop = FALSE]
  z <- W[, colnames(W) != "Intercept", drop = FALSE]
  log <- capture.output({
    out <- bayesm::rivDP(
      Data = list(y = y, x = participation, w = w, z = z),
      Mcmc = list(R = burnin + draws, keep = 1, nprint = 1000)
    )
  }, type = "message")
  keep <- burnin + seq_len(draws)
  effects <- cbind(
    participation_effect = as.vector(out$betadraw)[keep],
    first_stage = as.matrix(out$deltadraw)[keep, match("e401", colnames(z))]
  )
  list(effects = effects, fit = out, log = log)
}

run_401k_iv <- function(folder = "6_InstrumentalVariable",
                        draws = 5000L, burnin = 1000L, seed = 10101L) {
  data <- read.csv(file.path(folder, "401k.csv"))
  y <- data$net_tfa / 1000
  controls <- with(data, cbind(Intercept = 1, age, inc, fsize, educ,
                                marr, twoearn, db, pira, hown))
  X <- cbind(p401 = data$p401, controls)
  W <- cbind(e401 = data$e401, controls)

  reduced_form <- fit_401k_reduced_form(y, W, draws, burnin, seed)
  set.seed(seed)
  iv <- fit_401k_gibbs(y, data$p401, X, W, draws, burnin)
  set.seed(seed + 1L)
  riv <- fit_401k_rivgibbs(y, data$p401, controls, W, draws, burnin)
  set.seed(seed + 2L)
  riv_dp <- fit_401k_rivdp(y, data$p401, controls, W, draws, burnin)

  participation_effect <- iv$beta[, "p401"]
  first_stage <- iv$gamma[, "e401"]
  effects <- cbind(
    reduced_form_itt = reduced_form[, "e401"],
    participation_effect = participation_effect
  )
  rho <- iv$sigma[, "sigma12"] /
    sqrt(iv$sigma[, "sigma11"] * iv$sigma[, "sigma22"])
  summarize <- function(samples) {
    interval <- apply(samples, 2, quantile, c(.025, .975), names = FALSE)
    cbind(mean = colMeans(samples), lower = interval[1, ], upper = interval[2, ])
  }
  summary <- summarize(effects)
  diagnostics <- summarize(cbind(first_stage, error_correlation = rho))
  scratch <- cbind(participation_effect, first_stage)
  iv_comparison <- cbind(summarize(scratch), summarize(riv$effects),
                        summarize(riv_dp$effects))
  colnames(iv_comparison) <- c("scratch_mean", "scratch_lower", "scratch_upper",
                               "riv_mean", "riv_lower", "riv_upper",
                               "dp_mean", "dp_lower", "dp_upper")
  print(with(data, table(eligibility = e401, participation = p401)))
  cat("\nEffects on net financial assets (thousands of dollars)\n")
  print(summary, digits = 4)
  cat("\nFirst stage and error correlation\n")
  print(diagnostics, digits = 4)
  cat("\nLinear IV comparison: scratch Gibbs, rivGibbs, and rivDP\n")
  print(iv_comparison, digits = 4)
  invisible(list(summary = summary, diagnostics = diagnostics, effects = effects,
                 reduced_form = reduced_form, iv = iv, riv = riv, riv_dp = riv_dp,
                 iv_comparison = iv_comparison))
}

plot_401k_iv <- function(results) {
  curves <- lapply(as.data.frame(results$effects), density)
  titles <- c("Eligibility: reduced-form ITT", "Participation: IV")
  x_limits <- range(vapply(curves, function(curve) range(curve$x), numeric(2)))
  old_par <- par(mfrow = c(1, 2), mar = c(4, 3.8, 2.5, 1), las = 1, bty = "l")
  on.exit(par(old_par))
  for (j in seq_along(curves)) {
    curve <- curves[[j]]
    plot(curve, type = "n", xlim = x_limits, main = titles[j],
         xlab = "Thousands of dollars", ylab = "Posterior density")
    polygon(c(curve$x[1], curve$x, tail(curve$x, 1)), c(0, curve$y, 0),
            col = "#D9EEF5", border = NA)
    lines(curve, col = "#0072B2", lwd = 2)
    abline(v = results$summary[j, "mean"], col = "#B84B00", lty = 2)
  }
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  run_401k_iv(dirname(normalizePath(script)))
}

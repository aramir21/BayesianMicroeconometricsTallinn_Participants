# 401(k): reduced-form regression, Gaussian IV, and Dirichlet-process IV.
# From Code in RStudio:
# source("4_InstrumentalVariable/401k_iv.R")
# results <- run_401k_iv()
# plot_401k_iv(results)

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

fit_401k_rivgibbs <- function(y, participation, controls, W, draws, burnin) {
  nu0 <- 3
  # W adds eligibility, the excluded instrument, to the intercept and controls in w.
  fit <- bayesm::rivGibbs(
    Data = list(y = y, x = participation, w = controls, z = W), 
    Prior = list(md = rep(0, ncol(W)), Ad = diag(1e-5, ncol(W)),
                 mbg = rep(0, ncol(controls) + 1L), Abg = diag(1e-5, ncol(controls) + 1L),
                 nu = nu0, V = diag(1 / (nu0 * 1000), 2)),
    Mcmc = list(R = burnin + draws, keep = 1, nprint = 0)
  )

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

run_401k_iv <- function(folder = "4_InstrumentalVariable",
                        draws = 100L, burnin = 100L, seed = 10101L) {
  data <- read.csv(file.path(folder, "401k.csv"))
  y <- data$net_tfa / 1000
  controls <- with(data, cbind(Intercept = 1, age, inc, fsize, educ,
                                marr, twoearn, db, pira, hown))
  W <- cbind(e401 = data$e401, controls)

  reduced_form <- fit_401k_reduced_form(y, W, draws, burnin, seed)
  set.seed(seed + 1L)
  riv <- fit_401k_rivgibbs(y, data$p401, controls, W, draws, burnin)
  set.seed(seed + 2L)
  riv_dp <- fit_401k_rivdp(y, data$p401, controls, W, draws, burnin)

  effects <- cbind(
    reduced_form_itt = reduced_form[, "e401"],
    participation_effect = riv$effects[, "participation_effect"]
  )
  summarize <- function(samples) {
    interval <- apply(samples, 2, quantile, c(.025, .975), names = FALSE)
    cbind(mean = colMeans(samples), lower = interval[1, ], upper = interval[2, ])
  }
  summary <- summarize(effects)
  iv_comparison <- cbind(summarize(riv$effects), summarize(riv_dp$effects))
  colnames(iv_comparison) <- c("riv_mean", "riv_lower", "riv_upper",
                               "dp_mean", "dp_lower", "dp_upper")
  cat("\nEffects on net financial assets (thousands of dollars)\n")
  print(summary, digits = 4)
  cat("\nIV comparison: Gaussian and Dirichlet-process errors\n")
  print(iv_comparison, digits = 4)
  invisible(list(summary = summary, effects = effects,
                 reduced_form = reduced_form, riv = riv, riv_dp = riv_dp,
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

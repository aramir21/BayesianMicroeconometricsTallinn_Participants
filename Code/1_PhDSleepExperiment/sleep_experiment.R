# Ph.D. students' sleep: a hypothetical randomized experiment.
# From the Code directory in RStudio:
# source("PhDSleepExperiment/sleep_experiment.R")
# results <- run_sleep_experiment("PhDSleepExperiment")

run_sleep_experiment <- function(output_dir = ".", draws = 200000L,
                                 seed = 1234L, thresholds = c(0, .10, .20)) {
  # 1. Data: successes and failures for control and treatment.
  s0 <- 15
  f0 <- 37
  s1 <- 26
  f1 <- 26

  # 2. Expert A: match the two elicited Beta CDF probabilities.
  # Fit log shapes so that alpha and beta are positive.
  fit <- optim(log(c(1.5, 2.5)), function(log_shapes) {
    shapes <- exp(log_shapes)
    fitted <- pbeta(c(.40, .75), shapes[1], shapes[2])
    sum((fitted - c(.60, .95))^2)
  }, method = "BFGS", control = list(ndeps = c(1e-6, 1e-6), maxit = 2000,
                                    reltol = 1e-12))
  prior_a <- setNames(exp(fit$par), c("alpha", "beta"))
  post_a <- prior_a + c(s0, f0)

  # 3. Expert B: multiply each prior mass by its likelihood and normalize.
  h <- (1:11) / 20
  prior_b <- c(.05, .07, .10, .12, .15, .17, .15, .11, .06, .01, .01)
  post_b <- prior_b * dbinom(s0, s0 + f0, h)
  post_b <- post_b / sum(post_b)

  # 4. The treatment prior is uniform in both scenarios.
  prior_t <- c(1, 1)
  post_t <- prior_t + c(s1, f1)

  # 5. Draw independently from the arm posteriors and subtract pairwise.
  set.seed(seed)
  theta0_a <- rbeta(draws, post_a[1], post_a[2])
  theta1_a <- rbeta(draws, post_t[1], post_t[2])
  tau_a <- theta1_a - theta0_a

  theta0_b <- sample(h, draws, replace = TRUE, prob = post_b)
  theta1_b <- rbeta(draws, post_t[1], post_t[2])
  tau_b <- theta1_b - theta0_b

  # Repeat with the arm priors to see what they imply for the effect.
  prior_tau_a <- runif(draws) - rbeta(draws, prior_a[1], prior_a[2])
  prior_tau_b <- runif(draws) - sample(h, draws, replace = TRUE, prob = prior_b)

  # 6. Summarize the arm posteriors and the simulated effects.
  probs <- c(.025, .975)
  interval_b <- c(h[which(cumsum(post_b) >= probs[1])[1]],
                  h[which(cumsum(post_b) >= probs[2])[1]])
  group_summary <- rbind(
    "Control A" = c(post_a[1] / sum(post_a), qbeta(probs, post_a[1], post_a[2]), .95),
    "Control B" = c(sum(h * post_b), interval_b,
                    sum(post_b[h >= interval_b[1] & h <= interval_b[2]])),
    "Treatment" = c(post_t[1] / sum(post_t), qbeta(probs, post_t[1], post_t[2]), .95)
  )
  colnames(group_summary) <- c("mean", "lower", "upper", "interval_mass")

  summarize_ate <- function(tau) {
    bounds <- quantile(tau, probs, names = FALSE)
    c(mean = mean(tau), lower = bounds[1], upper = bounds[2],
      prob_positive = mean(tau > 0))
  }
  ate_summary <- rbind(A = summarize_ate(tau_a), B = summarize_ate(tau_b))

  # The mean of TRUE/FALSE values is the fraction of draws above the cutoff.
  threshold_summary <- rbind(
    data.frame(expert = "A", threshold = thresholds,
               prior_probability = sapply(thresholds, function(cutoff) mean(prior_tau_a > cutoff)),
               posterior_probability = sapply(thresholds, function(cutoff) mean(tau_a > cutoff))),
    data.frame(expert = "B", threshold = thresholds,
               prior_probability = sapply(thresholds, function(cutoff) mean(prior_tau_b > cutoff)),
               posterior_probability = sapply(thresholds, function(cutoff) mean(tau_b > cutoff)))
  )

  cat("Expert A Beta shapes\n")
  print(rbind(prior = prior_a, posterior = post_a))
  cat("\nExpert B probability masses\n")
  print(data.frame(theta0 = h, prior = prior_b, posterior = post_b), digits = 4)
  cat("\nGroup posterior summaries\n")
  print(group_summary, digits = 4)
  cat("\nSimulated ATE posterior summaries\n")
  print(ate_summary, digits = 4)
  cat("\nFraction of simulated effects above each cutoff\n")
  print(threshold_summary, row.names = FALSE, digits = 4)

  # 7. Draw the five figures used in the slides.
  figures <- file.path(output_dir, "figures")
  dir.create(figures, recursive = TRUE, showWarnings = FALSE)

  save_pdf <- function(filename, plot_code) {
    pdf(file.path(figures, filename), width = 7.6, height = 4.5)
    on.exit(dev.off())
    par(mar = c(4.3, 4.4, 1, 1), las = 1, bty = "l")
    force(plot_code)
  }

  colors <- c("#0072B2", "#D55E00")
  p <- seq(0, 1, length.out = 501)
  plot_beta <- function(prior, s, f, xlab) {
    # Normalize the binomial likelihood to integrate to one.
    curves <- cbind(dbeta(p, prior[1], prior[2]),
                    dbeta(p, s + 1, f + 1),
                    dbeta(p, prior[1] + s, prior[2] + f))
    matplot(p, curves, type = "l", col = c(colors[1], "grey40", colors[2]),
            lty = c(2, 1, 3), lwd = 2, xlab = xlab, ylab = "Density")
    legend("topright", c("Prior", "Normalized likelihood", "Posterior"),
           col = c(colors[1], "grey40", colors[2]), lty = c(2, 1, 3), lwd = 2, bty = "n")
  }
  save_pdf("sleep_control_beta.pdf", plot_beta(prior_a, s0, f0, expression(theta[0])))
  save_pdf("sleep_control_discrete.pdf", {
    barplot(rbind(prior_b, post_b), beside = TRUE, names.arg = sprintf("%.2f", h),
            col = colors, border = NA, xlab = expression(theta[0]),
            ylab = "Probability mass")
    legend("topright", c("Prior", "Posterior"), fill = colors, bty = "n")
  })
  save_pdf("sleep_treatment_beta.pdf", plot_beta(prior_t, s1, f1, expression(theta[1])))

  # Smooth the same simulated effects used in the probability calculations.
  density_a <- density(tau_a)
  density_b <- density(tau_b)
  prior_density_a <- density(prior_tau_a)
  prior_density_b <- density(prior_tau_b)
  plot_effects <- function(curves, labels, colors, line_types, limits) {
    plot(curves[[1]], type = "n", main = "", xlim = limits,
         ylim = c(0, max(sapply(curves, function(curve) max(curve$y))) * 1.08),
         xlab = expression(tau == theta[1] - theta[0]), ylab = "Density")
    abline(v = 0, col = "grey65", lty = 3)
    for (i in seq_along(curves)) {
      lines(curves[[i]], col = colors[i], lty = line_types[i], lwd = 2)
    }
    legend("topleft", labels, col = colors, lty = line_types, lwd = 2, bty = "n")
  }
  save_pdf("sleep_ate_posterior.pdf",
           plot_effects(list(density_a, density_b), c("Expert A", "Expert B"),
                        colors, c(1, 1), c(-.2, .6)))
  save_pdf("sleep_ate_prior_posterior.pdf",
           plot_effects(list(density_a, density_b, prior_density_a, prior_density_b),
                        c("Expert A posterior", "Expert B posterior",
                          "Expert A prior", "Expert B prior"),
                        rep(colors, 2), c(1, 1, 2, 2), c(-1, 1)))

  invisible(list(prior_a = prior_a, group_summary = group_summary,
                 ate_summary = ate_summary, threshold_summary = threshold_summary,
                 ate_draws = list(A = tau_a, B = tau_b)))
}

# Running via Rscript saves the figures beside this script.
if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
  run_sleep_experiment(script_dir)
}

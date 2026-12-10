# From Code in RStudio:
# source("4_InstrumentalVariable/vitamin_a.R")
# results <- run_vitamin_a()
# plot_vitamin_a(results)

# Vitamin A supplementation: Bayesian analysis of one-sided noncompliance.
# Z = assignment, D = supplement received, Y = binary outcome.

vitamin_a_counts <- data.frame(
  Z = c(1, 1, 1, 1, 0, 0),
  D = c(1, 1, 0, 0, 0, 0),
  Y = c(1, 0, 1, 0, 1, 0),
  n = c(9663, 12, 2385, 34, 11514, 74)
)

# counts - Cell-count data frame with binary assignment Z, receipt D, outcome Y, and frequency n.
# exclusion - Whether to impose a common outcome rate for never-takers across assignment groups.
# draws - Number of retained posterior draws.
# burnin - Number of initial iterations to discard.
fit_vitamin_a <- function(counts, exclusion = FALSE, draws = 2000L, burnin = 500L) {
  # In the assigned group, D identifies type. In the control group,
  # D is zero for everyone, so compliance type is latent.
  counts <- counts[order(counts$Y), ]
  assigned_c <- with(counts, n[Z == 1 & D == 1])
  assigned_n <- with(counts, n[Z == 1 & D == 0])
  control <- with(counts, n[Z == 0])

  # The two entries of each count vector refer to Y = 0 and Y = 1.
  # Start by allocating half of each control cell to compliers.
  control_c <- round(control / 2)
  terms <- c("wc", "nc1", "nc0", if (exclusion) "nn" else c("nn1", "nn0"), "late")
  posterior <- matrix(NA_real_, burnin + draws, length(terms),
                      dimnames = list(NULL, terms))

  # Update a Beta(1,1) prior with the counts of zeros and ones.
  # n - Two counts in outcome order Y = 0, then Y = 1.
  draw_rate <- function(n) rbeta(1, 1 + n[2], 1 + n[1])

  for (s in seq_len(nrow(posterior))) {
    control_n <- control - control_c

    # Draw the compliance share and the outcome rates given the types.
    wc <- rbeta(1, 1 + sum(assigned_c + control_c),
                   1 + sum(assigned_n + control_n))
    nc1 <- draw_rate(assigned_c)
    nc0 <- draw_rate(control_c)
    if (exclusion) {
      # Never-takers receive no supplement under either assignment.
      # Exclusion gives them one common outcome rate, so pool their data.
      nn0 <- draw_rate(assigned_n + control_n)
      never_rates <- nn0
    } else {
      nn1 <- draw_rate(assigned_n)
      nn0 <- draw_rate(control_n)
      never_rates <- c(nn1, nn0)
    }

    posterior[s, ] <- c(wc, nc1, nc0, never_rates, nc1 - nc0)

    # Bayes' rule gives P(complier | Z = 0, Y) in each outcome cell:
    # the probability of being a complier among deceased children (Y = 0)
    # and surviving children (Y = 1) in the control group.
    complier_weight <- wc * c(1 - nc0, nc0)
    never_weight <- (1 - wc) * c(1 - nn0, nn0)
    prob_complier <- complier_weight / (complier_weight + never_weight)
    control_c <- rbinom(2, size = control, prob = prob_complier)
  }

  posterior[burnin + seq_len(draws), , drop = FALSE]
}

# draws - Number of retained draws for each exclusion specification.
# burnin - Number of initial iterations discarded for each specification.
# seed - Random-number seed for the two Gibbs samplers.
run_vitamin_a <- function(draws = 2000L, burnin = 500L, seed = 10101L) {
  set.seed(seed)
  unrestricted <- fit_vitamin_a(vitamin_a_counts, draws = draws, burnin = burnin)
  restricted <- fit_vitamin_a(vitamin_a_counts, exclusion = TRUE,
                              draws = draws, burnin = burnin)
  effects <- cbind(unrestricted = unrestricted[, "late"],
                   exclusion = restricted[, "late"])
  bounds <- apply(effects, 2, quantile, probs = c(.025, .975), names = FALSE)
  summary <- cbind(mean = colMeans(effects), lower = bounds[1, ],
                   upper = bounds[2, ], prob_positive = colMeans(effects > 0))
  print(summary, digits = 4)

  invisible(list(summary = summary, effects = effects,
                 draws = list(unrestricted = unrestricted, exclusion = restricted)))
}

# results - List returned by run_vitamin_a(), including draws of the complier effects.
plot_vitamin_a <- function(results) {
  effects <- 100 * results$effects
  breaks <- pretty(range(effects, 0), n = 35)
  # j - Column index of an exclusion specification in the effect draw matrix.
  panels <- lapply(seq_len(ncol(effects)), function(j) {
    hist(effects[, j], breaks = breaks, plot = FALSE)
  })
  # h - Histogram object for one exclusion specification.
  ymax <- max(vapply(panels, function(h) max(h$density), numeric(1)))

  old_par <- par(mfrow = c(1, 2), mar = c(4.1, 4, 2.5, 1), las = 1)
  on.exit(par(old_par))
  titles <- c("Separate never-taker rates", "Common never-taker rate")
  for (j in seq_along(panels)) {
    plot(panels[[j]], freq = FALSE, xlim = range(breaks), ylim = c(0, ymax * 1.16),
         main = titles[j], col = "#CFE8F3", border = "white",
         xlab = "Complier contrast (percentage points)", ylab = "Posterior density")
    abline(v = 0, col = "grey50", lty = 3)
    abline(v = 100 * results$summary[j, "mean"], col = "#0072B2", lwd = 2)
    abline(v = 100 * results$summary[j, c("lower", "upper")],
           col = "#B84B00", lty = 2, lwd = 2)
    legend("topleft", c("Mean", "95% credible interval"),
           col = c("#0072B2", "#B84B00"), lty = c(1, 2), lwd = 2,
           bty = "n", cex = .78)
  }
}

if (sys.nframe() == 0L) run_vitamin_a()

# # Partial identification bounds
# unrestricted <- results$draws$unrestricted
# 
# wc   <- unrestricted[, "wc"]
# eta1 <- unrestricted[, "nc1"]
# m0   <- wc * unrestricted[, "nc0"] +
#   (1 - wc) * unrestricted[, "nn0"]
# 
# eta0_lower <- pmax(0, (m0 - (1 - wc)) / wc)
# eta0_upper <- pmin(1, m0 / wc)
# 
# bounds <- cbind(
#   lower = eta1 - eta0_upper,
#   upper = eta1 - eta0_lower
# )
# 
# # Posterior summaries of the two endpoints, in percentage points
# t(apply(100 * bounds, 2, quantile, c(.025, .5, .975)))
# 
# # Posterior probability that every effect in the identified set is positive
# mean(bounds[, "lower"] > 0)

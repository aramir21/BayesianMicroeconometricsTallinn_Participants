plot_401k_ivqr_quantiles <- function(results) {
  # Accept a list of fits or the list matrix returned by sapply().
  fits <- if (is.matrix(results)) {
    lapply(seq_len(ncol(results)), function(j) results[, j])
  } else {
    results
  }
  estimates <- do.call(rbind, lapply(fits, function(fit) {
    c(tau = fit$tau, fit$comparison["iv_quantile", ])
  }))
  estimates <- estimates[order(estimates[, "tau"]), , drop = FALSE]
  tau <- estimates[, "tau"]
  lower <- estimates[, "lower"]
  upper <- estimates[, "upper"]
  ink <- "#123D50"
  band <- "#D8EDEF"
  ticks <- seq(0.1, 0.9, 0.1)
  y_ticks <- pretty(range(0, upper))

  old_par <- par(mar = c(4.5, 5.2, 4.7, 1.4), las = 1, family = "sans",
                 col.axis = "#415762", col.lab = "#263E49")
  on.exit(par(old_par))
  plot(tau, estimates[, "mean"], type = "n", axes = FALSE,
       xlim = c(0.09, 0.91), ylim = range(y_ticks),
       xlab = expression("Quantile (" * tau * ")"),
       ylab = "Participation coefficient ($1,000)")
  abline(h = y_ticks, col = "#E8EEF0")
  polygon(c(tau, rev(tau)), c(lower, rev(upper)), col = band, border = NA)
  lines(tau, estimates[, "mean"], col = ink, lwd = 2.5)
  points(tau, estimates[, "mean"], pch = 21, bg = ink, col = "white",
         lwd = 1.2, cex = 1.3)
  axis(1, at = ticks, labels = sprintf("%.1f", ticks), col = "#B7C7CC")
  axis(2, at = y_ticks, col = NA, col.ticks = NA)
  title("401(k) participation across asset quantiles", adj = 0,
        line = 2.7, cex.main = 1.2, col.main = ink)
  mtext("IV quantile regression  |  Quasi-posterior mean and pointwise 95% interval",
        side = 3, adj = 0, line = 1.2, cex = 0.8, col = "#415762")
  invisible(estimates)
}

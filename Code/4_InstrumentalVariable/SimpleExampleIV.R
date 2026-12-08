set.seed(123)

n <- 2000
n_rep <- 1000
A <- 0.8 # Effect on treatment of instrument
B <- 1.1 # LATE (ATE). LATE and ATE are the same in this example

simulate_late <- function(n, A, B) {
  Z <- rbinom(n, size = 1, prob = 0.4)
  U <- rnorm(n)
  D <- as.integer(A * Z + U + rnorm(n) >= 0)
  Y <- B * D + U + rnorm(n)
  
  encouraged <- Z == 1
  itt_d <- mean(D[encouraged]) - mean(D[!encouraged])
  itt_y <- mean(Y[encouraged]) - mean(Y[!encouraged])
  
  late <- itt_y / itt_d
  
  c(ITT_D = itt_d, ITT_Y = itt_y, LATE = late)
}

results <- as.data.frame(t(replicate(n_rep, simulate_late(n, A, B))))
late_estimates <- results$LATE[is.finite(results$LATE)]

c(
  true_LATE = B,
  mean_LATE = mean(late_estimates),
  median_LATE = median(late_estimates),
  empirical_SD = sd(late_estimates),
  mean_first_stage = mean(results$ITT_D),
  undefined_estimates = sum(!is.finite(results$LATE))
)

quantile(late_estimates, c(0.025, 0.975))

hist(late_estimates, breaks = "FD",
     xlim = range(c(late_estimates, B)),
     main = "Wald estimates across 100 replications",
     xlab = "Estimated LATE")
abline(v = B, col = "red", lwd = 2)

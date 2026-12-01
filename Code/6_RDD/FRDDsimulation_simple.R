# Fuzzy regression discontinuity with four linear outcome regressions.
# Run from the Code folder: source("8_RDD/FRDDsimulation_simple.R")
set.seed(10101)

# 1. Simulate a running variable, eligibility, and treatment.
N <- 3000
Z <- sample(-24:24, N, replace = TRUE)
A <- as.integer(Z >= 0)
X <- sample(85:95, N, replace = TRUE)
nu <- 5
eta_true <- c(complier = 0.70, never = 0.15, always = 0.15)
type <- sample(names(eta_true), N, replace = TRUE, prob = eta_true)

# Under monotonicity, only compliers change treatment at the cutoff.
D <- as.integer(type == "always" | (type == "complier" & A == 1))

# Each row selects one of the four outcome equations.
component <- ifelse(type == "never", "n", ifelse(type == "always", "a",
                                                 ifelse(D == 0, "c0", "c1")))
means <- cbind(
  c0 = 4.5 - 0.2 * Z + 0.03 * X,
  c1 = 5.5 + 0.4 * Z + 0.03 * X,
  n = 6.8 - 0.02 * X,
  a = 5.5 - 0.04 * X
)
# These are squared Student-t scales. The error variance is
# scale2 * nu / (nu - 2).
scale2_true <- c(c0 = 0.10, c1 = 0.10, n = 0.15, a = 0.20)
mu <- means[cbind(seq_len(N), match(component, colnames(means)))]
Y <- mu + sqrt(scale2_true[component]) * rt(N, df = nu)
observed <- data.frame(Z, X, A, D, Y)
print(with(observed, table(Eligible = A, Treated = D)))

# At Z = 0 the two complier means differ by 1 at every X.
# With integer Z, the linear outcome model supplies the extrapolation
# from the nearest scores below zero to the cutoff.
true_LATE <- 1

# 2. Set up the Gibbs sampler using the observed data.
# Treatment selects the complier intercept and Z slope. Both
# treatment states use the same X column and hence the same slope.
Wc <- with(observed, cbind(c0 = 1 - D, Z0 = (1 - D) * Z,
                          c1 = D, Z1 = D * Z, X = X))
W <- with(observed, cbind(Intercept = 1, X = X))
design <- list(c = Wc, n = W, a = W)
scale_groups <- list(c = c("c0", "c1"), n = "n", a = "a")

# In mixed cells, the first candidate is always a complier.
# The other two cells reveal the compliance type directly.
cell00 <- with(observed, which(A == 0 & D == 0))
cell11 <- with(observed, which(A == 1 & D == 1))
group <- with(observed, ifelse(A == D, ifelse(D == 0, "c0", "c1"),
                               ifelse(D == 0, "n", "a")))

# One update of a Student-t regression. Given xi, the errors
# are Gaussian with observation-specific variance scale2 / xi.
# scale_group selects the appropriate squared scale for each row.
update_regression <- function(y, H, beta, scale2, scale_group, nu) {
  row_scale <- scale2[scale_group]
  residual <- y - drop(H %*% beta)
  xi <- rgamma(length(y), shape = (nu + 1) / 2,
                   rate = (nu + residual^2 / row_scale) / 2)

  # Gaussian coefficient prior N(0, 1000 I). Row weights avoid
  # building a large diagonal matrix of latent precisions.
  weights <- xi / row_scale
  precision <- diag(1 / 1000, ncol(H)) + crossprod(H, weights * H)
  rhs <- crossprod(H, weights * y)
  V_beta <- solve(precision)
  mean_beta <- drop(V_beta %*% rhs)
  beta <- MASS::mvrnorm(1, mu = mean_beta, Sigma = V_beta)
  # R <- chol(precision)
  # mean_beta <- backsolve(R, forwardsolve(t(R), rhs))
  # beta <- drop(mean_beta + backsolve(R, rnorm(ncol(H))))

  # Inverse-gamma prior with shape and rate both equal to 0.005.
  residual <- y - drop(H %*% beta)
  for (label in names(scale2)) {
    rows <- scale_group == label
    scale2[label] <- 1 / rgamma(1, shape = (0.01 + sum(rows)) / 2,
                                rate = (0.01 + sum(xi[rows] * residual[rows]^2)) / 2)
  }
  list(beta = beta, scale2 = scale2)
}

beta <- lapply(design, function(H) rep(0, ncol(H)))
scale2 <- c(c0 = 0.1, c1 = 0.1, n = 0.1, a = 0.1)
eta <- c(complier = 0.5, never = 0.25, always = 0.25)
burnin <- 1000
S <- 5000
posterior <- matrix(NA_real_, S, 4,
                    dimnames = list(NULL, c("LATE", names(eta))))

# rows contains observation indices, such as cell00 for T = 0 and D = 0.
# curve selects the outcome model: "c0" (untreated complier), "c1" (treated
# complier), "n" (never-taker), or "a" (always-taker).
# Returns one log density per selected observation under that model.
log_density <- function(rows, curve) {
  # Both complier outcomes use the joint coefficient vector "c".
  # The treatment indicators in the design select the correct intercept and Z slope.
  regression <- if (curve %in% c("c0", "c1")) "c" else curve
  mu <- drop(design[[regression]][rows, , drop = FALSE] %*% beta[[regression]])

  # Each outcome curve has its own Student-t scale, including c0 and c1.
  scale <- sqrt(scale2[[curve]])

  # Evaluate the standard t log density at (Y - mu) / scale.
  # Subtract log(scale) to account for the change back to the Y scale.
  z <- (observed$Y[rows] - mu) / scale
  dt(z, df = nu, log = TRUE) - log(scale)
}

# 3. Alternate between imputing types and updating model parameters.
for (s in seq_len(burnin + S)) {
  # Ineligible and untreated: complier or never-taker.
  # Each weight is the type share times the outcome density.
  # eta holds the population probabilities of the three compliance types
  log_c0 <- log(eta["complier"]) + log_density(cell00, "c0")
  log_n <- log(eta["never"]) + log_density(cell00, "n")
  # plogis(log_c0 - log_n) computes weight_c0 / (weight_c0 + weight_n).
  prob_complier_00 <- plogis(log_c0 - log_n)
  is_complier_00 <- rbinom(length(cell00), size = 1, prob = prob_complier_00)
  group[cell00] <- ifelse(is_complier_00 == 1, "c0", "n")

  # Eligible and treated: complier or always-taker. Use the same rule.
  log_c1 <- log(eta["complier"]) + log_density(cell11, "c1")
  log_a <- log(eta["always"]) + log_density(cell11, "a")
  prob_complier_11 <- plogis(log_c1 - log_a)
  is_complier_11 <- rbinom(length(cell11), size = 1, prob = prob_complier_11)
  group[cell11] <- ifelse(is_complier_11 == 1, "c1", "a")

  # Dirichlet posterior = prior counts (1, 1, 1) plus sampled type counts.
  counts <- c(sum(group %in% c("c0", "c1")), sum(group == "n"), sum(group == "a"))
  eta[] <- MCMCpack::rdirichlet(1, alpha = 1 + counts)
  # eta[] <- rgamma(3, shape = 1 + counts)
  # eta <- eta / sum(eta)

  # Refresh the latent precisions after drawing types, then update
  # coefficients by type. Compliers share coefficients on X, while
  # c0 and c1 retain separate squared scales.
  for (type_name in names(design)) {
    labels <- scale_groups[[type_name]]
    rows <- group %in% labels
    fit <- update_regression(observed$Y[rows], design[[type_name]][rows, , drop = FALSE],
                             beta[[type_name]], scale2[labels], group[rows], nu)
    beta[[type_name]] <- fit$beta
    scale2[labels] <- fit$scale2
  }

  if (s > burnin) {
    # At Z = 0, the common X term cancels for every X.
    posterior[s - burnin, ] <- c(beta$c[3] - beta$c[1], eta)
  }
}

# 4. Report the posterior. The complier share is the first-stage jump
# in this model because the type shares are constant in Z.
results <- t(apply(posterior, 2, function(draws) {
  c(mean = mean(draws), lower = quantile(draws, 0.025, names = FALSE),
    upper = quantile(draws, 0.975, names = FALSE))
}))
results <- cbind(truth = c(LATE = true_LATE, eta_true), results)
print(round(results, 3))

if (interactive()) {
  plot(density(posterior[, "LATE"]), main = "Complier effect at the cutoff",
       xlab = "LATE at Z = 0", lwd = 2)
  abline(v = true_LATE, col = "firebrick", lty = 2, lwd = 2)
  legend("topright", "True LATE", col = "firebrick", lty = 2, lwd = 2, bty = "n")
}

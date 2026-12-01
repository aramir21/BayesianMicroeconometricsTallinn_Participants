# BETEL for the effect of 401(k) participation on net financial assets.
# From Code in RStudio: source("6_InstrumentalVariable/401k_ivbetel.R")

# source("6_InstrumentalVariable/401k_ivbetel.R")
# results <- run_401k_ivbetel()
# results$comparison

prepare_401k_betel <- function(folder = "6_InstrumentalVariable") {
  data <- read.csv(file.path(folder, "401k.csv"))
  data$y <- data$net_tfa / 1000
  data$age_10 <- (data$age - 40) / 10
  data$inc_10k <- data$inc / 10000
  controls <- ~ age_10 + inc_10k + fsize + educ + marr + twoearn + db + pira + hown
  C <- model.matrix(controls, data)
  X <- cbind(C[, 1, drop = FALSE], p401 = data$p401, C[, -1, drop = FALSE])
  H <- cbind(C, e401 = data$e401)
  y <- data$y

  # With one excluded instrument, 2SLS solves the sample moments exactly.
  start <- drop(solve(crossprod(H, X), crossprod(H, y)))
  list(data = data, y = y, X = X, H = H, start = start, controls = controls)
}

betel_proposal_cov <- function(example) {
  # Multiply each row of H (intercept, nine controls, and eligibility) by its 
  # residual to get the N-by-11 moment matrix G.
  G <- example$H * drop(example$y - example$X %*% example$start)
  # Compute B = (H'X)^(-1) G' with solve(), then form B B' to get 
  # the robust IV covariance matrix.
  tcrossprod(solve(crossprod(example$H, example$X), t(G)))
}

# 1. Package solution with betel2 ----------------------------------------
fit_401k_betel_package <- function(example, draws, burnin, seed) {
  # The Windows package build calls Rcpp routines without loading its DLL.
  loadNamespace("Rcpp")
  # Keep only model variables. The CSV's row-ID column is named X in R
  # and would collide with the package's internally generated design.
  data <- example$data[c("y", "p401", all.vars(example$controls), "e401")]
  # Work on a smaller outcome scale for the package's tilt optimizer.
  # Transform the start and prior along with y, then convert draws back.
  outcome_scale <- 100
  data$y <- data$y / outcome_scale
  model <- betel2::make_etel_model(
    data = data, model = "iv",
    formula = y ~ p401, wformula = example$controls,
    mformula = example$controls, zformula = ~ e401, vformula = NULL
  )

  # Use the package's moment compiler and MCMC engine. Supply the 2SLS
  # proposal directly because bayesetel's automatic proposal can stick.
  template <- betel2::etel_start_values(model, method = "zeros")
  start <- example$start
  names(start)[names(start) == "(Intercept)"] <- "x_int"
  start <- start[names(template)] / outcome_scale

  k <- length(start)
  set.seed(seed)
  fit <- betel2::betelsingleblockr(
    # Start the sampler at the 2SLS estimate.
    theta0_in = unname(start),
    # Compile the moment equations into a C++ function. The sampler uses
    # this pointer to compute one row of moments per household at each proposal.
    gfuncptr = betel2::compile_etel_moments(model),
    # Extract the model's working data as the numeric matrix expected by
    # the compiled function, with columns in the model's order.
    data = as.matrix(betel2::etel_get_data(model)),

    # Start the tilt at zero. The gradient is the vector of weighted moments.
    # Allow up to 500 iterations and target a maximum absolute gradient of 1e-7.
    lam0 = rep(0, ncol(example$H)),
    maxiterlam = 500L, mingrlam = 1e-7,

    # Independent Student-t priors: zero location, five degrees of freedom,
    # and scale sqrt(600) before converting to the package's outcome units.
    theta0_ = rep(0, k), Theta0_ = rep(sqrt(600) / outcome_scale, k),
    nu = 5,

    # Fixed Student-t proposal centred at 2SLS. Pprop is its inverse scale
    # matrix. The package requires grad but the sampler does not use it.
    grad = rep(0, k), muprop = unname(start),
    Pprop = solve(betel_proposal_cov(example) / outcome_scale^2),
    nuprop = 15,

    # Preallocate the retained coefficients, log targets (pm), and log
    # proposal densities (qm). Set burn-in, draw count, and progress frequency.
    thetam = matrix(0, k, draws), pm = numeric(draws),
    qm = numeric(draws), n0 = burnin, m = draws, counter = 0L, printstep = 1000
  )
  samples <- t(fit$thetam) * outcome_scale
  colnames(samples) <- colnames(example$X)
  attr(samples, "acceptance") <- fit$rate
  samples
}

# 2. Independence Metropolis-Hastings from scratch ------------------------
# Solve for the tilted weights using Newton steps on the log mean exponential.
# G contains the observation-level moment contributions.
betel_tilt <- function(G, tolerance = 1e-8) {
  # Rescaling columns changes the units of lambda and preserves the weights.
  # This puts the moments on comparable numerical scales for the tilting solver.
  # It makes the tilting problem easier to solve numerically.
  G <- sweep(G, 2, sqrt(colMeans(G^2)), "/")
  if (any(!is.finite(G))) return(NULL)

  lambda <- numeric(ncol(G))
  for (iteration in seq_len(50L)) {
    eta <- drop(G %*% lambda)
    centered <- eta - max(eta)
    weights <- exp(centered)
    weights <- weights / sum(weights)
    # With theta fixed, the chain rule for log(mean(exp(G %*% lambda)))
    # gives gradient = sum_i p_i * g_i = G' p, where p_i is the tilted weight.
    gradient <- drop(crossprod(G, weights))

    if (max(abs(gradient)) < tolerance) {
      # Let c_i = centered[i]. The tilted weight is p_i = exp(c_i) / sum(exp(centered)).
      # Using mean() in place of sum() adds the constant N * log(N).
      # This constant cancels in the Metropolis-Hastings acceptance ratio.
      log_etel <- sum(centered) - nrow(G) * log(mean(exp(centered)))
      return(list(weights = weights, log_etel = log_etel))
    }

    # The quotient rule gives grad(p_i) = p_i * (g_i - gradient).
    # Differentiating sum_i p_i * g_i then gives the weighted covariance:
    # sum_i p_i * g_i * g_i' - gradient * gradient'.
    hessian <- crossprod(G * sqrt(weights)) - tcrossprod(gradient)
    direction <- tryCatch(solve(hessian, gradient), error = function(e) NULL)
    if (is.null(direction)) return(NULL)

    # Shorten the Newton step until the dual objective decreases.
    step <- 1
    eta_direction <- drop(G %*% direction)
    # This weighted change has the same sign as the change in the dual.
    while (step > 1e-8 && !isTRUE(sum(weights * expm1(-step * eta_direction)) < 0)) {
      step <- step / 2
    }
    if (step <= 1e-8) return(NULL)
    lambda <- lambda - step * direction
  }
  NULL
}

fit_401k_betel_mh <- function(example, draws, burnin, seed) {
  y <- example$y
  X <- example$X
  H <- example$H
  theta <- example$start
  k <- ncol(X)

  # Both implementations use independent t_5 priors with SD sqrt(1000).
  prior_scale <- sqrt(1000 * (5 - 2) / 5)
  log_posterior <- function(theta) {
    G <- H * drop(y - X %*% theta)
    tilt <- betel_tilt(G)
    if (is.null(tilt)) return(-Inf)
    tilt$log_etel + sum(dt(theta / prior_scale, df = 5, log = TRUE))
  }

  # Fixed Student-t independence proposal centred at 2SLS. The robust
  # 2SLS covariance is used as the proposal's scale matrix.
  proposal_center <- example$start
  proposal_scale <- betel_proposal_cov(example)
  proposal_df <- 15
  log_proposal <- function(theta) {
    mvtnorm::dmvt(theta, delta = proposal_center, sigma = proposal_scale,
                  df = proposal_df, log = TRUE)
  }

  set.seed(seed)
  log_current <- log_posterior(theta)
  log_q_current <- log_proposal(theta)
  if (!is.finite(log_current)) stop("Could not tilt the moments at the IV start.")
  samples <- matrix(NA_real_, draws, k, dimnames = list(NULL, names(theta)))
  accepted <- logical(burnin + draws)
  failed_tilts <- 0L
  for (s in seq_len(burnin + draws)) {
    candidate <- drop(mvtnorm::rmvt(
      1, delta = proposal_center, sigma = proposal_scale,
      df = proposal_df, type = "shifted"
    ))
    log_candidate <- log_posterior(candidate)
    log_q_candidate <- log_proposal(candidate)
    log_ratio <- log_candidate - log_current + log_q_current - log_q_candidate
    if (!is.finite(log_candidate)) failed_tilts <- failed_tilts + 1L
    if (log(runif(1)) < log_ratio) {
      theta <- candidate
      log_current <- log_candidate
      log_q_current <- log_q_candidate
      accepted[s] <- TRUE
    }

    if (s > burnin) samples[s - burnin, ] <- theta
  }

  list(draws = samples, acceptance = mean(accepted[burnin + seq_len(draws)]),
       failed_tilts = failed_tilts)
}

run_401k_ivbetel <- function(folder = "6_InstrumentalVariable",
                              draws = 2000L, burnin = 1000L, seed = 10101L,
                              run_package = TRUE) {
  example <- prepare_401k_betel(folder)
  fits <- list()
  if (run_package) {
    fits$betel2 <- fit_401k_betel_package(example, draws, burnin, seed + 1L)
  }
  mh <- fit_401k_betel_mh(example, draws, burnin, seed)
  fits$scratch <- mh$draws

  summarize <- function(draws) {
    beta <- draws[, "p401"]
    ci <- quantile(beta, c(.025, .975), names = FALSE)
    c(mean = mean(beta), lower = ci[1], upper = ci[2])
  }
  comparison <- t(vapply(fits, summarize, numeric(3)))
  cat("Participation effect (thousands of dollars)\n")
  print(comparison, digits = 4)
  cat("Scratch MH acceptance rate:", round(mh$acceptance, 3), "\n")
  cat("Scratch proposals without a converged tilt:", mh$failed_tilts, "\n")
  invisible(list(comparison = comparison, draws = fits, mh = mh))
}

plot_401k_ivbetel <- function(results) {
  old_par <- par(mfrow = c(length(results$draws), 1))
  on.exit(par(old_par))
  limits <- range(vapply(results$draws, function(draws) range(draws[, "p401"]), numeric(2)), 3)
  for (method in names(results$draws)) {
    beta <- results$draws[[method]][, "p401"]
    plot(beta, type = "l", main = method, ylim = limits,
         xlab = "Retained iteration", ylab = "Effect ($1,000)")
    abline(h = 3, lty = 2)
    print(c(prob_below_3000 = mean(beta < 3)))
  }
}


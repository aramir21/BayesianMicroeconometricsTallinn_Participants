# BETEL for the effect of 401(k) participation on net financial assets.
# From Code in RStudio:

# source("4_InstrumentalVariable/401k_ivbetel.R")
# results <- run_401k_ivbetel()
# plot_401k_ivbetel(results)

prepare_401k_betel <- function(folder = "4_InstrumentalVariable") {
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

# Package fit with betel2 ------------------------------------------------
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

run_401k_ivbetel <- function(folder = "4_InstrumentalVariable",
                            draws = 2000L, burnin = 1000L, seed = 10101L) {
  example <- prepare_401k_betel(folder)
  samples <- fit_401k_betel_package(example, draws, burnin, seed + 1L)
  beta <- samples[, "p401"]
  interval <- quantile(beta, c(.025, .975), names = FALSE)
  summary <- c(mean = mean(beta), lower = interval[1], upper = interval[2])
  cat("Participation effect (thousands of dollars)\n")
  print(summary, digits = 4)
  invisible(list(summary = summary, draws = samples))
}

plot_401k_ivbetel <- function(results) {
  beta <- results$draws[, "p401"]
  plot(beta, type = "l", main = "betel2", ylim = range(beta, 3),
       xlab = "Retained iteration", ylab = "Effect ($1,000)")
  abline(h = 3, lty = 2)
  print(c(prob_below_3000 = mean(beta < 3)))
}


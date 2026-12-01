# Staggered DiD: minimum wages and teen employment
# Chib and Shimizu (2026), Section 4.2: https://arxiv.org/abs/2505.18391
# Install did from CRAN for the data and bdid from the authors' website:
# https://siddharthachib.org/rpackages/bdid/
# From the Code folder: source("7_DiD/DiD_staggered.R")

################## Running using the package help #############################
# Setting prePT = FALSE works well, but prePT = TRUE has issues.
library(did)
library(dplyr)
library(bdid)
library(ggplot2)
library(cowplot)
library(coda)

data(mpdta)

outlsNew <- bdid(
  data = mpdta,
  clusterid = "countyreal",
  time = "year",
  yname = "lemp",
  datefirsttreated = "first.treat",
  wnames = c("lpop"),
  prePT = FALSE,
  m = 10000
)

summary(outlsNew)
plot(outlsNew) 
###############################################################################

data("mpdta", package = "did")

# One row per county and year. first.treat is the year of the first
# minimum-wage increase, or 0 for counties that were never treated.
panel <- subset(mpdta, year %in% 2003:2007)
panel <- panel[order(panel$countyreal, panel$year), ]

# Define county size once using 2003 log population, before treatment.
# Use that same baseline measure as a covariate in every fit.
baseline <- subset(panel, year == 2003)
baseline$size <- ifelse(baseline$lpop < 3.2578, "Small", "Large")
county <- match(panel$countyreal, baseline$countyreal)
panel$size <- baseline$size[county]
panel$lpop_2003 <- baseline$lpop[county]

# Check the cohort-by-size counts against Table 3 in the paper.
print(with(baseline, table(first.treat, size = factor(size, c("Small", "Large")))))

# Work around a bdid 1.0.0 error when reporting prior ATT moments.
# With prePT = TRUE, the prior stores a baseline level followed by the
# post-adoption increments. Keep the baseline column (zero for ATT) and
# the post-adoption columns. This only changes prior reporting.
bdid_fit <- bdid::bdid
if (utils::packageVersion("bdid") == "1.0.0") {
  fit_body <- as.list(body(bdid_fit))
  prior_summary <- which(vapply(fit_body, function(expr) {
    is.call(expr) && identical(expr[[1]], as.name("=")) &&
      identical(expr[[2]], as.name("priormeanattls")) &&
      grepl("Lpost %*% mud", paste(deparse(expr), collapse = " "), fixed = TRUE)
  }, logical(1)))
  if (length(prior_summary) == 1L) {
    restrict_prior_matrix <- quote(if (prePT) {
      Lpostls <- lapply(Lpostls, function(Lpost) {
        keep <- unique(c(1L, which(colSums(abs(Lpost)) > 0)))
        Lpost[, keep, drop = FALSE]
      })
    })
    body(bdid_fit) <- as.call(append(fit_body, list(restrict_prior_matrix),
                                    after = prior_summary - 1L))
  }
}

# ATT(s,t) is the average effect in period t for counties first treated
# in period s. Period 1 is 2003, so the treated cohorts are s = 2, 4, 5.
# The outcome lemp is log teen employment. A post-treatment ATT compares
# observed employment with the estimated path under no wage increase.
fit_did <- function(data, pre_pt) {
  bdid_fit(
    data = data,
    clusterid = "countyreal",
    time = "year",
    yname = "lemp",
    datefirsttreated = "first.treat",
    wnames = "lpop_2003",
    # The package uses roughly 15% of each cohort to build the prior.
    # The remaining counties are used to estimate the posterior.
    trainpct = 0.15,
    prePT = pre_pt,
    n0 = 1000, m = 10000, mm = 1000,
    seed = 2026
  )
}

# Both models use parallel trends to construct post-treatment
# counterfactuals. prePT controls whether parallel trends is also imposed
# before adoption. With prePT = FALSE, pre-treatment pseudo-ATTs can be
# inspected as a diagnostic.
#
# bdid 1.0.0 takes one sample per call. Use separate small- and large-county
# fits to illustrate heterogeneity alongside the pooled fit. The paper's
# two-stratum estimates come from a joint model.
samples <- list(
  Pooled = panel,
  Small = subset(panel, size == "Small"),
  Large = subset(panel, size == "Large")
)

fits <- lapply(samples, function(data) {
  list(prePT_off = fit_did(data, FALSE), prePT_on = fit_did(data, TRUE))
})

# Posterior ATT summaries, including credible intervals, by cohort.
for (sample_name in names(fits)) {
  for (model_name in names(fits[[sample_name]])) {
    cat("\n", sample_name, " / ", model_name, "\n", sep = "")
    summary(fits[[sample_name]][[model_name]])
  }
}

# Compare pre-trend restrictions within each sample. Each pair uses the
# same training split. Marginal likelihoods across rows use different data.
log_ml <- t(vapply(fits, function(pair) {
  vapply(pair, function(fit) fit$logml, numeric(1))
}, numeric(2)))
print(round(log_ml, 2))

# The pooled plot shows post-treatment ATTs and pre-treatment pseudo-ATTs.
# Replace Pooled with Small or Large to inspect either stratum.
plot(fits$Pooled$prePT_off, type = "interval")

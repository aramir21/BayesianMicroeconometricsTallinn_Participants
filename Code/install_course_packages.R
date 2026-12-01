# Run in a fresh R session from the Code folder:
# source("install_course_packages.R")
#
# This creates a project library and records the versions in renv.lock.
# Once the lockfile exists, renv::restore() rebuilds the recorded environment.
# Stan and BETEL compile C++ during use. On Windows, install Rtools matching
# your R version before running those examples.
#
# Download the three author packages below and place their archives in
# Code/renv/cellar, using PACKAGE_VERSION.tar.gz or a compatible Windows
# PACKAGE_VERSION.zip. Keep the same archives available for renv::restore().
# bayesrdd: https://siddharthachib.org/rpackages/rdd/
# bdid:     https://siddharthachib.org/rpackages/bdid/
# betel2:   https://siddharthachib.org/rpackages/betel2/

setup_course <- function() {
  if (!file.exists("BayesianMicroeconometricsTallinn.Rproj")) {
    stop("Run this script from the Code folder.")
  }

  # Direct dependencies of the current R scripts. Base R packages such
  # as splines, stats, and utils already come with R.
  cran <- c("bayesm", "coda", "cowplot", "did", "dplyr", "ggplot2", "MASS",
            "MCMCpack", "mvtnorm", "quantreg", "readxl", "rstan", "truncnorm")
  author <- c("bayesrdd", "bdid", "betel2")

  # Dependencies declared by the current author archives, including
  # build dependencies for source installations.
  author_deps <- list(
    bayesrdd = c("devtools", "roxygen2", "Rcpp", "RcppArmadillo",
                "reshape2", "scales", "gridExtra", "tikzDevice"),
    bdid = c("rlang", "magrittr"),
    betel2 = c("devtools", "Rcpp", "RcppXPtrUtils", "RcppArmadillo",
               "numDeriv", "ucminf", "ao", "pracma")
  )

  options(repos = c(CRAN = "https://cloud.r-project.org"))
  if (!requireNamespace("renv", quietly = TRUE)) {
    install.packages("renv")
  }
  if (file.exists("renv/activate.R")) {
    renv::load()
  } else {
    renv::init(bare = TRUE, restart = FALSE)
  }

  cellar <- file.path("renv", "cellar")
  dir.create(cellar, showWarnings = FALSE)
  archives <- list.files(cellar, recursive = TRUE)
  extension <- if (.Platform$OS.type == "windows") "(tar[.]gz|zip)" else "tar[.]gz"
  available <- vapply(author, function(pkg) {
    any(grepl(paste0("^", pkg, "_.+[.]", extension, "$"), basename(archives)))
  }, logical(1))

  installed_here <- function(packages) {
    intersect(packages, rownames(installed.packages(lib.loc = renv::paths$library())))
  }
  cran_install <- unique(c(cran, unlist(author_deps[available], use.names = FALSE)))
  missing_cran <- setdiff(cran_install, installed_here(cran_install))
  if (length(missing_cran)) renv::install(missing_cran)

  for (pkg in setdiff(author[available], installed_here(author))) {
    renv::install(pkg)
  }

  required <- c(cran, author)
  installed <- installed_here(required)
  loadable <- installed[vapply(installed, requireNamespace, logical(1), quietly = TRUE)]
  missing <- setdiff(required, loadable)
  if (length(missing)) {
    stop("Setup is incomplete. Missing or unloadable: ", paste(missing, collapse = ", "),
         ". Place any missing author archives in Code/renv/cellar and rerun.")
  }

  renv::snapshot(packages = c("renv", required, cran_install), prompt = FALSE)
  message("Course packages are ready. Versions recorded in renv.lock.")
}

setup_course()

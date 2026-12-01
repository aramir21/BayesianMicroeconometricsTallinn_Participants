# Course R environment

The setup script uses `renv` to give the course its own R package library. Open `BayesianMicroeconometricsTallinn.Rproj` in RStudio so that `Code` is the working directory. Use the same R version on each computer when possible. On Windows, install the matching version of Rtools for the Stan and BETEL examples, which compile C++.

## Set up the first computer

1. In `Code`, create a folder named `renv/cellar`.
2. Download compatible archives for the three author packages and place them in `Code/renv/cellar`. Use the original archive names, such as `bdid_1.0.0.zip`. Use a Windows binary ZIP or a source `.tar.gz` archive.

   - [bayesrdd](https://siddharthachib.org/rpackages/rdd/)
   - [bdid](https://siddharthachib.org/rpackages/bdid/)
   - [betel2](https://siddharthachib.org/rpackages/betel2/)

3. In a fresh RStudio session, run this in the **R Console** with an internet connection:

   ```r
   source("install_course_packages.R")
   ```

   The script installs the packages and their dependencies, checks that the course packages load, and writes `renv.lock` after a successful setup.

## Restore the same versions on another computer

1. Clone or copy the course repository. Include `Code/renv.lock`, `Code/.Rprofile`, and `Code/renv/activate.R` from the first computer. Copy the three author archives of the recorded versions into `Code/renv/cellar`, using builds compatible with the destination computer.
2. Open `Code/BayesianMicroeconometricsTallinn.Rproj`. Once `renv` has initialized, run:

   ```r
   renv::restore()
   ```

   The new computer builds its own library from the lockfile. You can leave `Code/renv/library` behind when copying the project.

If `renv.lock` has yet to be generated, follow the first-computer instructions. That installs the package versions available at setup time.

## Packages used by the course scripts

- **CRAN** — `bayesm`, `coda`, `cowplot`, `did`, `dplyr`, `ggplot2`, `MASS`, `MCMCpack`, `mvtnorm`, `quantreg`, `readxl`, `rstan`, `truncnorm`
- **Author packages** — `bayesrdd`, `bdid`, `betel2`
- **Environment manager** — `renv`

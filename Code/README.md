# Course R environment

## Set up before the course

1. Download or clone the full course repository. If you download a ZIP, extract it first. On Windows, use a short local path outside OneDrive, such as `C:\course`.
2. Open `Code/BayesianMicroeconometricsTallinn.Rproj` in RStudio. The lockfile was recorded with R 4.5.2. Use that version if possible. On Windows, install the version of Rtools that matches your R version if a package needs to build from source. Rtools is also needed for the Stan and BETEL examples that compile C++.
3. With internet access, run the following command in the RStudio Console. If prompted to proceed, enter `y`.

   ```r
   renv::restore()
   ```

   This installs the versions in `Code/renv.lock` into a project-specific library. The repository includes Windows archives for `bayesrdd`, `bdid`, and `betel2` in `Code/renv/cellar`. On other platforms, use source archives matching the versions in the lockfile. The download pages are listed below.

## If setup takes a long time or fails

- The console can stay on one line while a package compiles. On Windows, CPU activity from `cc1plus.exe` in Task Manager can confirm that C++ compilation is still active.
- If Windows reports `Access is denied` or `moving to final location failed`, close the project, extract a fresh copy to a short path outside OneDrive, reopen the project there, and run `renv::restore()` again.
- If the error persists, send the course instructor the full console error, your operating system, and your R version. Run `R.version.string` in the Console to check your R version.

## Maintain or regenerate the lockfile

Use the setup script when creating a lockfile or intentionally updating the course package versions.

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

## Packages used by the course scripts

- **CRAN** — `bayesm`, `coda`, `cowplot`, `did`, `dplyr`, `ggplot2`, `MASS`, `MCMCpack`, `mvtnorm`, `quantreg`, `readxl`, `rstan`, `truncnorm`
- **Author packages** — `bayesrdd`, `bdid`, `betel2`
- **Environment manager** — `renv`

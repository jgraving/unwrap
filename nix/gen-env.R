# Generate nix/default.nix, the optional Nix environment for this repository.
#
# The Nix shell is an alternative to the renv + uv setup on the R setup
# page, not a replacement: renv.lock stays the source of truth for R
# package versions. This script reads renv.lock so the two stay in step,
# and hands the package list to rix (https://docs.ropensci.org/rix/),
# which pins everything to one dated rstats-on-nix snapshot of nixpkgs.
#
# Regenerate after changing renv.lock or SNAPSHOT_DATE, from the
# repository root:
#
#   nix-shell nix/rix-shell.nix --run "Rscript nix/gen-env.R"
#
# then rebuild with `nix-shell nix/default.nix --run true` and commit nix/default.nix. The
# Nix environment workflow (.github/workflows/nix-env.yml) fails when
# nix/default.nix and this script's output differ.

library(rix)

# rix and this script sort package names; fix the collation so the
# output is the same on every machine (and in CI's drift check).
invisible(Sys.setlocale("LC_COLLATE", "C"))

# A date from rix::available_dates(). 2026-11-16 is the first snapshot
# after the RSPM CRAN snapshot renv restores against (2026-11-03): it
# carries R 4.6.2 (renv.lock records R 4.5.3, which no current snapshot
# has), brms 2.23.0, rstan 2.32.7, StanHeaders 2.39.1.1 and CmdStan
# 2.40.0, the version the R setup page installs.
SNAPSHOT_DATE <- "2026-11-16"

lock <- jsonlite::fromJSON("renv.lock", simplifyVector = FALSE)$Packages

# cmdstanr is not on CRAN, so it comes from git at the v0.9.0 tag that
# renv.lock records (from Stan's r-universe).
git_pkgs <- list(
  list(
    package_name = "cmdstanr",
    repo_url = "https://github.com/stan-dev/cmdstanr",
    commit = "da99e2ba954658bdad63bffb738c4444c33a4e0e" # tag v0.9.0
  )
)

# Every other locked package comes from the snapshot's CRAN set, so a
# handful differ from renv.lock by a patch release (ggplot2 4.0.4,
# StanHeaders 2.39.1.1, arrow 26.0.1, systemfonts 1.3.3, otel 0.3.0).
# Three are locked at non-CRAN builds and use the snapshot's CRAN
# release instead: posterior 1.7.0 (1.7.1 is a release for the JOSS
# paper with no code changes), loo 2.10.1 (renv picked up an r-universe
# 2.10.1.9000 build only because r-universe was on the repos list) and
# bayesplot 1.16.0 (not used directly by the repository). Taking these
# from git as well would put a second posterior next to the one brms
# and loo depend on. renv is left out: the Nix shell does not use the
# renv project library.
r_pkgs <- setdiff(sort(names(lock)), c("cmdstanr", "renv"))

rix(
  date = SNAPSHOT_DATE,
  r_pkgs = r_pkgs,
  git_pkgs = git_pkgs,
  system_pkgs = c(
    "cmdstan",   # CmdStan, prebuilt; brms/cmdstanr compile models against it
    "python312", # interpreter for the uv-managed Python environment
    "uv",
    "quarto",    # render the notebooks_r/*.qmd files
    "pandoc",
    "git"
  ),
  ide = "none",
  project_path = "nix",
  overwrite = TRUE,
  print = FALSE,
  shell_hook = paste(
    sep = "\n    ",
    # cmdstanr finds CmdStan through this variable, so no install_cmdstan().
    "export CMDSTAN=${pkgs.cmdstan}/opt/cmdstan",
    # Skip the renv autoloader in .Rprofile (if renv::activate() was ever
    # run here) so R uses the Nix library, not the renv project library.
    "export RENV_ACTIVATE_PROJECT=FALSE",
    # uv builds its venvs on the Nix Python 3.12 on PATH and never
    # downloads an interpreter of its own.
    "export UV_PYTHON_PREFERENCE=only-system",
    "export UV_PYTHON_DOWNLOADS=never"
  )
)

# rix adds zlib, libstdc++ and the Nix glibc to LD_LIBRARY_PATH whenever
# uv is in system_pkgs, so that pip wheels find their C and C++
# libraries. The glibc entry breaks the shell: host programs that R and
# Python start, such as /bin/sh on Ubuntu, then load the Nix libc and
# die with a symbol lookup error, and on macOS glibc does not exist, so
# the shell does not even evaluate. The Nix Python already runs on the
# Nix glibc, so wheels do not need it on the path; keep zlib and
# libstdc++ only.
nix_file <- "nix/default.nix"
nix <- readLines(nix_file)
rix_libs <- "(with pkgs; [ zlib gcc.cc glibc stdenv.cc.cc ])"
fixed_libs <- "(with pkgs; [ zlib stdenv.cc.cc ])"
hits <- grepl(rix_libs, nix, fixed = TRUE)
if (sum(hits) != 1)
  stop("Expected one rix LD_LIBRARY_PATH line in default.nix, found ",
       sum(hits), "; check whether rix changed its uv shell hook.")
nix[hits] <- sub(rix_libs, fixed_libs, nix[hits], fixed = TRUE)
writeLines(nix, nix_file)

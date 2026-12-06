# Smoke test for the Nix shell: load the R stack and fit a real brms
# model through the Nix CmdStan. Run from the repository root:
#
#   nix-shell --run "Rscript nix/smoke.R"
cat("SMOKE-START\n")
# The shell hook keeps a local renv autoloader from swapping in the renv
# project library.
stopifnot(identical(Sys.getenv("RENV_ACTIVATE_PROJECT"), "FALSE"))
suppressPackageStartupMessages({
  library(brms)
  library(posterior)
  library(loo)
  library(circular)
  library(ggplot2)
  library(ragg)
  library(patchwork)
  library(arrow)
  library(sf)
  library(rmarkdown)
})
cat("CmdStan", as.character(cmdstanr::cmdstan_version()), "at",
    cmdstanr::cmdstan_path(), "\n")
print(vapply(
  c("brms", "cmdstanr", "posterior", "loo", "circular", "ggplot2"),
  function(p) as.character(packageVersion(p)), ""))
cat("R", as.character(getRversion()), "\n")

set.seed(1)
d <- data.frame(y = rnorm(60))
fit <- brm(y ~ 1, data = d, iter = 500, warmup = 250, chains = 2,
           backend = "cmdstanr", refresh = 0, seed = 1)
print(summary(fit))
cat("SMOKE-OK\n")

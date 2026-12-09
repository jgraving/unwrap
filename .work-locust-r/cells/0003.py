suppressPackageStartupMessages({
    library(brms)
    library(posterior)
    library(loo)
    library(circular)
    library(ggplot2)
    library(arrow)
})

# The repository's R helpers (custom brms family + circular statistics)
# live next to the notebook; make them reachable regardless of the
# kernel's working directory.
repo_root <- if (file.exists(file.path("..", "R", "unwrap_family.R"))) ".." else
    if (file.exists(file.path("R", "unwrap_family.R"))) "." else
    stop("Run this notebook from notebooks_r/ or from the repository root.")
source(file.path(repo_root, "R", "unwrap_family.R"))
source(file.path(repo_root, "R", "unwrap_functions.R"))
source(file.path(repo_root, "R", "unwrap_helpers.R"))
source(file.path(repo_root, "notebooks_r", "locust_density_order_plots.R"))
source(file.path(repo_root, "notebooks_r", "locust_density_order_posthoc.R"))

# The figure code writes to the repository-relative figures directory.
FIG_DIR <- file.path(repo_root, "figures", "locust_density_order")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_minimal(base_size = 12))

SEED <- 123
set.seed(SEED)
quick_run <- Sys.getenv("UNWRAP_R_QUICK") == "1"
CHAINS <- 4L
# Hierarchical models need longer adaptation and more retained draws than
# the introductory GLM. Quick mode keeps the full data and model and shortens
# the Monte Carlo plotting/bootstrapping budgets and the screening fits below.
# The final fit keeps its full sampling budget even in quick mode: its
# R-hat/ESS gate needs the ESS the full budget provides (the same convention
# as the mixture notebook).
# Budget decision (2026-12-05): on the corrected rediscretization the gate
# table flagged b_kappa_Intercept (ESS bulk 291.7) and b_kappa_t_density
# (332.1) with R-hat 1.002 - plenty of draws in wall-clock terms, too
# autocorrelated for the ESS gate. Retained draws per chain go 1000 -> 7000
# (ITER 3000 -> 9000, warmup unchanged).
ITER <- 9000L
WARMUP <- 2000L
ADAPT_DELTA <- 0.97
# The tighter adapt_delta protects the grouped concentration geometry;
# these are execution budgets, not a claim of verified convergence.

c(R = as.character(getRversion()),
  brms = as.character(packageVersion("brms")),
  cmdstanr = as.character(packageVersion("cmdstanr")),
  posterior = as.character(packageVersion("posterior")),
  loo = as.character(packageVersion("loo")),
  circular = as.character(packageVersion("circular")),
  ggplot2 = as.character(packageVersion("ggplot2")),
  ragg = as.character(packageVersion("ragg")),
  arrow = as.character(packageVersion("arrow")))

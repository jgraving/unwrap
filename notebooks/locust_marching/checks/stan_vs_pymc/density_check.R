suppressPackageStartupMessages({library(cmdstanr); library(brms)}); for (f in c(list.files("R", "[.]R$", full.names = TRUE),"notebooks_r/locust_marching/posthoc.R","notebooks_r/locust_marching/direction_agreement.R")) source(f)
x <- c(1e-8, .5, 10, 49, 51, 200, 1000); print(max(abs(log_i0_wide(x) - log_i0(x)))); print(log_i0_wide(1e9))
d <- direction_agreement_data(readRDS("../df.rds")); m <- cmdstan_model("notebooks_r/locust_marching/direction_agreement.stan", dir = "..")
go <- function(p, pr) { write_stan_json(direction_agreement_stan_data(d, pr), "../data.json"); write_stan_json(lapply(p[!names(p) %in% c("lp","prior")], unlist), "../p.json")
  system2(m$exe_file(), c("log_prob", "constrained_params=../p.json", "jacobian=0", "data", "file=../data.json", "output", "file=../lp.csv", "sig_figs=14"), stdout = FALSE)
  s <- read.csv("../lp.csv", comment.char = "#")[1, 1]; cat(sprintf("%s Stan %.6f PyMC %.6f diff %.1e\n", paste(pr$kappa_log, pr$kmu_log, p$prior), s, p$lp, s - p$lp)) }
for (p in jsonlite::fromJSON("../points.json", simplifyVector = FALSE)) go(p, direction_agreement_priors("softplus", "softplus"))
for (p in jsonlite::fromJSON("../points_log.json", simplifyVector = FALSE)) go(p, direction_agreement_priors("log", "log", p$prior))
str(direction_agreement_priors("log", "softplus"))

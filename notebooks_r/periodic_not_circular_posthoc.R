# Periodic (not circular) beta: post-fit computation.
#
# Sourced by notebooks_r/periodic_not_circular.ipynb (no standalone
# output). R twin of the Python notebook's local helpers: the circular
# and interval math, the von Mises draw wrapper and the convergence
# diagnostic gate (R-hat/ESS with stopifnot thresholds; the notebook
# prints the returned summary table itself).

wrap <- function(x) atan2(sin(x), cos(x))

circ_mean <- function(x) atan2(mean(sin(x)), mean(cos(x)))

resultant <- function(x) Mod(mean(exp(1i * x)))

softplus_stable <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))

log1p_exp <- softplus_stable

A1_safe <- function(k) {
  z <- besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)
  if (!is.null(dim(k))) dim(z) <- dim(k)
  z
}

vm_logpdf <- function(y, mu, kappa) {
  kappa * (cos(y - mu) - 1) - log(2 * pi) - log(besselI(kappa, 0, expon.scaled = TRUE))
}

hdi <- function(x, prob = 0.95) {
  x <- sort(as.numeric(x))
  stopifnot(length(x) > 1L, all(is.finite(x)))
  gap <- min(length(x) - 1L, floor(prob * length(x)))
  ii <- seq_len(length(x) - gap)
  j <- ii[which.min(x[ii + gap] - x[ii])]
  c(low = x[j], high = x[j + gap])
}

interval <- function(x, angular = FALSE, prob = 0.95) {
  m <- if (angular) circ_mean(x) else mean(x)
  z <- if (angular) m + wrap(x - m) else x
  c(mean = m, hdi(z, prob))
}

vmu <- function(m) circular::circular(
    m, units = "radians", template = "none", modulo = "2pi")

vm_ctrl <- list(units = "radians", template = "none", modulo = "2pi")

draw_vm <- function(mu, kappa) {
  wrap(as.numeric(circular::rvonmises(1, mu = vmu(mu), kappa = kappa,
                                     control.circular = vm_ctrl)))
}

draw_matrix <- function(fit, parameters) {
  as.data.frame(posterior::as_draws_df(posterior::subset_draws(
    posterior::as_draws_array(fit), variable = parameters)))
}

diagnose_fit <- function(fit, angular = character(), parameters = NULL) {
  # NUTS divergences from the sampler parameters (count_divergences).
  divergences <- count_divergences(fit)
  if (is.na(divergences)) {
    cat("Divergences: no sampler parameters in this fit object.\n")
  } else {
    cat("Divergences:", divergences, "\n")
    stopifnot(divergences == 0)
  }
  a <- posterior::as_draws_array(fit)
  if (is.null(parameters)) {
    parameters <- posterior::variables(a)
    parameters <- parameters[grepl("^(b_|sd_|r_|kmu_)", parameters)]
  }
  stopifnot(length(parameters) > 0L)
  summary_frame <- do.call(rbind, lapply(parameters, function(p) {
    x <- posterior::extract_variable_matrix(a, p)
    # Keep the iteration x chain shape: as.matrix() on the 3-D draws_array
    # slice would flatten the chains and hide between-chain disagreement.
    stopifnot(all(is.finite(x)))
    is_angle <- p %in% angular
    z <- if (is_angle) wrap(x - circ_mean(x)) else x
    data.frame(parameter = p,
      mean = if (is_angle) circ_mean(x) else mean(x),
      sd = if (is_angle) sqrt(-2 * log(min(1, resultant(x)))) else sd(as.numeric(x)),
      rhat = if (is_angle) circular_rhat(x) else posterior::rhat(x),
      ess_bulk = posterior::ess_bulk(z), row.names = NULL)
  }))
  stopifnot(all(is.finite(summary_frame$rhat)), all(summary_frame$rhat < 1.01),
    all(is.finite(summary_frame$ess_bulk)), all(summary_frame$ess_bulk > 400))
  summary_frame
}

# Black bear camera-trap occasions from Iannarilli, Gerber, Erb and Fieberg
# (2025), CC BY 4.0. The table is a byte-for-byte copy of the authors' file
# at FabiolaIannarilli/HMs_Activity commit 1757b82, kept in
# jgraving/unwrap-data (black_bears/) and checked against its MD5 digest.
# Twin of notebooks/periodic_not_circular_preprocess.py.
BEAR_SOURCE_COMMIT <- "1757b82812a108eaf52616db95dc6ac32fe81069"
BEAR_FILE <- "occasions_cbind_Ursus_americanus_seasons.csv"
BEAR_SOURCE_MD5 <- "640b6059f886cf394e68ecd5e90dc606"

bear_harmonics <- function(time) {
  data.frame(cos24 = cos(2 * pi * time / 24), sin24 = sin(2 * pi * time / 24),
             cos12 = cos(2 * pi * time / 12), sin12 = sin(2 * pi * time / 12))
}

load_black_bear_occasions <- function(md5 = BEAR_SOURCE_MD5) {
  # ensure_data() reads data_root from the session; the other examples set it
  # in their Setup, so fall back to the same default here.
  if (!exists("data_root", envir = globalenv()))
    assign("data_root", Sys.getenv("UNWRAP_DATA_ROOT",
                                   unset = file.path(repo_root, "unwrap-data")),
           envir = globalenv())
  file <- file.path(ensure_data("black_bears"), BEAR_FILE)
  digest <- unname(tools::md5sum(file))
  if (!is.null(md5) && !identical(digest, md5))
    stop("black bear table changed: MD5 ", digest, ", expected ", md5)
  d <- utils::read.csv(file, row.names = 1)
  labels <- c(S = "Spring", F = "Fall")
  stopifnot(all(d$Season %in% names(labels)))
  d$Site <- factor(d$Site)
  d$Season <- factor(unname(labels[d$Season]), levels = c("Spring", "Fall"))
  d$trials <- d$success + d$failure
  cbind(d, bear_harmonics(d$Time))
}

# Posterior detection probability per one-hour occasion for a typical site
# (random intercept zero: re_formula = NA), median and HDI per hour.
black_bear_activity <- function(fit, hours = seq(0, 24, by = 0.1), prob = 0.9) {
  grid <- expand.grid(Time = hours, Season = c("Spring", "Fall"))
  grid$Season <- factor(grid$Season, levels = c("Spring", "Fall"))
  grid <- cbind(grid, bear_harmonics(grid$Time))
  grid$trials <- 1
  p <- brms::posterior_epred(fit, newdata = grid, re_formula = NA)  # draws x rows
  bounds <- t(apply(p, 2, hdi, prob = prob))
  data.frame(grid[c("Season", "Time")], median = apply(p, 2, median),
             low = bounds[, "low"], high = bounds[, "high"])
}

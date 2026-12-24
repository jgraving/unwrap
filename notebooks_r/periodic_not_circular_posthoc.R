# Periodic predictors: post-fit computation.
#
# Sourced by notebooks_r/periodic_not_circular.ipynb (no standalone
# output). R twin of the Python notebook's local helpers: the black bear data
# and the fitted activity curves.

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
  bounds <- t(apply(p, 2, linear_hdi, prob = prob))
  data.frame(grid[c("Season", "Time")], median = apply(p, 2, median),
             low = bounds[, "low"], high = bounds[, "high"])
}

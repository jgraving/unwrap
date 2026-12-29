# Periodic predictors: the black bear data and the harmonics of the hour.
#
# Sourced by notebooks_r/bear_activity/bear_activity.ipynb. R version of
# notebooks/bear_activity/data.py.

# Black bear camera-trap occasions from Iannarilli, Gerber, Erb and Fieberg
# (2025), CC BY 4.0. The table is a byte-for-byte copy of the authors' file
# at FabiolaIannarilli/HMs_Activity commit 1757b82, kept in
# jgraving/unwrap-data (bear_activity/) and checked against its MD5 digest.
BEAR_SOURCE_COMMIT <- "1757b82812a108eaf52616db95dc6ac32fe81069"
BEAR_FILE <- "occasions_cbind_Ursus_americanus_seasons.csv"
BEAR_SOURCE_MD5 <- "640b6059f886cf394e68ecd5e90dc606"

bear_harmonics <- function(time) {
  data.frame(cos24 = cos(2 * pi * time / 24), sin24 = sin(2 * pi * time / 24),
             cos12 = cos(2 * pi * time / 12), sin12 = sin(2 * pi * time / 12))
}

# The predictors of all models on the page: the hour as a number between -1 (midnight)
# and 1 (the next midnight), its square, and bear_harmonics().
bear_hour_predictors <- function(time) {
  hour <- (time - 12) / 12
  cbind(data.frame(hour = hour, hour_squared = hour^2), bear_harmonics(time))
}

# The name of each season in the figures and tables. The models and the saved fits use
# the names of the original data (Fall).
SEASON_NAMES <- c(Spring = "Spring", Fall = "Autumn")

load_black_bear_occasions <- function(md5 = BEAR_SOURCE_MD5) {
  # ensure_data() reads data_root from the session; the other examples set it
  # in their Setup, so fall back to the same default here.
  if (!exists("data_root", envir = globalenv()))
    assign("data_root", Sys.getenv("UNWRAP_DATA_ROOT",
                                   unset = file.path(repo_root, "unwrap-data")),
           envir = globalenv())
  file <- file.path(ensure_data("bear_activity"), BEAR_FILE)
  digest <- unname(tools::md5sum(file))
  if (!is.null(md5) && !identical(digest, md5))
    stop("black bear table changed: MD5 ", digest, ", expected ", md5)
  d <- utils::read.csv(file, row.names = 1)
  labels <- c(S = "Spring", F = "Fall")
  stopifnot(all(d$Season %in% names(labels)))
  d$Site <- factor(d$Site)
  d$Season <- factor(unname(labels[d$Season]), levels = c("Spring", "Fall"))
  d$trials <- d$success + d$failure
  cbind(d, bear_hour_predictors(d$Time))
}

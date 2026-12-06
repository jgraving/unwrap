# Checks for the R fit cache's input-data hash (R/unwrap_helpers.R).
# Run from the repository root: Rscript tests/r/test_fit_cache.R
# Needs only base R and digest (no brms or CmdStan): the "fit" is a plain
# list, so the fixed-effects size check is skipped.
if (!requireNamespace("brms", quietly = TRUE)) {
  # The helpers build a brms stanvar at source time; a stand-in is enough
  # here because nothing below touches it.
  stanvar <- function(...) list(...)
} else {
  library(brms)
}
source("R/unwrap_helpers.R")

cache_dir <- tempfile("unwrap_fit_cache_test")
Sys.setenv(UNWRAP_R_FIT_CACHE = "1", UNWRAP_R_FIT_CACHE_DIR = cache_dir)
Sys.unsetenv("UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH")

check <- function(ok, what) {
  if (!isTRUE(ok)) stop("FAILED: ", what, call. = FALSE)
  cat("ok -", what, "\n")
}
quiet_msgs <- function(expr) {
  msgs <- character()
  value <- withCallingHandlers(expr, message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, msgs = paste(msgs, collapse = ""))
}

df <- data.frame(heading = c(0.1, -2, 3, 1.5),
                 treat = factor(c("a", "b", "a", "b")),
                 animal = c("x", "y", "y", NA),
                 n = 1:4)
h <- unwrap_data_hash(df)

# Hash: stable and sensitive to what the model sees.
check(identical(h, unwrap_data_hash(df)), "hash is deterministic")
df2 <- df; rownames(df2) <- c("p", "q", "r", "s")
check(identical(h, unwrap_data_hash(df2)), "row names do not count")
df3 <- df; df3$heading[3] <- 3.0000001
check(!identical(h, unwrap_data_hash(df3)), "a changed value counts")
check(!identical(h, unwrap_data_hash(df[1:3, ])), "a dropped row counts")
check(!identical(h, unwrap_data_hash(df[c(2, 1, 3, 4), ])), "row order counts")
df4 <- df; df4$n <- as.double(df4$n)
check(!identical(h, unwrap_data_hash(df4)), "column type counts")
df5 <- df; df5$treat <- factor(df5$treat, levels = c("b", "a"))
check(!identical(h, unwrap_data_hash(df5)), "factor coding counts")
check(identical(unwrap_data_hash(list(y = df$heading, g = c(0L, 1L))),
                unwrap_data_hash(list(y = df$heading, g = c(0L, 1L)))),
      "lists of vectors hash")

n_fits <- 0
fit_call <- function() { n_fits <<- n_fits + 1; list(draws = rnorm(3)) }

# Fresh cache: fit, then hit with the same data.
invisible(quiet_msgs(unwrap_brms_fit("m", 1, 10, 5, fit_call, data = df)))
r <- quiet_msgs(unwrap_brms_fit("m", 1, 10, 5, fit_call, data = df))
check(n_fits == 1 && grepl("reusing", r$msgs), "same data is a hit")

# Stale data (e.g. an older unwrap-data checkout) is a miss.
r <- quiet_msgs(unwrap_brms_fit("m", 1, 10, 5, fit_call, data = df[1:3, ]))
check(n_fits == 2 && grepl("input data changed", r$msgs),
      "changed data is a miss with a clear message")

# No data: works as before, with a warning.
r <- quiet_msgs(unwrap_brms_fit("nodata", 1, 10, 5, fit_call))
check(grepl("no input-data hash", r$msgs), "missing data= warns")

# Legacy snapshot (saved without a data hash) is refit by default.
legacy <- function(name) {
  unwrap_save_fit_cache(name, list(draws = 1), 1, 10, 5)
}
legacy("old")
r <- quiet_msgs(unwrap_load_fit_cache("old", 1, 10, 5, data = df))
check(is.null(r$value) && grepl("predates input-data hashing", r$msgs),
      "legacy snapshot is refit with a clear message")

# ... adopted once with the env var ...
Sys.setenv(UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH = "1")
r <- quiet_msgs(unwrap_load_fit_cache("old", 1, 10, 5, data = df))
check(!is.null(r$value) && grepl("adopting", r$msgs), "adopt env reuses it")
r <- quiet_msgs(unwrap_load_fit_cache("old", 1, 10, 5, data = df[1:2, ]))
check(is.null(r$value), "after adoption other data is still a miss")
# ... and the env var never overrides the other checks.
legacy("old2")
r <- quiet_msgs(unwrap_load_fit_cache("old2", 2, 10, 5, data = df))
check(is.null(r$value) &&
        is.null(attr(readRDS(file.path(cache_dir, "old2.rds")),
                     "unwrap_fit_cache_meta")$data_hash),
      "adopt does not bypass the seed check")
Sys.unsetenv("UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH")

# Explicit backfill.
legacy("old3")
check(identical(unwrap_stamp_fit_cache_data_hash("old3", df), h),
      "stamp returns the hash")
r <- quiet_msgs(unwrap_load_fit_cache("old3", 1, 10, 5, data = df))
check(!is.null(r$value), "stamped snapshot is a hit")
err <- tryCatch(unwrap_stamp_fit_cache_data_hash("old3", df[1:2, ]),
                error = function(e) conditionMessage(e))
check(is.character(err) && grepl("not overwriting", err),
      "stamp refuses to overwrite a different hash")

unlink(cache_dir, recursive = TRUE)
cat("all fit-cache data-hash checks passed\n")

# Checks for the R fit cache's input-data hash (R/fit_cache.R).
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
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)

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

# A brms fit holds its data, so rounding noise is still a hit, whatever the
# hash. The class alone is enough here; the fixed effects are not checked.
saved <- data.frame(heading = c(-3, 0.1, 2, 1.5, NA), clock = 1.7e9 + c(0, 20, 40, 60, 80),
                    treat = factor(c("a", "b", "a", "b", "b")), n = 1:5)
unwrap_save_fit_cache("rounding", structure(list(data = cbind(saved, Intercept = 1)),
                                            class = "brmsfit"), 1, 10, 5, data = saved)
file <- unwrap_fit_cache_path("rounding")
before <- tools::md5sum(file)
load_with <- function(column, values) {
  changed <- saved
  changed[[column]] <- values
  quiet_msgs(unwrap_load_fit_cache("rounding", 1, 10, 5, data = changed))
}
r <- load_with("heading", saved$heading + 1.2e-11)
check(!is.null(r$value) && grepl("only by rounding", r$msgs) && grepl("reusing", r$msgs),
      "rounding noise is a hit and is reported")
check(identical(before, tools::md5sum(file)), "and the saved fit is not rewritten")
for (step in 10^(-6:-12)) {
  # Two values on either side of a rounding boundary, 2e-13 apart.
  edge <- saved; edge$heading[2] <- (round(0.1 / step) + 0.5) * step - 1e-13
  unwrap_save_fit_cache("edge", structure(list(data = edge), class = "brmsfit"), 1, 10, 5, data = edge)
  edge$heading[2] <- edge$heading[2] + 2e-13
  check(!is.null(quiet_msgs(unwrap_load_fit_cache("edge", 1, 10, 5, data = edge))$value),
        paste("noise across a rounding boundary is a hit, digits", -log10(step)))
}
miss <- function(column, values, what) {
  r <- load_with(column, values)
  check(is.null(r$value) && grepl("input data changed", r$msgs), paste(what, "is a miss"))
}
miss("heading", replace(saved$heading, 2, 0.1 + 1e-7), "one heading changed by 1e-7")
miss("heading", replace(saved$heading, 5, 0), "a filled missing value")
miss("heading", replace(saved$heading, 2, NA), "a new missing value")
miss("heading", replace(saved$heading, 2, Inf), "an infinite value")
miss("clock", replace(saved$clock, 2, saved$clock[2] + 0.001), "a millisecond on a large time stamp")
miss("treat", factor(saved$treat, levels = c("b", "a")), "a new factor coding")
miss("treat", factor(c("b", "b", "a", "b", "b")), "a changed treatment")
miss("n", c(1L, 2L, 3L, 4L, 6L), "a changed integer")
miss("n", as.double(1:5), "a new column type")
miss("extra", 1, "a column the fit does not hold")
for (changed in list(saved[1:4, ], saved[c(2, 1, 3:5), ])) {
  r <- quiet_msgs(unwrap_load_fit_cache("rounding", 1, 10, 5, data = changed))
  check(is.null(r$value), "a dropped row or a new row order is a miss")
}
# A column the model doesn't use is in the hashed data but not in the fit.
extra <- cbind(saved, group = factor(c("p", "q", "p", "q", "q")), weight = c(0.1, 0.2, 0.3, 0.4, 0.5))
unwrap_save_fit_cache("unused", structure(list(data = saved), class = "brmsfit"), 1, 10, 5, data = extra)
load_extra <- function(d) quiet_msgs(unwrap_load_fit_cache("unused", 1, 10, 5, data = d))$value
noisy <- transform(extra, heading = heading + 1.2e-11)
check(!is.null(load_extra(noisy)), "rounding noise is a hit when a column is unused")
check(is.null(load_extra(transform(extra, heading = heading + 1e-7))), "but a real change is a miss")
check(is.null(load_extra(transform(noisy, group = rev(group)))), "and so is a changed unused column")
check(is.null(load_extra(noisy[names(noisy) != "group"])), "and a dropped unused column")
check(is.null(load_extra(cbind(noisy, new = 1:5))), "and a column added for a new model")
unwrap_save_fit_cache("plain", list(data = saved), 1, 10, 5, data = saved)
r <- quiet_msgs(unwrap_load_fit_cache("plain", 1, 10, 5, data = transform(saved, heading = heading + 1.2e-11)))
check(is.null(r$value), "a fit that is not from brms needs the same hash")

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

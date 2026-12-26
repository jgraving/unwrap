# A cache of brms fits, checked against the data they were fitted to.

# Development fit cache.
# When UNWRAP_R_FIT_CACHE=1, a notebook's brms fits are reused across
# local runs instead of resampled: before fitting, a cell asks
# unwrap_load_fit_cache() for a saved snapshot; when none is valid it
# fits as usual and stores the result with unwrap_save_fit_cache().
# A snapshot is only reused when name, seed, iter, and warmup all match
# (and the fixed-effects size still matches) and, when the caller passes
# data =, the stored hash of the model's input data equals the hash of
# the current data (unwrap_data_hash). The data check is what catches a
# stale or changed unwrap-data checkout: name, seed and settings alone
# cannot. Without data = a data change goes unnoticed, and a message
# says so.
# The hash is exact, and the same preprocessing can differ in the last
# digits between R versions or platforms. So when the hashes differ, a brms
# fit's own copy of its data is compared with the current data, and the fit
# is kept if they differ only by rounding (unwrap_data_rounding).
# Snapshots saved before data hashing have no stored data hash. With
# data = they count as stale and are refit, unless
# UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH=1 is set (reuse them once and stamp
# the current data hash) or unwrap_stamp_fit_cache_data_hash() is run on
# them first. Only adopt a snapshot you know was fit to the current data;
# one whose stored hash differs is never adopted.
# name is caller-provided, so it must identify the MODEL as well as its
# budget: a model change (priors/formula/family) under an unchanged name
# would silently reuse the old snapshot. Bump the name (e.g. a version
# suffix like "fit_v2") whenever the model changes.
# With UNWRAP_R_FIT_CACHE unset (the default,
# and how committed notebooks are validated) these helpers are silent
# no-ops and nothing is read from or written to disk.
#' Development fit cache
#'
#' With the environment variable `UNWRAP_R_FIT_CACHE=1`, brms fits are
#' saved to and reused from `UNWRAP_R_FIT_CACHE_DIR` (default
#' `~/.unwrap_fit_cache`) across sessions. A snapshot is reused only when
#' `name`, `seed`, `iter`, `warmup` and the number of fixed effects match
#' and, when `data` is given, the hash of the input data
#' ([unwrap_data_hash()]) is unchanged. Bump `name` whenever the model
#' changes. With the variable unset these functions do nothing.
#'
#' If the hash differs, `data` is compared with the data stored in the brms
#' fit, and the snapshot is still reused when the two differ only by
#' rounding: non-integer numbers may differ by up to 1e-9 of their column's
#' range, and everything else must be identical. That includes the columns
#' of `data` that the model does not use. Fits without stored data need the
#' same hash.
#'
#' `unwrap_brms_fit()` is the usual entry point: it loads a valid snapshot
#' or calls `fit_call()` and saves the result.
#' `unwrap_stamp_fit_cache_data_hash()` backfills the data hash of a
#' snapshot saved before data hashing.
#'
#' @param name Snapshot name; identifies the model and its settings.
#' @param fit A brms fit.
#' @param seed,iter,warmup Sampler settings the snapshot must match.
#' @param data The model's input data, hashed to detect changes.
#' @param fit_call A function with no arguments that runs the fit.
#' @return `unwrap_brms_fit()` and `unwrap_load_fit_cache()` return a fit
#'   (or `NULL` on a miss); `unwrap_fit_cache_path()` a file path or
#'   `NULL`; `unwrap_fit_cache_enabled()` a logical.
#' @export
unwrap_fit_cache_enabled <- function() {
  identical(Sys.getenv("UNWRAP_R_FIT_CACHE"), "1")
}

#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_fit_cache_path <- function(name) {
  if (!unwrap_fit_cache_enabled()) {
    return(NULL)
  }
  dir <- Sys.getenv("UNWRAP_R_FIT_CACHE_DIR")
  if (!nzchar(dir)) {
    # Stable across R sessions (tempdir() is per-session and would be
    # wiped on kernel exit, defeating the cache). Override with
    # UNWRAP_R_FIT_CACHE_DIR for a shared or scratch location.
    home <- Sys.getenv("HOME")
    dir <- if (nzchar(home)) file.path(home, ".unwrap_fit_cache")
    else file.path(tempdir(), "unwrap_fit_cache")
  }
  file.path(dir, paste0(name, ".rds"))
}

# sha256 of a model's input data (a data frame, or a list of vectors for
# a model built from several arrays). Column names, types, row order and
# values count; row names do not, because the models never see them. The
# encoding is canonical (not serialize()), so the hash does not depend on
# the R version.
#' SHA-256 hash of a model's input data
#'
#' Column names, types, row order and values count; row names do not. The
#' encoding is canonical, so the hash does not depend on the R version.
#'
#' @param data A data frame, or a list of vectors.
#' @return A hex string.
#' @examples
#' unwrap_data_hash(data.frame(y = c(0.1, 0.2)))
#' @export
unwrap_data_hash <- function(data) {
  chunks <- list()
  put <- function(kind, payload = raw(0)) {
    chunks[[length(chunks) + 1L]] <<- c(
      charToRaw(paste0(kind, ":", length(payload), ":")), payload)
  }
  int_raw <- function(x) writeBin(as.integer(x), raw(), size = 4L,
                                  endian = "little")
  feed <- function(x) {
    dims <- dim(x)
    if (!is.null(dims) && !is.data.frame(x)) {
      put("dim", int_raw(dims))
    }
    if (is.null(x)) {
      put("null")
    } else if (is.data.frame(x)) {
      put("frame", charToRaw(paste(dim(x), collapse = "x")))
      for (nm in names(x)) {
        put("col", charToRaw(enc2utf8(nm)))
        feed(x[[nm]])
      }
    } else if (is.factor(x)) {
      put("factor", charToRaw(as.character(is.ordered(x))))
      feed(levels(x))
      feed(as.integer(x))
    } else if (inherits(x, c("Date", "POSIXct", "difftime"))) {
      put("time", charToRaw(paste(class(x), collapse = ",")))
      feed(as.double(unclass(x)))
    } else if (is.list(x)) {
      put("list", int_raw(length(x)))
      feed(if (is.null(names(x))) NULL else names(x))
      for (el in x) feed(el)
    } else if (is.character(x)) {
      na <- is.na(x)
      s <- enc2utf8(ifelse(na, "", x))
      put("chr", c(int_raw(length(x)), int_raw(na),
                   int_raw(nchar(s, type = "bytes")),
                   charToRaw(paste(s, collapse = ""))))
    } else if (is.logical(x)) {
      put("lgl", int_raw(x))
    } else if (is.integer(x)) {
      put("int", int_raw(x))
    } else if (is.double(x)) {
      put("dbl", writeBin(x, raw(), size = 8L, endian = "little"))
    } else if (is.complex(x)) {
      put("cplx", writeBin(c(Re(x), Im(x)), raw(), size = 8L,
                           endian = "little"))
    } else {
      stop("unwrap_data_hash: unsupported input of class ",
           paste(class(x), collapse = "/"))
    }
  }
  feed(data)
  digest::digest(do.call(c, chunks), algo = "sha256", serialize = FALSE)
}

# Whether two versions of a model's data frame differ only by rounding, as
# the same preprocessing can between R versions or platforms. Compares the
# values themselves, because rounding them before hashing would still split
# two values on either side of a rounding boundary. saved is the data a fit
# holds and may have extra columns (brms adds its own). It lacks columns of
# current that the model's formula doesn't use, and those must not have
# changed at all: current with the saved values put back in the columns the
# fit does hold must give stored_hash, the hash recorded with the fit. So a
# column added for a new model is still a change. Doubles may differ by
# up to tol times the range of the saved column; types, factor levels, row
# order, missing values and everything else must be identical. An angle that
# rounding moves across the -pi/pi wrap counts as a change. Returns the
# largest difference in any column, or NULL if the data differ by more.
#' @noRd
unwrap_data_rounding <- function(saved, current, stored_hash, tol = 1e-9) {
  if (!is.data.frame(saved) || !is.data.frame(current) ||
        nrow(saved) != nrow(current)) {
    return(NULL)
  }
  shared <- intersect(names(current), names(saved))
  if (length(shared) < length(names(current))) {
    original <- current
    for (nm in shared) original[[nm]] <- saved[[nm]]
    if (!identical(unwrap_data_hash(original), stored_hash)) return(NULL)
  }
  largest <- 0
  for (nm in shared) {
    a <- saved[[nm]]
    b <- current[[nm]]
    if (is.double(a) && is.double(b) && identical(class(a), class(b)) &&
          identical(dim(a), dim(b)) && length(a) == length(b)) {
      a <- as.double(unclass(a))
      b <- as.double(unclass(b))
      finite <- is.finite(a)
      if (!identical(finite, is.finite(b)) || !identical(a[!finite], b[!finite])) {
        return(NULL)
      }
      if (!any(finite)) next
      difference <- max(abs(a[finite] - b[finite]))
      if (difference > tol * diff(range(a[finite]))) return(NULL)
      largest <- max(largest, difference)
    } else if (!identical(unwrap_data_hash(list(a)), unwrap_data_hash(list(b)))) {
      return(NULL)
    }
  }
  largest
}

#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_load_fit_cache <- function(name, seed, iter, warmup, data = NULL) {
  path <- unwrap_fit_cache_path(name)
  if (is.null(path)) {
    return(NULL)
  }
  if (is.null(data)) {
    message("Unwrap fit cache: '", name, "' has no input-data hash ",
            "(pass data =), so a change in its data will not be detected.")
  }
  if (!file.exists(path)) {
    return(NULL)
  }
  entry <- tryCatch(readRDS(path), error = function(e) NULL)
  meta <- if (is.list(entry)) attr(entry, "unwrap_fit_cache_meta") else NULL
  ok <- is.list(meta) &&
    identical(as.character(meta$name), name) &&
    identical(as.numeric(meta$seed), as.numeric(seed)) &&
    identical(as.numeric(meta$iter), as.numeric(iter)) &&
    identical(as.numeric(meta$warmup), as.numeric(warmup))
  if (ok && !is.na(meta$n_fixed)) {
    # `==` (not identical): length() is integer, the stored count numeric.
    ok <- tryCatch(
      length(brms::fixef(entry)) == as.numeric(meta$n_fixed),
      error = function(e) FALSE)
  }
  if (!ok) {
    message("Unwrap fit cache: '", name, "' is stale; refitting.")
    return(NULL)
  }
  # Last, so a snapshot is only adopted once everything else has passed.
  if (!is.null(data)) {
    current <- unwrap_data_hash(data)
    stored <- meta$data_hash
    if (is.null(stored)) {
      if (!identical(Sys.getenv("UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH"), "1")) {
        message("Unwrap fit cache: '", name, "' predates input-data ",
                "hashing, so it can't be checked against the current data; ",
                "refitting. If you know it was fit to this data, keep it ",
                "with unwrap_stamp_fit_cache_data_hash(\"", name,
                "\", data) or UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH=1.")
        return(NULL)
      }
      meta$data_hash <- current
      attr(entry, "unwrap_fit_cache_meta") <- meta
      unwrap_write_fit_cache(path, entry)
      message("Unwrap fit cache: adopting '", name, "', which had no ",
              "input-data hash, and stamping the current data hash ",
              substr(current, 1, 12),
              " (UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH=1).")
    } else if (!identical(stored, current)) {
      rounding <- if (inherits(entry, "brmsfit")) unwrap_data_rounding(entry$data, data, stored)
      if (is.null(rounding)) {
        message("Unwrap fit cache: '", name, "' input data changed since it ",
                "was fit (stored data hash ", substr(stored, 1, 12),
                ", current ", substr(current, 1, 12), "); refitting.")
        return(NULL)
      }
      message("Unwrap fit cache: '", name, "' input data differ from the ",
              "data it was fit to only by rounding (at most ",
              signif(rounding, 2), ").")
    }
  }
  message("Unwrap fit cache: reusing '", name, "' (seed ", meta$seed,
          ", iter ", meta$iter, ", warmup ", meta$warmup, ").")
  entry
}

#' @noRd
unwrap_write_fit_cache <- function(path, fit) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  saveRDS(fit, tmp)
  file.rename(tmp, path)
}

#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_save_fit_cache <- function(name, fit, seed, iter, warmup,
                                  data = NULL) {
  path <- unwrap_fit_cache_path(name)
  if (is.null(path)) {
    return(invisible(NULL))
  }
  n_fixed <- tryCatch(length(brms::fixef(fit)), error = function(e) NA_real_)
  meta <- list(name = name, seed = seed, iter = iter, warmup = warmup,
               n_fixed = n_fixed,
               saved_utc = format(Sys.time(), usetz = TRUE))
  if (!is.null(data)) {
    meta$data_hash <- unwrap_data_hash(data)
  }
  if (is.list(fit)) {
    attr(fit, "unwrap_fit_cache_meta") <- meta
  }
  unwrap_write_fit_cache(path, fit)
  invisible(NULL)
}

# Backfill the input-data hash of a snapshot saved before data hashing:
# run it once with the data the snapshot was fit to, and later
# unwrap_load_fit_cache(..., data = data) calls reuse it instead of
# refitting. Refuses to overwrite a different hash that is already
# stored, since that means the data really did change. Returns the hash.
#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_stamp_fit_cache_data_hash <- function(name, data) {
  path <- unwrap_fit_cache_path(name)
  if (is.null(path)) {
    stop("The fit cache is disabled; set UNWRAP_R_FIT_CACHE=1.")
  }
  if (!file.exists(path)) {
    stop("No saved fit snapshot for '", name, "' at ", path, ".")
  }
  entry <- readRDS(path)
  meta <- attr(entry, "unwrap_fit_cache_meta")
  if (!is.list(meta)) {
    stop("'", name, "' has no fit-cache metadata.")
  }
  current <- unwrap_data_hash(data)
  if (!is.null(meta$data_hash) && !identical(meta$data_hash, current)) {
    stop("'", name, "' already records data hash ",
         substr(meta$data_hash, 1, 12), ", which differs from this data (",
         substr(current, 1, 12), "); not overwriting.")
  }
  meta$data_hash <- current
  attr(entry, "unwrap_fit_cache_meta") <- meta
  unwrap_write_fit_cache(path, entry)
  invisible(current)
}

# Standard load-or-fit-for this example: reuse a valid cached snapshot
# when the fit cache is enabled; otherwise run the (quoted) brm() call
# and store its result. fit_call is only evaluated on a cache miss.
# data is the model's input data, hashed so a data change is a miss.
#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_brms_fit <- function(name, seed, iter, warmup, fit_call,
                            data = NULL) {
  fit <- unwrap_load_fit_cache(name, seed, iter, warmup, data = data)
  if (is.null(fit)) {
    fit <- fit_call()
    unwrap_save_fit_cache(name, fit, seed, iter, warmup, data = data)
  }
  fit
}

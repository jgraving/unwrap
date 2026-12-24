# Where the study data are.

# The notebook defines data_root in its Setup before this is first called
# (each example keeps its own UNWRAP_DATA_ROOT override there).
#' Fetch one study's data from jgraving/unwrap-data
#'
#' Sparse-clones `https://github.com/jgraving/unwrap-data` into `data_root`
#' (on first use) and checks out `subdir`. Needs `git`. Notebook plumbing:
#' `data_root` must be defined in the calling session.
#'
#' @param subdir Study subdirectory of the data repository.
#' @return The path of the study data.
#' @export
ensure_data <- function(subdir) {
  target <- file.path(data_root, subdir)
  if (!dir.exists(target)) {
    if (!dir.exists(data_root)) {
      status <- system2("git", c("clone", "--depth", "1",
        "--filter=blob:none", "--sparse",
        "https://github.com/jgraving/unwrap-data.git", shQuote(data_root)))
      if (status != 0L) stop("Could not fetch the published study data.")
    }
    # Sparse checkout downloads only this study; later notebooks may add
    # their own subdirectory to the same checkout without replacing it.
    status <- system2("git", c("-C", shQuote(data_root),
                              "sparse-checkout", "add", subdir))
    if (status != 0L) stop("Could not materialize the study subdirectory.")
  }
  stopifnot(dir.exists(target))
  target
}

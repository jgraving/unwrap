# The data of the example studies.

# The notebook defines data_root in its Setup before this is first called
# (each example keeps its own UNWRAP_DATA_ROOT override there).
#' Download the data of an example study
#'
#' Downloads one folder of <https://github.com/jgraving/unwrap-data> with git, if it is
#' not there yet. The example notebooks use it. The variable `data_root` has to exist in
#' the calling session, with the folder in which to keep the data.
#'
#' @param subdir Name of the folder of the study.
#' @return The path of the data.
#' @seealso [Datasets](https://circularstats.org/unwrap/datasets/) lists the studies and
#'   how to cite their data.
#' @examples
#' \dontrun{
#' data_root <- "~/unwrap-data"
#' ensure_data("beetle_security_light")
#' }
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

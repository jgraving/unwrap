# The data of the example studies.

# Folder of each example in unwrap-data, and its name before the folders were renamed.
FORMER_DATA_FOLDERS <- c(
  beetle_light_pollution = "beetle_security_light",
  zebra_group_escape = "zebra_bearings",
  bat_homing = "goldshtein_bats",
  locust_decision = "directional",
  locust_marching = "density_order",
  periwinkle_rotation = "periwinkles",
  bear_activity = "black_bears"
)

# The notebook defines data_root in its Setup before this is first called
# (each example keeps its own UNWRAP_DATA_ROOT override there).
#' Download the data of an example study
#'
#' Downloads one folder of <https://github.com/jgraving/unwrap-data> with git, if it is
#' not there yet. The example notebooks use it. The variable `data_root` has to exist in
#' the calling session, with the folder in which to keep the data.
#'
#' @param subdir Name of the folder of the study, which is the name of its example. The
#'   names from before the folders were renamed work too, for either version of the data.
#' @return The path of the data.
#' @seealso [Datasets](https://circularstats.org/unwrap/datasets/) lists the studies and
#'   how to cite their data.
#' @examples
#' \dontrun{
#' data_root <- "~/unwrap-data"
#' ensure_data("beetle_light_pollution")
#' }
#' @export
ensure_data <- function(subdir) {
  # The current name of the folder first, then the former one.
  current <- names(FORMER_DATA_FOLDERS)[match(subdir, FORMER_DATA_FOLDERS)]
  if (is.na(current)) current <- subdir
  folders <- unique(c(current, unname(FORMER_DATA_FOLDERS[current])))
  folders <- folders[!is.na(folders)]
  existing <- function() {
    found <- file.path(data_root, folders)
    found[dir.exists(found)]
  }
  if (length(existing()) == 0L) {
    if (!dir.exists(data_root)) {
      status <- system2("git", c("clone", "--depth", "1",
        "--filter=blob:none", "--sparse",
        "https://github.com/jgraving/unwrap-data.git", shQuote(data_root)))
      if (status != 0L) stop("Could not fetch the published study data.")
    }
    # Sparse checkout downloads only this study; later notebooks may add
    # their own subdirectory to the same checkout without replacing it.
    published <- system2("git", c("-C", shQuote(data_root), "ls-tree", "-d",
                                  "--name-only", "HEAD"), stdout = TRUE)
    folder <- folders[folders %in% published]
    if (length(folder) == 0L)
      stop("No folder ", paste(folders, collapse = " or "), " in ", data_root)
    status <- system2("git", c("-C", shQuote(data_root),
                              "sparse-checkout", "add", folder[1L]))
    if (status != 0L) stop("Could not materialize the study subdirectory.")
  }
  target <- existing()
  stopifnot(length(target) > 0L)
  target[1L]
}

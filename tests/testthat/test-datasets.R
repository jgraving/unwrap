# A local repository in place of a sparse clone of unwrap-data, with one folder.
sparse_copy <- function(folder) {
  root <- tempfile("unwrap-data-")
  dir.create(file.path(root, folder), recursive = TRUE)
  writeLines("x", file.path(root, folder, "a.csv"))
  git <- function(...) system2("git", c("-C", shQuote(root), ...), stdout = TRUE, stderr = TRUE)
  git("init", "-q")
  git("add", ".")
  git("-c", "user.name=a", "-c", "user.email=a@b.c", "commit", "-q", "-m", "data")
  git("sparse-checkout", "set", "--cone")
  root
}

test_that("ensure_data finds a folder by its current and its former name", {
  skip_if(Sys.which("git") == "")
  old <- if (exists("data_root", globalenv())) get("data_root", globalenv())
  on.exit(if (is.null(old)) rm("data_root", envir = globalenv()) else
    assign("data_root", old, envir = globalenv()))
  for (folder in c("bat_homing", "goldshtein_bats")) {
    for (asked in c("bat_homing", "goldshtein_bats")) {
      root <- sparse_copy(folder)
      expect_false(dir.exists(file.path(root, folder)))
      assign("data_root", root, envir = globalenv())
      expect_equal(ensure_data(asked), file.path(root, folder))
      expect_true(file.exists(file.path(root, folder, "a.csv")))
      # and again without git, now that the folder exists
      expect_equal(ensure_data(asked), file.path(root, folder))
    }
  }
  expect_error(suppressWarnings(ensure_data("no_such_study")), "No folder no_such_study")
})

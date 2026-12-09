data_dir <- ensure_data("density_order")
files <- sort(list.files(data_dir, pattern = "^XY_part_.*[.]parquet$", full.names = TRUE))
stopifnot(length(files) > 0L)
parts <- lapply(files, function(f) {
  tryCatch(as.data.frame(arrow::read_parquet(f,
    col_select = c("X", "Y", "fname", "order", "density"))),
    error = function(e) {
      # Python's loader skips corrupted/partial Parquet parts too.
      cat("Skipped unreadable part:", basename(f), conditionMessage(e), "\n")
      NULL
    })
})
parts <- Filter(Negate(is.null), parts)
stopifnot(length(parts) > 0L)
raw <- do.call(rbind, parts)
rm(parts)
invisible(gc())
raw$fname <- as.character(raw$fname)
cat("Raw animals:", length(unique(raw$fname)), "\n")
sort(unique(raw$density))
sort(unique(raw$order))

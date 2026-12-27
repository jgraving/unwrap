# Run chosen code cells of an R notebook in a plain R process, in the order
# given, so that a fit uses the notebook's own data and model definitions
# without the figures in between.
#
#   Rscript tools/run_notebook_cells.R notebooks_r/<study>/<study>.ipynb \
#     <cell id> [<cell id> | --eval=<R expression>] ...
#
# Run from the repository root. Needs the jsonlite package.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L, file.exists(args[1]))
notebook <- jsonlite::fromJSON(args[1], simplifyVector = FALSE)
cell_ids <- vapply(notebook$cells, function(cell) if (is.null(cell$id)) "" else cell$id, character(1))
code <- vapply(args[-1], function(arg) {
  if (startsWith(arg, "--eval=")) return(sub("^--eval=", "", arg))
  i <- which(cell_ids == arg)
  if (length(i) != 1L || notebook$cells[[i]]$cell_type != "code")
    stop("no single code cell '", arg, "' in ", args[1])
  paste(unlist(notebook$cells[[i]]$source), collapse = "")
}, character(1))
rm(notebook, cell_ids)
for (step in names(code)) {
  cat("== ", step, "\n", sep = "")
  source(exprs = parse(text = code[[step]], keep.source = FALSE), print.eval = TRUE)
}

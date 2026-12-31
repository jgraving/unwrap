# Classical circular tests: the simulated headings. R version of
# notebooks/classical_tests/data.py, which simulated them. Python, R and MATLAB
# read the same file, notebooks/classical_tests/headings.csv, so that their
# results can be compared. Sourced by classical_tests.ipynb.

# The values that generated the headings. Directions and rotations in degrees.
TRUTH <- list(
  one_group = list(direction = 60, kappa = 1.5),
  expected_direction = list(direction = 35, kappa = 2),
  two_directions = list(direction = 180, rotation = 40, kappa = 2.5),
  two_concentrations = list(direction = 90, kappa = c(0.8, 4)),
  before_after = list(rotation = 45, kappa = 3),
  repeated_headings = list(direction = -60, kappa_mu = 3, kappa = 4, sd_kappa = 0.5),
  continuous_predictor = list(direction = 100, slope = 60, kappa = 3),
  second_direction = list(rotation = 30, kappa = 3),
  opposite_directions = list(direction = c(40, -140), kappa = 6, weight = 0.55))

# The headings of one example, without the columns that it does not use.
load_example <- function(example, path = file.path(repo_root, "notebooks", "classical_tests",
                                                   "headings.csv")) {
  table <- read.csv(path)
  rows <- table[table$example == example, names(table) != "example"]
  if (!nrow(rows)) stop("There is no example ", example)
  rows <- rows[, vapply(rows, function(column) !all(is.na(column)), logical(1)), drop = FALSE]
  rownames(rows) <- NULL
  rows
}

# The rotation of each individual between two headings, in radians: the heading in
# group 1 minus the heading in group 0.
individual_rotations <- function(rows) {
  before <- rows[rows$group == 0, ]
  after <- rows[rows$group == 1, ]
  data.frame(individual = before$individual,
             rotation = wrap_pi(after$heading[match(before$individual, after$individual)] -
                              before$heading))
}

# Periwinkle rotation: the table and its two reference frames. R version of
# notebooks/periwinkle_rotation/data.py. Sourced by periwinkle_rotation.ipynb
# after the package (R/).

PERIWINKLE_FRAMES <- c(original = "direction_unshifted", rotated = "direction_shifted")
PERIWINKLE_ROTATION <- pi / 2

# The periwinkle table from `data_file` (checked against its SHA-256), with
# distances in cm, log1p(distance) and the headings in both frames: as recorded and rotated
# by PERIWINKLE_ROTATION, wrapped to [-pi, pi).
periwinkle_table <- function(data_file) {
  stopifnot(digest::digest(file = data_file, algo = "sha256") ==
            "50da9791b7a66fbcc9ea4dd828dc7a3a66d5e067faf10f3bfd143af6c590923a")
  data <- read.csv(data_file)
  data$log_distance <- log1p(data$distance)
  data$direction_unshifted <- wrap_pi(data$direction)
  data$direction_shifted <- wrap_pi(data$direction + PERIWINKLE_ROTATION)
  data
}

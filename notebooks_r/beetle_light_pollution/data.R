# Beetle light pollution: the modelling table, the condition labels and
# colours, and the floodlight sector.
#
# Sourced by notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb.
# R twin of notebooks/beetle_light_pollution/data.py.

# The two lighting conditions and their colours (the Python notebook's
# ON/OFF pair, shared by every condition-coloured figure of the study).
condition_labels <- c("light OFF", "light ON")
condition_colors <- c("light OFF" = "#9e9e9e", "light ON" = "#f4a300")

# The modelling table from the security-light trials in `data_dir`: one row
# per exit with the light (0 off, 1 on), the beetle, the trial, the heading
# in radians wrapped to (-pi, pi] and the condition label. Rows with a
# missing heading are dropped.
beetle_model_table <- function(data_dir) {
  raw <- read.delim(file.path(data_dir, "SecurityLightBergsig.txt"),
                    stringsAsFactors = FALSE, check.names = FALSE)
  heading <- suppressWarnings(as.numeric(raw$Heading))
  data <- data.frame(Light = as.integer(grepl("ON", raw$Experiment, fixed = TRUE)),
    Individual = raw$Beetle, Trial = raw$Trial,
    # The saved fits store a heading of 180 degrees as +pi, and wrap_pi() gives -pi.
    HeadingRadians = atan2(sin(heading * pi / 180), cos(heading * pi / 180)))
  data <- data[complete.cases(data), ]
  data$Individual <- factor(data$Individual)
  data$condition <- factor(data$Light, levels = 0:1, labels = condition_labels)
  stopifnot(all(is.finite(data$HeadingRadians)), all(abs(data$HeadingRadians) <= pi))
  data
}

# The floodlight sector shared with the Python notebook and the paper figure
# (notebooks/beetle_light_pollution/study.json), in radians: its centre and
# half-width. The nominal south-southwest bearing (202.5 degrees) is an
# approximation from Foster et al. (2021), not a surveyed azimuth or the
# beetles' 210-degree mean.
beetle_floodlight_sector <- function(repo_root) {
  study <- jsonlite::fromJSON(file.path(repo_root, "notebooks", "beetle_light_pollution",
                                        "study.json"))
  list(center = study$sector_center_degrees * pi / 180,
       halfwidth = study$sector_halfwidth_degrees * pi / 180)
}

# The observed bearings of each lighting condition, one row each: the number
# of bearings and beetles, the mean resultant length within individuals (lowest,
# median and highest beetle) and between the beetles' mean directions, and the
# mean direction of the beetles in degrees.
beetle_observed_table <- function(data) {
  do.call(rbind, lapply(split(data, data$condition), function(d) {
    bearings <- split(d$HeadingRadians, d$Individual)
    within <- vapply(bearings, resultant_length, numeric(1))
    means <- vapply(bearings, circular_mean, numeric(1))
    data.frame(condition = tolower(d$condition[1]), bearings = nrow(d),
               beetles = length(bearings), "within individuals: lowest" = min(within),
               "within individuals: median" = median(within),
               "within individuals: highest" = max(within),
               "between individuals" = resultant_length(means),
               "mean direction (\u00b0)" = (circular_mean(means) * 180 / pi) %% 360,
               check.names = FALSE, row.names = NULL)
  })) |> `rownames<-`(NULL)
}

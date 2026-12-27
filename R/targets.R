# Direction and distance from a position to a point, or to an area with an edge such as a
# lake or a coast.

unit_vectors <- function(dx, dy) {
  length <- sqrt(dx^2 + dy^2)
  length[!is.finite(length) | length <= 0] <- NA_real_
  list(dx = dx / length, dy = dy / length)
}

check_positions <- function(x, y) {
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y)) {
    stop("x and y must be equally long numeric vectors")
  }
}

need_sf <- function() {
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("directions to an area need the package sf", call. = FALSE)
  }
}

direction_columns <- function(vectors) {
  data.frame(dx = vectors$dx, dy = vectors$dy,
             direction = atan2(vectors$dy, vectors$dx),
             bearing = atan2(vectors$dx, vectors$dy))
}

#' Direction and distance from each position to a point
#'
#' @param x,y Positions, in planar coordinates. Project latitude and longitude first, for example
#'   to UTM with `sf::st_transform()`.
#' @param target The x and y coordinate of the point, or a list of two vectors with one point per
#'   position.
#' @return A data frame with one row per position:
#'
#'   - `dx`, `dy`: the unit vector to the point;
#'   - `direction`: its angle in radians, counterclockwise from the x axis;
#'   - `bearing`: its angle in radians, clockwise from the y axis (north);
#'   - `distance`: the distance to the point.
#'
#'   The direction is missing at the point itself.
#' @seealso [direction_to_area()],
#'   [Heading toward a goal](https://circularstats.org/unwrap/heading-toward-a-goal/)
#' @examples
#' direction_to_point(x = c(0, 0), y = c(0, 5), target = c(3, 4))
#' @export
direction_to_point <- function(x, y, target) {
  check_positions(x, y)
  dx <- target[[1L]] - x
  dy <- target[[2L]] - y
  out <- direction_columns(unit_vectors(dx, dy))
  out$distance <- sqrt(dx^2 + dy^2)
  out
}

#' Define the direction to an area, for positions around it
#'
#' An area with an edge, such as a lake or a coast, has no single direction. This function offers
#' four definitions of it. [direction_to_area()] evaluates the result at any position.
#'
#' @param area The area, as an `sf` or `sfc` polygon in the coordinates of the positions.
#' @param x,y Positions that the grid has to cover, in planar coordinates. Compute the field once
#'   from all positions, and use it for every table and map.
#' @param method What the direction to the area is: `"harmonic"`, `"smoothed_distance"`,
#'   `"average"` or `"nearest"`. See Details.
#' @param resolution Spacing of the grid, in the unit of the coordinates. Every method but
#'   `"nearest"` needs it. Choose it well below the size of the details of the edge that matter.
#' @param margin Distance between the outermost position and the edge of the grid. The default is
#'   a tenth of the longer side. The harmonic direction depends on it near the edge of the grid.
#' @param smoothing Standard deviation of the Gaussian of `"smoothed_distance"`, in the unit of
#'   the coordinates. The default is three grid cells.
#' @param round_to Move the edges of the grid outward to whole multiples of this. The grid then
#'   stays the same if the outermost positions change a little.
#' @return A list for [direction_to_area()] with the `method`, the `area` and, for the methods
#'   with a grid, its columns `x`, its rows `y` and the matrices `values`, `dx` and `dy`, rows by
#'   columns.
#' @details
#' - `"harmonic"`: downhill in a potential that is 0 in the area and 1 at the edge of the grid,
#'   the solution of Laplace's equation between them. The direction changes smoothly, depends on
#'   the whole edge of the area and meets it at a right angle. It needs the package `Matrix`.
#' - `"smoothed_distance"`: downhill in the distance to the area, smoothed with a Gaussian. It is
#'   close to the direction to the nearest point, without the jumps where the nearest point
#'   switches from one part of the edge to another.
#' - `"average"`: the circular mean of the directions to all of the area. Far away it is the
#'   direction to the middle.
#' - `"nearest"`: the direction to the nearest point of the area.
#'
#' All methods need the package `sf`.
#' @seealso [direction_to_area()], [direction_to_point()]
#' @examplesIf requireNamespace("sf", quietly = TRUE)
#' lake <- sf::st_sfc(sf::st_polygon(list(cbind(c(0, 4, 4, 0, 0), c(0, 0, 2, 2, 0)))))
#' field <- direction_field(lake, x = c(2, 7), y = c(-5, 6), method = "average",
#'                          resolution = 0.1)
#' direction_to_area(x = c(2, 7), y = c(-5, 6), field)
#' @export
direction_field <- function(area, x, y,
                            method = c("harmonic", "smoothed_distance", "average", "nearest"),
                            resolution = NULL, margin = NULL, smoothing = NULL,
                            round_to = NULL) {
  method <- match.arg(method)
  need_sf()
  if (isTRUE(sf::st_is_longlat(area))) {
    stop("area must be projected, for example with sf::st_transform()")
  }
  area <- sf::st_union(sf::st_set_crs(sf::st_geometry(area), NA))
  if (!length(area) || all(sf::st_is_empty(area)) || sum(sf::st_area(area)) == 0) {
    stop("area must be a polygon with an area")
  }
  if (method == "nearest") return(list(method = method, area = area))
  if (!is.numeric(resolution) || length(resolution) != 1L || !isTRUE(resolution > 0)) {
    stop("method '", method, "' needs a positive resolution")
  }
  box <- as.numeric(sf::st_bbox(area))
  if (method == "average") {
    # Whole multiples of the spacing, so the points do not depend on the positions.
    grid <- lapply(1:2, function(i) {
      (floor(box[i] / resolution):ceiling(box[i + 2L] / resolution)) * resolution
    })
    inside <- which(points_inside(area, grid[[1L]], grid[[2L]]), arr.ind = TRUE)
    if (!nrow(inside)) stop("no grid point lies in the area: lower the resolution")
    return(list(method = method, area = area, resolution = resolution,
                x = grid[[1L]][inside[, 2L]], y = grid[[2L]][inside[, 1L]]))
  }

  check_positions(x, y)
  if (!any(is.finite(x) & is.finite(y))) stop("x and y have no position")
  low <- c(min(x, box[1L], na.rm = TRUE), min(y, box[2L], na.rm = TRUE))
  high <- c(max(x, box[3L], na.rm = TRUE), max(y, box[4L], na.rm = TRUE))
  if (is.null(margin)) margin <- 0.1 * max(high - low)
  low <- low - margin
  high <- high + margin
  if (!is.null(round_to)) {
    low <- floor(low / round_to) * round_to
    high <- ceiling(high / round_to) * round_to
  }
  grid <- lapply(1:2, function(i) {
    low[i] + (0:ceiling((high[i] - low[i]) / resolution)) * resolution
  })
  inside <- points_inside(area, grid[[1L]], grid[[2L]])
  if (!any(inside)) stop("no grid point lies in the area: lower the resolution")
  values <- if (method == "harmonic") {
    harmonic_values(inside)
  } else {
    cells <- if (is.null(smoothing)) 3 else smoothing / resolution
    distance <- distance_to_cells(inside) * resolution
    smooth_gaussian(smooth_gaussian(distance, cells, TRUE), cells, FALSE)
  }
  down <- unit_vectors(-grid_slope(values, resolution, FALSE),
                       -grid_slope(values, resolution, TRUE))
  list(method = method, area = area, resolution = resolution,
       x = grid[[1L]], y = grid[[2L]], values = values, dx = down$dx, dy = down$dy)
}

#' Direction and distance from each position to an area
#'
#' @param x,y Positions, in the coordinates of the area.
#' @param target The definition of the direction, from [direction_field()].
#' @param distance Also measure the distances.
#' @return A data frame with one row per position:
#'
#'   - `dx`, `dy`: the unit vector to the area;
#'   - `direction`: its angle in radians, counterclockwise from the x axis;
#'   - `bearing`: its angle in radians, clockwise from the y axis (north);
#'   - `distance`: the shortest distance to the edge of the area;
#'   - `distance_along`: the distance to the area along the direction. It is 0 in the area and
#'     missing if the straight line misses it.
#'
#'   The direction is missing outside the grid of the field. Inside the area, only `"average"` has
#'   a direction everywhere, and the methods with a grid only next to the edge.
#' @seealso [direction_field()]
#' @examplesIf requireNamespace("sf", quietly = TRUE)
#' lake <- sf::st_sfc(sf::st_polygon(list(cbind(c(0, 4, 4, 0, 0), c(0, 0, 2, 2, 0)))))
#' target <- direction_field(lake, x = c(2, 7), y = c(-5, 6), method = "nearest")
#' direction_to_area(x = c(2, 7), y = c(-5, 6), target)
#' @export
direction_to_area <- function(x, y, target, distance = TRUE) {
  check_positions(x, y)
  need_sf()
  vectors <- switch(target$method,
                    average = average_vectors(target, x, y),
                    nearest = nearest_vectors(target, x, y),
                    grid_vectors(target, x, y))
  vectors <- unit_vectors(vectors$dx, vectors$dy)
  out <- direction_columns(vectors)
  if (!distance) return(out)

  out$distance <- out$distance_along <- rep(NA_real_, length(x))
  out <- out[c("dx", "dy", "direction", "bearing", "distance", "distance_along")]
  known <- which(is.finite(x) & is.finite(y))
  if (!length(known)) return(out)
  points <- position_points(x[known], y[known])
  out$distance[known] <- apply(sf::st_distance(points, sf::st_boundary(target$area)), 1L, min)
  within <- lengths(sf::st_intersects(points, target$area)) > 0L
  out$distance_along[known[within]] <- 0
  aimed <- which(!within & is.finite(out$dx[known]))
  if (length(aimed)) {
    i <- known[aimed]
    box <- as.numeric(sf::st_bbox(target$area))
    reach <- sqrt((max(x[i], box[3L]) - min(x[i], box[1L]))^2 +
                  (max(y[i], box[4L]) - min(y[i], box[2L]))^2)
    rays <- sf::st_sfc(lapply(i, function(k) {
      start <- c(x[k], y[k])
      sf::st_linestring(rbind(start, start + reach * c(out$dx[k], out$dy[k]), deparse.level = 0))
    }))
    hits <- sf::st_intersection(sf::st_sf(ray = seq_along(i), geometry = rays, agr = "constant"), target$area)
    hits <- hits[!sf::st_is_empty(hits), ]
    if (nrow(hits)) {
      out$distance_along[i[hits$ray]] <- as.numeric(sf::st_distance(
        points[aimed[hits$ray]], sf::st_geometry(hits), by_element = TRUE))
    }
  }
  out
}

position_points <- function(x, y) {
  sf::st_geometry(sf::st_as_sf(data.frame(x = x, y = y), coords = c("x", "y")))
}

# Which points of a grid lie in the area, rows (y) by columns (x).
points_inside <- function(area, grid_x, grid_y) {
  grid <- expand.grid(x = grid_x, y = grid_y)
  inside <- lengths(sf::st_within(position_points(grid$x, grid$y), area)) > 0L
  t(matrix(inside, nrow = length(grid_x), ncol = length(grid_y)))
}

# The vectors of the grid at each position, interpolated between the four grid
# points around it.
grid_vectors <- function(target, x, y) {
  column <- (x - target$x[1L]) / target$resolution
  row <- (y - target$y[1L]) / target$resolution
  known <- which(column >= 0 & column <= length(target$x) - 1 &
                 row >= 0 & row <= length(target$y) - 1)
  column <- column[known]
  row <- row[known]
  left <- floor(column) + 1
  low <- floor(row) + 1
  right <- pmin(left + 1, length(target$x))
  high <- pmin(low + 1, length(target$y))
  wx <- column - floor(column)
  wy <- row - floor(row)
  lapply(target[c("dx", "dy")], function(grid) {
    out <- rep(NA_real_, length(x))
    out[known] <- (1 - wx) * (1 - wy) * grid[cbind(low, left)] +
      wx * (1 - wy) * grid[cbind(low, right)] +
      (1 - wx) * wy * grid[cbind(high, left)] + wx * wy * grid[cbind(high, right)]
    out
  })
}

# The sum of the unit vectors from each position to all of the area.
average_vectors <- function(target, x, y) {
  sums <- vapply(seq_along(x), function(i) {
    if (!is.finite(x[i]) || !is.finite(y[i])) return(c(NA_real_, NA_real_))
    to <- unit_vectors(target$x - x[i], target$y - y[i])
    c(sum(to$dx, na.rm = TRUE), sum(to$dy, na.rm = TRUE))
  }, numeric(2))
  list(dx = sums[1L, ], dy = sums[2L, ])
}

nearest_vectors <- function(target, x, y) {
  out <- list(dx = rep(NA_real_, length(x)), dy = rep(NA_real_, length(x)))
  known <- which(is.finite(x) & is.finite(y))
  known <- known[lengths(sf::st_intersects(position_points(x[known], y[known]),
                                           target$area)) == 0L]
  if (!length(known)) return(out)
  lines <- sf::st_nearest_points(position_points(x[known], y[known]), target$area)
  ends <- sf::st_coordinates(lines)
  last <- seq(2L, nrow(ends), by = 2L)
  out$dx[known] <- ends[last, 1L] - ends[last - 1L, 1L]
  out$dy[known] <- ends[last, 2L] - ends[last - 1L, 2L]
  out
}

# The slope of a grid of values, by central differences and one-sided at the
# edges.
grid_slope <- function(values, resolution, along_rows) {
  if (!along_rows) return(t(grid_slope(t(values), resolution, TRUE)))
  n <- nrow(values)
  up <- c(2:n, n)
  down <- c(1L, 1:(n - 1L))
  (values[up, ] - values[down, ]) / ((up - down) * resolution)
}

# The solution of Laplace's equation on a grid, 0 in the area and 1 on the
# outer edge.
harmonic_values <- function(inside) {
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("method 'harmonic' needs the package Matrix", call. = FALSE)
  }
  rows <- nrow(inside)
  edge <- row(inside) %in% c(1L, rows) | col(inside) %in% c(1L, ncol(inside))
  values <- matrix(1, rows, ncol(inside))
  values[inside] <- 0
  values[edge] <- 1
  free <- which(!inside & !edge)
  if (!length(free)) return(values)
  equation <- integer(length(values))
  equation[free] <- seq_along(free)
  neighbors <- as.vector(outer(free, c(-1L, 1L, -rows, rows), `+`))
  unknown <- equation[neighbors] > 0L
  known <- rowSums(matrix(ifelse(unknown, 0, values[neighbors]), ncol = 4L))
  equations <- Matrix::sparseMatrix(
    i = c(seq_along(free), rep(seq_along(free), 4L)[unknown]),
    j = c(seq_along(free), equation[neighbors][unknown]),
    x = c(rep(4, length(free)), rep(-1, sum(unknown))),
    dims = rep(length(free), 2L))
  values[free] <- solve_conjugate_gradient(equations, known)
  values
}

solve_conjugate_gradient <- function(A, b, tolerance = 1e-8,
                                     iterations = max(3000L, length(b) %/% 10L)) {
  x <- numeric(length(b))
  residual <- b
  step <- residual
  size <- sum(residual^2)
  enough <- tolerance^2 * sum(b^2)
  if (size <= enough) return(x)
  for (iteration in seq_len(iterations)) {
    change <- as.numeric(A %*% step)
    scale <- size / sum(step * change)
    x <- x + scale * step
    residual <- residual - scale * change
    next_size <- sum(residual^2)
    if (next_size <= enough) return(x)
    step <- residual + (next_size / size) * step
    size <- next_size
  }
  stop("the harmonic field did not converge: use a coarser resolution")
}

# Distance of every cell to the nearest cell inside, in cells.
distance_to_cells <- function(inside) {
  squared <- ifelse(inside, 0, (nrow(inside) + ncol(inside))^2)
  squared <- apply(squared, 2L, squared_distance)
  sqrt(t(apply(squared, 1L, squared_distance)))
}

# Squared distances along one line of cells (Felzenszwalb and Huttenlocher).
squared_distance <- function(start) {
  n <- length(start)
  if (n < 2L) return(start)
  lowest <- integer(n)
  from <- numeric(n + 1L)
  k <- 1L
  lowest[1L] <- 1L
  from[1:2] <- c(-Inf, Inf)
  for (cell in 2:n) {
    repeat {
      other <- lowest[k]
      cross <- ((start[cell] + cell^2) - (start[other] + other^2)) / (2 * (cell - other))
      if (cross > from[k] || k == 1L) break
      k <- k - 1L
    }
    k <- k + 1L
    lowest[k] <- cell
    from[k] <- cross
    from[k + 1L] <- Inf
  }
  nearest <- lowest[findInterval(seq_len(n), from[seq_len(k)])]
  (seq_len(n) - nearest)^2 + start[nearest]
}

# A Gaussian filter along one side of a grid, repeating the outer values.
smooth_gaussian <- function(values, sd, along_rows) {
  if (!along_rows) return(t(smooth_gaussian(t(values), sd, TRUE)))
  radius <- as.integer(4 * sd + 0.5)
  weights <- exp(-0.5 * ((-radius):radius)^2 / sd^2)
  weights <- weights / sum(weights)
  out <- 0
  for (offset in (-radius):radius) {
    shifted <- pmin(nrow(values), pmax(1L, seq_len(nrow(values)) + offset))
    out <- out + weights[offset + radius + 1L] * values[shifted, , drop = FALSE]
  }
  out
}

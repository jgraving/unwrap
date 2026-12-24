# Trajectory re-discretization (the R twin of unwrap/trajectory.py,
# method = "nearest").
#
# The locust notebooks (locust_marching, locust_decision) and the
# correlated-steps loaders resample each trajectory to fixed-length steps:
# the track is densified to one point per `tolerance` along every segment,
# and from the current point the next point is the dense point, anywhere
# further along the track, whose distance is closest to `step_length`.
#
# The reference R loop recomputes every remaining dense point's distance at
# every step, so it is quadratic in the track length (about 20 minutes for
# the density-order locusts at 6 body lengths). The compiled engine does the
# same arithmetic on the same dense points, in the same order, with the same
# tie-breaking (the first minimum, as which.min), but never stores the dense
# track and skips blocks of dense points whose bounding box cannot hold a
# closer distance. Its result is identical to the reference engine's.

#' Re-discretize a trajectory to fixed-length steps
#'
#' Densifies the polyline `(x, y)` to one point per `tolerance` along each
#' segment (as `seq(..., length.out = )`), then walks it: from the current
#' point, the next point is the dense point further along the track whose
#' straight-line distance is closest to `step_length` (the first such point
#' on ties), and the walk stops when that distance is below
#' `step_length - tolerance`. This is `method = "nearest"` of the Python
#' `unwrap.trajectory.rediscretize_trajectory`.
#'
#' @param x,y Coordinates of the trajectory.
#' @param step_length Step length, in the units of `x` and `y`.
#' @param tolerance Spacing of the dense points.
#' @param engine `"auto"` (the compiled engine when Rcpp and a compiler are
#'   available, otherwise the R loop), `"cpp"` or `"r"`. Both engines return
#'   identical results.
#' @param warn Warn when the walk stops more than `step_length` from the end
#'   of the trajectory.
#' @return A data frame with the step points `X`, `Y` (the first is the
#'   first point of the trajectory).
#' @export
rediscretize_trajectory <- function(x, y, step_length = 6 * 0.04, tolerance = 0.0001,
                                    engine = c("auto", "cpp", "r"), warn = TRUE) {
  engine <- match.arg(engine)
  x <- as.double(x)
  y <- as.double(y)
  if (length(x) < 2L) return(data.frame(X = x, Y = y))
  counts <- as.integer(ceiling(sqrt(diff(x)^2 + diff(y)^2) / tolerance)) + 1L
  use_cpp <- engine != "r" && all(is.finite(x)) && all(is.finite(y)) &&
    !anyNA(counts) && sum(as.double(counts)) - length(counts) + 1 <= .Machine$integer.max
  if (use_cpp) {
    walk <- rediscretize_cpp_engine(required = engine == "cpp")
    use_cpp <- !is.null(walk)
  } else if (engine == "cpp") {
    stop("the compiled engine needs finite coordinates and fewer than 2^31 dense points")
  }
  path <- if (use_cpp) walk(x, y, counts, step_length, tolerance)
          else rediscretize_nearest_r(x, y, counts, step_length, tolerance)
  new_x <- path[[1]]
  new_y <- path[[2]]
  if (warn) {
    remaining <- sqrt((tail(x, 1L) - tail(new_x, 1L))^2 +
                      (tail(y, 1L) - tail(new_y, 1L))^2)
    if (remaining > step_length) {
      warning(sprintf(paste("rediscretize_trajectory stopped early: the end of the",
                            "trajectory is still %s from the last point after %d",
                            "step(s) of length %s (tolerance=%s)"),
                      format(remaining, digits = 6), length(new_x) - 1L,
                      format(step_length), format(tolerance)), call. = FALSE)
    }
  }
  data.frame(X = new_x, Y = new_y)
}

# The reference engine: the locust notebooks' original loop, unchanged.
rediscretize_nearest_r <- function(x, y, counts, step_length, tolerance) {
  n_dense <- sum(counts) - length(counts) + 1L
  dense_x <- dense_y <- numeric(n_dense)
  cursor <- 1L
  for (i in seq_along(counts)) {
    sx <- seq(x[i], x[i + 1L], length.out = counts[i])
    sy <- seq(y[i], y[i + 1L], length.out = counts[i])
    if (i > 1L) {
      sx <- sx[-1L]
      sy <- sy[-1L]
    }
    take <- cursor + seq_along(sx) - 1L
    dense_x[take] <- sx
    dense_y[take] <- sy
    cursor <- cursor + length(sx)
  }
  new_x <- x[1]
  new_y <- y[1]
  while (length(dense_x) > 0L) {
    distances <- sqrt((dense_x - tail(new_x, 1))^2 + (dense_y - tail(new_y, 1))^2)
    j <- which.min(abs(distances - step_length))
    if (distances[j] < step_length - tolerance) break
    new_x <- c(new_x, dense_x[j])
    new_y <- c(new_y, dense_y[j])
    keep <- seq.int(j, length(dense_x))
    dense_x <- dense_x[keep]
    dense_y <- dense_y[keep]
    if (j == 1L) break
  }
  list(new_x, new_y)
}

# The compiled engine, built once per session (Rcpp caches the shared
# library), or NULL when Rcpp or a compiler is missing and `required` is
# FALSE. Forked workers inherit the built function.
.trajectory_engine <- new.env(parent = emptyenv())

rediscretize_cpp_engine <- function(required = FALSE) {
  if (exists("walk", envir = .trajectory_engine, inherits = FALSE))
    return(.trajectory_engine$walk)
  walk <- NULL
  if (requireNamespace("Rcpp", quietly = TRUE)) {
    env <- new.env()
    built <- tryCatch({
      suppressMessages(Rcpp::sourceCpp(code = REDISCRETIZE_CPP, env = env,
                                       cacheDir = rediscretize_cpp_cache()))
      TRUE
    }, error = function(e) {
      if (required) stop(e)
      FALSE
    })
    if (built) walk <- env$rediscretize_nearest_cpp
  } else if (required) {
    stop("engine = \"cpp\" needs the Rcpp package")
  }
  if (is.null(walk) && !required)
    message("rediscretize_trajectory: using the (slow) R engine; ",
            "install Rcpp and a C++ compiler for the compiled one.")
  assign("walk", walk, envir = .trajectory_engine)
  walk
}

rediscretize_cpp_cache <- function() {
  dir <- file.path(tools::R_user_dir("unwrap", "cache"), "rcpp")
  if (dir.create(dir, recursive = TRUE, showWarnings = FALSE) || dir.exists(dir)) dir
  else file.path(tempdir(), "unwrap-rcpp")
}

REDISCRETIZE_CPP <- r"--(
// Same arithmetic as rediscretize_nearest_r(): no fused multiply-adds, so
// every distance rounds exactly as R's vectorised (x - a)^2 + (y - b)^2.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>

namespace {

const R_xlen_t BLOCK = 64;          // dense points per block
const R_xlen_t SUPER = 64;          // blocks per superblock

// The dense track: point 0 is (x[0], y[0]), then segment i contributes its
// points k = 1, ..., counts[i] - 1 of seq(x[i], x[i + 1], length.out =
// counts[i]), computed as R's seq.default computes them.
struct Dense {
  const double *x, *y;
  const int *counts;
  R_xlen_t n_seg;
  double px(R_xlen_t i, int k) const { return at(x[i], x[i + 1], counts[i], k); }
  double py(R_xlen_t i, int k) const { return at(y[i], y[i + 1], counts[i], k); }
  static double at(double from, double to, int len, int k) {
    if (k == 0) return from;
    if (k == len - 1) return to;           // len == 2 gives c(from, to)
    if (from == to) return from;           // rep.int(from, length.out)
    int n1 = len - 1;
    return from + static_cast<double>(k) * ((to - from) / static_cast<double>(n1));
  }
};

// Cursor over dense points: segment and position within it.
struct Cursor {
  R_xlen_t seg;
  int k;
};

inline void advance(const Dense& d, Cursor& c) {
  ++c.k;
  while (c.seg < d.n_seg && c.k > d.counts[c.seg] - 1) {
    ++c.seg;
    c.k = 1;
  }
}

struct Box {
  double x0, x1, y0, y1;
};

inline void grow(Box& b, double x, double y) {
  b.x0 = std::min(b.x0, x); b.x1 = std::max(b.x1, x);
  b.y0 = std::min(b.y0, y); b.y1 = std::max(b.y1, y);
}

// Lower bound of |distance - L| from (ax, ay) to any point in the box.
inline double lower_bound(const Box& b, double ax, double ay, double L) {
  double dx = std::max(std::max(b.x0 - ax, ax - b.x1), 0.0);
  double dy = std::max(std::max(b.y0 - ay, ay - b.y1), 0.0);
  double near = std::sqrt(dx * dx + dy * dy);
  double fx = std::max(std::fabs(ax - b.x0), std::fabs(ax - b.x1));
  double fy = std::max(std::fabs(ay - b.y0), std::fabs(ay - b.y1));
  double far = std::sqrt(fx * fx + fy * fy);
  return std::max(std::max(near - L, L - far), 0.0);
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List rediscretize_nearest_cpp(Rcpp::NumericVector x, Rcpp::NumericVector y,
                                    Rcpp::IntegerVector counts, double step_length,
                                    double tolerance) {
  Dense d{x.begin(), y.begin(), counts.begin(), counts.size()};
  R_xlen_t n = 1;
  for (R_xlen_t i = 0; i < d.n_seg; ++i) n += counts[i] - 1;

  // Bounding boxes of every block of dense points and of every superblock,
  // and the cursor at the start of each block.
  R_xlen_t n_block = (n + BLOCK - 1) / BLOCK;
  R_xlen_t n_super = (n_block + SUPER - 1) / SUPER;
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<Box> block(n_block, Box{inf, -inf, inf, -inf});
  std::vector<Box> super(n_super, Box{inf, -inf, inf, -inf});
  std::vector<Cursor> start(n_block);
  double scale = step_length;
  {
    Cursor c{0, 0};
    for (R_xlen_t j = 0; j < n; ++j) {
      if (j % BLOCK == 0) start[j / BLOCK] = c;
      double px = j == 0 ? x[0] : d.px(c.seg, c.k);
      double py = j == 0 ? y[0] : d.py(c.seg, c.k);
      grow(block[j / BLOCK], px, py);
      grow(super[j / BLOCK / SUPER], px, py);
      scale = std::max(scale, std::max(std::fabs(px), std::fabs(py)));
      if (j == 0) { c.seg = 0; c.k = 0; }
      advance(d, c);
    }
  }
  // A block is skipped only when its bound exceeds the best value by more
  // than any rounding in the distances, so the exact minimum is never lost.
  const double slack = 1e-9 * (1.0 + scale);

  auto point = [&](const Cursor& c, R_xlen_t j, double& px, double& py) {
    if (j == 0) { px = x[0]; py = y[0]; }
    else { px = d.px(c.seg, c.k); py = d.py(c.seg, c.k); }
  };

  std::vector<double> out_x(1, x[0]), out_y(1, y[0]);
  R_xlen_t from = 0;                       // the current point's dense index
  double ax = x[0], ay = y[0];
  while (true) {
    double best = inf, best_d = 0;
    R_xlen_t best_j = -1;
    auto scan = [&](R_xlen_t lo, R_xlen_t hi) {  // dense points lo..hi-1
      Cursor c = start[lo / BLOCK];
      for (R_xlen_t j = (lo / BLOCK) * BLOCK; j < hi; ++j) {
        if (j >= lo) {
          double px, py;
          point(c, j, px, py);
          double ex = px - ax, ey = py - ay;
          double dist = std::sqrt(ex * ex + ey * ey);
          double v = std::fabs(dist - step_length);
          if (v < best) { best = v; best_d = dist; best_j = j; }
        }
        if (j == 0) { c.seg = 0; c.k = 0; }
        advance(d, c);
      }
    };
    R_xlen_t b = from / BLOCK;
    scan(from, std::min(n, (b + 1) * BLOCK));
    for (++b; b < n_block;) {
      if (b % SUPER == 0 &&
          lower_bound(super[b / SUPER], ax, ay, step_length) > best + slack) {
        b += SUPER;
        continue;
      }
      if (lower_bound(block[b], ax, ay, step_length) <= best + slack)
        scan(b * BLOCK, std::min(n, (b + 1) * BLOCK));
      ++b;
    }
    if (best_d < step_length - tolerance) break;
    Cursor c = start[best_j / BLOCK];
    for (R_xlen_t j = (best_j / BLOCK) * BLOCK; j < best_j; ++j) {
      if (j == 0) { c.seg = 0; c.k = 0; }
      advance(d, c);
    }
    point(c, best_j, ax, ay);
    out_x.push_back(ax);
    out_y.push_back(ay);
    if (best_j == from) break;
    from = best_j;
  }
  return Rcpp::List::create(Rcpp::wrap(out_x), Rcpp::wrap(out_y));
}
)--"

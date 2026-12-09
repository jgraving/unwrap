test_that("the data hash depends on values, names and order only", {
  d <- data.frame(y = c(0.1, 0.2), g = factor(c("a", "b")))
  h <- unwrap_data_hash(d)
  expect_match(h, "^[0-9a-f]{64}$")
  d2 <- d
  rownames(d2) <- c("r1", "r2")
  expect_equal(unwrap_data_hash(d2), h)
  d3 <- d
  d3$y[2] <- 0.3
  expect_false(identical(unwrap_data_hash(d3), h))
  expect_false(identical(unwrap_data_hash(d[2:1, ]), h))
  expect_false(identical(unwrap_data_hash(setNames(d, c("z", "g"))), h))
})

test_that("the cache is a no-op unless enabled", {
  withr_env <- Sys.getenv("UNWRAP_R_FIT_CACHE", unset = NA)
  on.exit(if (is.na(withr_env)) Sys.unsetenv("UNWRAP_R_FIT_CACHE") else
    Sys.setenv(UNWRAP_R_FIT_CACHE = withr_env))
  Sys.unsetenv("UNWRAP_R_FIT_CACHE")
  expect_false(unwrap_fit_cache_enabled())
  expect_null(unwrap_fit_cache_path("m"))
  calls <- 0
  fit <- unwrap_brms_fit("m", 1, 10, 5, function() {
    calls <<- calls + 1
    list(value = 1)
  })
  expect_equal(fit$value, 1)
  expect_equal(calls, 1)
})

test_that("an enabled cache reuses a snapshot until the data changes", {
  old <- Sys.getenv(c("UNWRAP_R_FIT_CACHE", "UNWRAP_R_FIT_CACHE_DIR"),
                    unset = NA)
  on.exit({
    for (nm in names(old)) {
      if (is.na(old[[nm]])) Sys.unsetenv(nm)
      else do.call(Sys.setenv, stats::setNames(list(old[[nm]]), nm))
    }
  })
  dir <- tempfile("unwrap-cache-")
  Sys.setenv(UNWRAP_R_FIT_CACHE = "1", UNWRAP_R_FIT_CACHE_DIR = dir)
  data <- data.frame(y = 1:3)
  calls <- 0
  run <- function(d) suppressMessages(unwrap_brms_fit(
    "m", 1, 10, 5, function() {
      calls <<- calls + 1
      list(value = calls)
    }, data = d))
  expect_equal(run(data)$value, 1)
  expect_equal(run(data)$value, 1)
  expect_equal(calls, 1)
  expect_equal(run(data.frame(y = 4:6))$value, 2)
  expect_true(file.exists(unwrap_fit_cache_path("m")))
})

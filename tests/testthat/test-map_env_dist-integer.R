test_that("integer predictors keep fractional distances and extrapolation", {
  training <- data.frame(x1 = c(2, 4, 5, 7), x2 = c(1.2, 2.5, 1.8, 3.1))
  proj <- data.frame(x1 = 1:6, x2 = c(0.5, 1.5, 2.5, 3.5, 4.5, 5.5))
  r <- c(
    terra::rast(nrows = 2, ncols = 3, vals = proj$x1),
    terra::rast(nrows = 2, ncols = 3, vals = proj$x2)
  )
  names(r) <- names(proj)

  for (metric in c("euclidean", "mahalanobis", "domain")) {
    expect_equal(
      terra::values(map_env_dist(training, r, metric = metric), mat = FALSE),
      unname(map_env_dist(training, proj, metric = metric)),
      tolerance = 1e-6
    )
  }

  training$pr_ab <- 1
  result <- extra_eval(training, pr_ab = "pr_ab", projection_data = r)
  expected <- extra_eval(training, pr_ab = "pr_ab", projection_data = proj)
  expect_equal(
    terra::values(result, mat = FALSE),
    expected$extrapolation,
    tolerance = 1e-6
  )
})

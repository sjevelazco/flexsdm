test_that("integer predictors keep fractional probabilities", {
  data <- data.frame(x = 1:6, y = c(0, 0, 1, 1, 0, 1))
  model <- stats::glm(y ~ x, data = data, family = stats::binomial())
  pred <- terra::rast(nrows = 2, ncols = 3, vals = data$x)
  names(pred) <- "x"

  result <- sdm_predict(list(model = model), pred, nchunk = 2)
  expected <- stats::predict(model, data, type = "response")
  expect_equal(terra::values(result[[1]], mat = FALSE), unname(expected))
})

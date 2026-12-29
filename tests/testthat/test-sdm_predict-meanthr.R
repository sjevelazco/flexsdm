test_that("meanthr applies each cutoff to its own model layer", {
  data <- data.frame(x = as.numeric(1:6), y = c(0, 0, 1, 1, 0, 1))
  first <- stats::glm(y ~ x, data = data, family = stats::binomial())
  second <- stats::glm(y ~ I(x^2), data = data, family = stats::binomial())
  pred <- terra::rast(nrows = 2, ncols = 3, vals = data$x)
  names(pred) <- "x"

  fit <- function(model, cutoff) {
    list(
      model = model,
      performance = data.frame(
        model = "glm", threshold = "max_sens_spec", thr_value = cutoff, TSS_mean = 0.5
      )
    )
  }
  ensemble <- list(
    models = list(fit(first, 0.5), fit(second, 0.35)),
    thr_metric = c("max_sens_spec", "TSS_mean"),
    performance = data.frame(model = "meanthr")
  )

  result <- sdm_predict(ensemble, pred)
  a <- stats::predict(first, data, type = "response")
  b <- stats::predict(second, data, type = "response")
  expected <- (ifelse(a >= 0.5, a, 0) + ifelse(b >= 0.35, b, 0)) / 2
  expect_equal(terra::values(result$meanthr, mat = FALSE), unname(expected))
})

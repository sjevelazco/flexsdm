skip_on_cran() # slow tests; they run when NOT_CRAN=true

test_that("test for fit_ function family", {
  skip_on_cran()
  require(dplyr)
  require(terra)

  # Environmental variables
  somevar <- system.file("external/somevar.tif", package = "flexsdm") %>% terra::rast()
  regions <- system.file("external/regions.tif", package = "flexsdm") %>% terra::rast()
  # levels(regions) <- unique(regions)
  somevar <- terra::rast(x = list(regions, somevar))
  somevar2 <- rast(list(somevar, somevar$category))
  names(somevar2)[6] <- "category2"

  # terra::levels(somevar2)
  # terra::as.data.frame(regions) %>% str

  # Species occurrences
  data("spp")
  set.seed(1)
  spp_ <- spp %>%
    dplyr::filter(species == "sp2") %>%
    sdm_extract(
      data = .,
      x = "x",
      y = "y",
      env_layer = somevar2,
      variables = names(somevar2),
      filter_na = TRUE
    ) %>%
    part_random(
      data = .,
      pr_ab = "pr_ab",
      method = c(method = "kfold", folds = 3)
    )


  # gam
  gam <- fit_gam(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part",
    thr = c("max_sens_spec"),
    k = 3
  )

  p <- sdm_predict(
    models = gam,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE
  )

  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # gau
  gau <- fit_gau(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part",
    thr = c("max_sens_spec")
  )

  p <- sdm_predict(
    models = gau,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # gbm
  gbm <- fit_gbm(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part",
    thr = c("max_sens_spec")
  )

  p <- sdm_predict(
    models = gbm,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # glm
  glm <- fit_glm(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part",
    thr = c("max_sens_spec")
  )

  p <- sdm_predict(
    models = glm,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # max
  max <- fit_max(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part",
    thr = c("max_sens_spec")
  )

  p <- sdm_predict(
    models = max,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE,
    clamp = TRUE,
    pred_type = "cloglog"
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # net
  net <- fit_net(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2"),
    predictors_f = "category",
    partition = ".part",
    thr = c("max_sens_spec"),
    size = 1
  )

  p <- sdm_predict(
    models = net,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # net with two factors
  net2 <- fit_net(
    data = spp_ %>% dplyr::mutate(category2 = category),
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = c("category", "category2"),
    partition = ".part",
    thr = c("max_sens_spec"),
    size = 1
  )

  p <- sdm_predict(
    models = net2,
    pred = somevar2,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # raf
  raf <- fit_raf(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part",
    thr = c("max_sens_spec")
  )

  p <- sdm_predict(
    models = raf,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # raf with two factors
  raf2 <- fit_raf(
    data = spp_ %>% dplyr::mutate(category2 = category),
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = c("category", "category2"),
    partition = ".part",
    thr = c("max_sens_spec")
  )

  p <- sdm_predict(
    models = raf2,
    pred = somevar2,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)
  rm(somevar2)

  # svm
  svm <- fit_svm(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part",
    thr = c("max_sens_spec")
  )

  p <- sdm_predict(
    models = svm,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(class(p[[1]]) == "SpatRaster")
  rm(p)

  # Predict list of individual models
  p <- sdm_predict(
    models = list(svm, raf),
    pred = somevar,
    thr = NULL,
    con_thr = FALSE
  )
  expect_true(length(p) == 2)
  expect_equal(names(p), c("svm", "raf"))
  rm(p)
})


test_that("test for ensemble, mask, and suit. values above threshold", {
  skip_on_cran()
  # Environmental variables
  somevar <- system.file("external/somevar.tif", package = "flexsdm") %>% terra::rast()
  regions <- system.file("external/regions.tif", package = "flexsdm") %>% terra::rast()
  # levels(regions) <- c(unique(regions))
  somevar <- terra::rast(x = list(regions, somevar))
  rm(regions)


  # Species occurrences
  data("spp")
  set.seed(1)
  spp_ <- spp %>%
    dplyr::filter(species == "sp2") %>%
    sdm_extract(
      data = .,
      x = "x",
      y = "y",
      env_layer = somevar,
      variables = names(somevar),
      filter_na = TRUE
    ) %>%
    part_random(
      data = .,
      pr_ab = "pr_ab",
      method = c(method = "kfold", folds = 3)
    )

  ca <- calib_area(data = spp_, "x", "y", method = "mcp", crs = crs(somevar))

  # gau
  gau <- fit_gau(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part"
  )

  # gbm
  gbm <- fit_gbm(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part"
  )

  # glm
  glm <- fit_glm(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    predictors_f = "category",
    partition = ".part"
  )

  enm <-
    fit_ensemble(
      models = list(gau, gbm, glm),
      ens_method = c("mean", "meanw", "meansup", "meanthr", "median"),
      metric = "TSS",
      thr_model = "equal_sens_spec"
    )

  # Test predict ensemble and with predict_area
  p <- sdm_predict(
    models = enm,
    pred = somevar,
    thr = NULL,
    con_thr = FALSE,
    predict_area = ca
  )

  expect_true(class(p[[1]]) == "SpatRaster")
  expect_true(length(p) == 5)
  expect_false(terra::ext(p[[1]]) == ext(somevar))

  # Test predict ensemble and with predict_area and con_thr = TRUE
  p <- sdm_predict(
    models = enm,
    pred = somevar,
    thr = "max_sens_spec",
    predict_area = ca,
    con_thr = TRUE
  )

  expect_true(nrow(unique(p[[1]][[2]])) > 100)
  expect_false(terra::ext(p[[1]]) == ext(somevar))

  # The ensemble methods are returned in the order chosen by the caller.
  perf <- enm$performance
  for (method in names(p)) {
    cutoff <- perf$thr_value[perf$model == method & perf$threshold == "max_sens_spec"]
    values <- terra::values(p[[method]])
    expect_equal(values[, 2], ifelse(values[, 1] >= cutoff, values[, 1], 0))
  }
})


test_that("test for all threshold", {
  require(dplyr)
  require(terra)

  # Environmental variables
  somevar <-
    system.file("external/somevar.tif", package = "flexsdm")
  somevar <- terra::rast(somevar)

  # Species occurrences
  data("spp")
  set.seed(1)
  spp_ <- spp %>%
    dplyr::filter(species == "sp2") %>%
    sdm_extract(
      data = .,
      x = "x",
      y = "y",
      env_layer = somevar,
      variables = names(somevar),
      filter_na = TRUE
    ) %>%
    part_random(
      data = .,
      pr_ab = "pr_ab",
      method = c(method = "kfold", folds = 3)
    )

  ca <- calib_area(data = spp_, "x", "y", method = "mcp", crs = crs(somevar))

  gam <- fit_gam(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    partition = ".part"
  )

  p <- sdm_predict(
    models = gam,
    pred = somevar,
    thr = "all",
    predict_area = ca,
    con_thr = TRUE
  )

  expect_equal(terra::nlyr(p[[1]]), 8)
})


test_that("test for prdicting ensemble of small models", {
  skip_on_cran()
  require(dplyr)
  require(terra)

  # Environmental variables
  somevar <- system.file("external/somevar.tif", package = "flexsdm") %>% terra::rast()
  regions <- system.file("external/regions.tif", package = "flexsdm") %>% terra::rast()
  somevar <- terra::rast(x = list(regions, somevar))
  rm(regions)

  # Species occurrences
  data("spp")
  set.seed(1)
  spp_ <- spp %>%
    dplyr::filter(species == "sp2") %>%
    sdm_extract(
      data = .,
      x = "x",
      y = "y",
      env_layer = somevar,
      variables = names(somevar),
      filter_na = TRUE
    ) %>%
    part_random(
      data = .,
      pr_ab = "pr_ab",
      method = c(method = "kfold", folds = 3)
    )

  ca <- calib_area(data = spp_, "x", "y", method = "mcp", crs = crs(somevar))

  gam <- esm_gam(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    partition = ".part",
    k = 3
  )

  p <- sdm_predict(
    models = gam,
    pred = somevar,
    thr = NULL,
    predict_area = ca,
    con_thr = TRUE
  )

  expect_equal(terra::nlyr(p[[1]]), 1)
})


test_that("parallel prediction returns the same values as sequential prediction", {
  somevar <- terra::rast(system.file("external/somevar.tif", package = "flexsdm"))
  somevar <- terra::aggregate(somevar, fact = 2)

  data("spp")
  set.seed(1)
  spp_ <- spp[spp$species == "sp2", ]
  spp_ <- sdm_extract(
    data = spp_,
    x = "x",
    y = "y",
    env_layer = somevar,
    filter_na = TRUE
  )
  spp_ <- part_random(
    data = spp_,
    pr_ab = "pr_ab",
    method = c(method = "kfold", folds = 3)
  )

  args <- list(
    data = spp_,
    response = "pr_ab",
    predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
    partition = ".part",
    thr = "max_sens_spec"
  )
  models <- list(do.call(fit_glm, args), do.call(fit_raf, args))

  p_seq <- sdm_predict(models = models, pred = somevar, thr = "max_sens_spec")
  p_par <- sdm_predict(
    models = models,
    pred = somevar,
    thr = "max_sens_spec",
    n_cores = 2
  )

  expect_equal(names(p_par), names(p_seq))
  for (i in seq_along(p_seq)) {
    expect_equal(terra::values(p_par[[i]]), terra::values(p_seq[[i]]))
  }

  expect_error(
    sdm_predict(models = models, pred = somevar, n_cores = 0),
    "n_cores must be a positive integer"
  )
})


test_that("levels not used in model fitting are detected in all categorical predictors", {
  set.seed(1)
  r <- terra::rast(nrows = 40, ncols = 40, nlyrs = 3, vals = runif(4800))
  names(r) <- c("x1", "f1", "f2")
  for (k in 2:3) {
    r[[k]] <- terra::classify(r[[k]], cbind(c(0, .33, .66), c(.33, .66, 1), 1:3))
    levels(r[[k]]) <- setNames(data.frame(1:3, c("a", "b", "c")), c("id", names(r)[k]))
  }
  env <- terra::as.data.frame(r, na.rm = TRUE)
  d <- env
  d$pr_ab <- rbinom(nrow(d), 1, plogis(2 * d$x1 - 1))

  fit <- function(fun, data) {
    args <- list(
      data = data,
      response = "pr_ab",
      predictors = "x1",
      predictors_f = c("f1", "f2"),
      partition = ".part",
      thr = "max_sens_spec"
    )
    if (fun == "fit_gam") args$k <- 3
    suppressWarnings(suppressMessages(do.call(fun, args)))
  }
  predicted <- function(m) {
    p <- suppressMessages(sdm_predict(m, r))
    terra::values(p[[1]])[, 1]
  }
  direct <- function(fun, mod, newdata) {
    as.vector(switch(fun,
      fit_glm = stats::predict(mod, newdata, type = "response"),
      fit_gam = mgcv::predict.gam(mod, newdata, type = "response"),
      fit_raf = stats::predict(mod, newdata, type = "prob")[, 2],
      fit_net = stats::predict(mod, newdata, type = "raw"),
      fit_svm = kernlab::predict(mod, newdata, type = "prob")[, 2]
    ))
  }

  for (absent in list("f1", "f2", c("f1", "f2"), character(0))) {
    seen <- rep(TRUE, nrow(d))
    for (v in absent) seen <- seen & d[[v]] != "c"
    train <- droplevels(d[seen, ])
    train$.part <- rep(1:3, length.out = nrow(train))

    for (fun in c("fit_glm", "fit_gam", "fit_raf", "fit_net", "fit_svm")) {
      m <- fit(fun, train)
      p <- predicted(m)
      label <- paste(fun, "with unseen levels in", toString(absent))

      newdata <- env[seen, ]
      for (v in c("f1", "f2")) {
        newdata[[v]] <- factor(as.character(newdata[[v]]), levels = levels(train[[v]]))
      }
      expect_true(all(p[!seen] == 0), label = label)
      expect_equal(
        p[seen],
        direct(fun, m$model, newdata),
        tolerance = 1e-5,
        label = label
      )

      # ksvm models fitted with older versions don't store the factor levels
      if (fun == "fit_svm") {
        old <- m
        attr(old$model, "xlevels") <- NULL
        expect_equal(predicted(old), p, label = paste(label, "(old model)"))
      }
    }
  }
})

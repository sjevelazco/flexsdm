#' Spatial predictions from individual and ensemble models
#'
#' @description This function allows the geographical prediction of one or more models constructed
#' with the fit_ or tune_ function set, models fitted with esm_ function set (i.e., ensemble of
#' small models approach), or models constructed with fit_ensemble function. It can return
#' continuous or continuous and binary predictions for one or more thresholds
#'
#' @param models list of one or more models fitted with fit_ or tune_ functions. In case use models fitted with fit_ensemble or esm_ family function only one model could be used. Usage models = mglm or models = list(mglm, mraf, mgbm)
#' @param pred SpatRaster. Raster layer with predictor variables. Names of layers must exactly
#' match those used in model fitting.
#' @param nchunk integer. Number of chunks to split data used to predict models (i.e., SpatRaster
#' used in pred argument). Predicting models in chunks helps reduce memory requirements in cases
#' where models are predicted for large scales and high resolution. Default = 1
#' @param thr character. Threshold used to get binary suitability values (i.e., 0,1). It is possible
#' to use more than one threshold type. It is mandatory to use the same threshold/s used to fit the
#' models. The following threshold types are available:
#' \itemize{
#'   \item lpt: The highest threshold at which there is no omission.
#'   \item equal_sens_spec: Threshold at which the sensitivity and specificity are equal.
#'   \item max_sens_spec: Threshold at which the sum of the sensitivity and specificity is the
#'   highest (aka threshold that maximizes the TSS).
#'   \item max_jaccard: The threshold at which the Jaccard index is the highest.
#'   \item max_sorensen: The threshold at which the Sorensen index is highest.
#'   \item max_fpb: The threshold at which FPB is highest.
#'   \item sensitivity: Threshold based on a specified sensitivity value used to fit the models.
#'   \item all: All the threshold used in the model outputs used in 'models' argument will be used.
#'   }
#' Usage thr = c('lpt', 'max_sens_spec', 'max_jaccard'), thr=c('lpt', 'max_sens_spec',
#' 'sensitivity'), or thr='all'. If no threshold is specified (i.e., thr = NULL) function
#' will return continuous prediction only. Default NULL
#' @param con_thr logical. If true predictions with suitability values above threshold/s will be
#' returned. Default = FALSE
#' @param predict_area SpatVector, SpatialPolygon, or SpatialPolygonDataFrame. Spatial polygon
#' used for restring prediction into only a given region. Default = NULL
#' @param clamp logical. It is set with TRUE, predictors and features are restricted to the range
#' seen during model training. Only valid for Maxent model (see tune_mx and fit_mx). Default TRUE.
#' @param pred_type character. Type of response required available "link", "exponential",
#' "cloglog" and "logistic". Only valid for Maxent model (see tune_mx and fit_mx).
#' Default "cloglog".
#' @param n_cores integer. Number of cores used to predict models in parallel. When n_cores > 1,
#' the cells to be predicted are split into blocks that are processed simultaneously by each model,
#' which reduces computation time for large scales and high resolution. Predictions are the same
#' as those obtained sequentially. Because starting the parallel workers takes a few seconds and
#' each worker needs its own memory, it is not recommended for small rasters. It can be combined
#' with nchunk. Default = 1
#'
#' @return A list of SpatRaster with continuous and/or binary predictions
#'
#' @export
#'
#' @seealso \code{\link{sdm_uncertainty}}
#'
#' @importFrom dplyr mutate across left_join pull bind_rows filter  select
#' @importFrom kernlab predict
#' @importFrom mgcv predict.gam
#' @importFrom stats median
#' @importFrom terra vect crop mask as.data.frame is.factor rast app weighted.mean lapp crs
#'
#' @examples
#' # Toy data: small raster and records of one species to keep this example fast
#' data("spp")
#' somevar <- terra::rast(system.file("external/somevar.tif", package = "flexsdm"))
#' somevar <- terra::aggregate(somevar, fact = 6) # coarser resolution
#' sp3 <- spp[spp$species == "sp3", ]
#' sp3 <- sdm_extract(data = sp3, x = "x", y = "y", env_layer = somevar)
#' sp3 <- part_random(
#'   data = sp3,
#'   pr_ab = "pr_ab",
#'   method = c(method = "kfold", folds = 3)
#' )
#'
#' glm_toy <- fit_glm(
#'   data = sp3,
#'   response = "pr_ab",
#'   predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
#'   partition = ".part",
#'   thr = "max_sens_spec"
#' )
#'
#' pred <- sdm_predict(
#'   models = glm_toy,
#'   pred = somevar,
#'   thr = "max_sens_spec",
#'   con_thr = FALSE,
#'   predict_area = NULL
#' )
#' pred
#'
#' \donttest{
#' require(dplyr)
#' require(terra)
#'
#' data("spp")
#' somevar <- system.file("external/somevar.tif", package = "flexsdm")
#' somevar <- terra::rast(somevar)
#'
#' # Extract data
#' some_sp <- spp %>%
#'   filter(species == "sp3")
#'
#' some_sp <-
#'   sdm_extract(
#'     data = some_sp,
#'     x = "x",
#'     y = "y",
#'     env_layer = somevar
#'   )
#'
#' # Partition
#' some_sp <- part_random(
#'   data = some_sp,
#'   pr_ab = "pr_ab",
#'   method = c(method = "rep_kfold", folds = 3, replicates = 5)
#' )
#'
#'
#' ## %######################################################%##
#' #                                                          #
#' ####          Create different type of models           ####
#' #                                                          #
#' ## %######################################################%##
#' # Fit some models
#' mglm <- fit_glm(
#'   data = some_sp,
#'   response = "pr_ab",
#'   predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
#'   partition = ".part",
#'   poly = 2
#' )
#' mraf <- fit_raf(
#'   data = some_sp,
#'   response = "pr_ab",
#'   predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
#'   partition = ".part",
#' )
#' mgbm <- fit_gbm(
#'   data = some_sp,
#'   response = "pr_ab",
#'   predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
#'   partition = ".part"
#' )
#'
#' # Fit an ensemble model
#' mensemble <- fit_ensemble(
#'   models = list(mglm, mraf, mgbm),
#'   ens_method = "meansup",
#'   thr = NULL,
#'   thr_model = "max_sens_spec",
#'   metric = "TSS"
#' )
#'
#' # Fit a model with the Ensembles of Small Models approach
#' # Without threshold specification and with kfold
#' msmall <- esm_gam(
#'   data = some_sp,
#'   response = "pr_ab",
#'   predictors = c("CFP_1", "CFP_2", "CFP_3", "CFP_4"),
#'   partition = ".part",
#'   thr = NULL
#' )
#'
#'
#' ## %######################################################%##
#' #                                                           #
#' ####      Predict different kind of models               ####
#' #                                                           #
#' ## %######################################################%##
#'
#' # sdm_predict can be used for predict one or more models fitted with fit_ or tune_ functions
#'
#' # a single model
#' ind_p <- sdm_predict(
#'   models = mglm,
#'   pred = somevar,
#'   thr = "max_fpb",
#'   con_thr = FALSE,
#'   predict_area = NULL
#' )
#'
#' # a list of models
#' list_p <- sdm_predict(
#'   models = list(mglm, mraf, mgbm),
#'   pred = somevar,
#'   thr = "max_fpb",
#'   con_thr = FALSE,
#'   predict_area = NULL
#' )
#'
#' # Predict an ensemble model
#' # (only is possilbe use one fit_ensemble)
#' ensemble_p <- sdm_predict(
#'   models = mensemble,
#'   pred = somevar,
#'   thr = "max_fpb",
#'   con_thr = FALSE,
#'   predict_area = NULL
#' )
#'
#' # Predict an ensemble of small models
#' # (only is possible to use one ensemble of small models)
#' small_p <- sdm_predict(
#'   models = msmall,
#'   pred = somevar,
#'   thr = "max_fpb",
#'   con_thr = FALSE,
#'   predict_area = NULL
#' )
#'
#' ## %######################################################%##
#' #                                                          #
#' ####              Predict model using chunks            ####
#' #                                                          #
#' ## %######################################################%##
#' # Predicting models in chunks helps reduce memory requirements in
#' # cases where models are predicted for large scales and high resolution
#'
#' ind_p <- sdm_predict(
#'   models = mglm,
#'   pred = somevar,
#'   thr = "max_fpb",
#'   con_thr = FALSE,
#'   predict_area = NULL,
#'   nchunk = 4
#' )
#'
#' ## %######################################################%##
#' #                                                          #
#' ####             Predict models in parallel             ####
#' #                                                          #
#' ## %######################################################%##
#' # Using several cores reduces computation time when models are predicted
#' # for large scales and high resolution
#'
#' list_p <- sdm_predict(
#'   models = list(mglm, mraf, mgbm),
#'   pred = somevar,
#'   thr = "max_fpb",
#'   n_cores = 2
#' )
#' }
#'
sdm_predict <-
  function(
    models,
    pred,
    nchunk = 1,
    thr = NULL,
    con_thr = FALSE,
    predict_area = NULL,
    clamp = TRUE,
    pred_type = "cloglog",
    n_cores = 1
  ) {
    . <- model <- threshold <- thr_value <- NULL

    if (
      !is.numeric(n_cores) ||
        length(n_cores) != 1 ||
        !is.finite(n_cores) ||
        n_cores < 1 ||
        n_cores %% 1 != 0
    ) {
      stop("n_cores must be a positive integer")
    }

    if (is.null(names(models))) {
      message("Predicting list of individual models")
      ensembles <- NULL
      esm <- NULL
    } else if (
      all(
        names(models) %in%
          c(
            "models",
            "thr_metric",
            "predictors",
            "performance",
            "performance_part"
          )
      )
    ) {
      message("Predicting ensembles")
      ensembles <- models
      models <- NULL
      esm <- NULL
    } else if (
      all(
        names(models) %in%
          c("esm_model", "predictors", "performance", "performance_part")
      )
    ) {
      message("Predicting ensemble of small models")
      esm <- models
      models <- NULL
      ensembles <- NULL
    } else {
      message("Predicting individual models")
      models <- list(models)
      ensembles <- NULL
      esm <- NULL
    }

    #### Prepare datasets ####
    # Crop and mask projection area
    if (!is.null(predict_area)) {
      if (
        class(predict_area) %in%
          c("SpatialPolygons", "SpatialPolygonsDataFrame")
      ) {
        predict_area <- terra::vect(predict_area)
      }
      pred <-
        pred %>%
        terra::crop(., predict_area) %>%
        terra::mask(., predict_area)
    }

    #### Model predictions
    if (!is.null(models)) {
      # Prepare model list
      m <- lapply(models, function(x) {
        x[[1]]
      })
      names(m) <- paste0("m_", 1:length(m))

      # Extract model names object
      clss <- sapply(m, function(x) {
        class(x)[1]
      }) %>%
        tolower() %>%
        gsub(".formula", "", .)

      # Detect models based on distance
      di <- which(sapply(m, names) == "domain")
      if (length(di) > 0) {
        clss[di] <- "domain"
      }
    }

    #### Ensemble predictions
    if (!is.null(ensembles)) {
      # Prepare model list
      m <- lapply(ensembles$models, function(x) x[["model"]])
      names(m) <- paste0("m_", 1:length(m))

      # Extract model names object
      clss <- sapply(m, function(x) {
        class(x)[1]
      }) %>%
        tolower() %>%
        gsub(".formula", "", .)

      # # Detect models based on distance
      # di <- which(sapply(m, names) == "domain")
      # if(length(di) > 0){
      #   clss[di] <- "domain"
      # }
    }

    #### ESM predictions
    if (!is.null(esm)) {
      # Prepare model list
      m <- esm$esm_model
      names(m) <- paste0("m_", 1:length(m))

      # Extract model names object
      clss <- sapply(m, function(x) {
        class(x)[1]
      }) %>%
        tolower() %>%
        gsub(".formula", "", .)
    }

    # Transform raster to data.frame

    # if(chunk){
    cell <- terra::as.data.frame(pred, cells = TRUE, na.rm = TRUE)[, "cell"]
    set <-
      c(
        seq(1, length(cell), length.out = nchunk) %>% # length.out = nchunk
          round(),
        length(cell) + 1
      )
    # } #else {
    #   pred_df <-
    #   terra::as.data.frame(pred, cells = FALSE, na.rm = TRUE)
    # }

    r <- pred[[!terra::is.factor(pred)]][[1]]
    r[!is.na(r)] <- NA

    # Create list for storing raster for current condition
    model_c <- as.list(names(m))
    names(model_c) <- names(m)
    for (i in seq_along(model_c)) {
      model_c[[i]] <- r
    }

    # Start workers for parallel prediction
    cl <- NULL
    if (n_cores > 1) {
      cl <- parallel::makeCluster(n_cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::clusterCall(cl, .libPaths, .libPaths())
    }
    pred_fun <- function(model, newdata, algorithm) {
      predict_blocks(model, newdata, algorithm, clamp, pred_type, cl)
    }

    # Write here the loop
    for (CH in seq_len((length(set) - 1))) {
      rowset <- set[CH]:(set[CH + 1] - 1)
      rowset <- cell[rowset]
      pred_df <- pred[rowset]
      rownames(pred_df) <- rowset

      ## %######################################################%##
      #                                                          #
      ####          Prediction for different models           ####
      #                                                          #
      ## %######################################################%##

      #### gam models ####
      wm <- which(clss == "gam")
      if (length(wm) > 0) {
        wm <- names(wm)
        for (i in wm) {
          r <- pred[[!terra::is.factor(pred)]][[1]]
          r[!is.na(r)] <- NA

          # Test factor levels
          vfilter <- unseen_levels(pred_df, m[[i]]$xlevels)

          if (sum(vfilter) > 0) {
            v <- rep(0, nrow(pred_df))
            if (any(!vfilter)) {
              v[!vfilter] <-
                pred_fun(m[[i]], pred_df[!vfilter, ], "gam")
            }
            r[as.numeric(rownames(pred_df))] <- v
            rm(v)
          } else {
            r[as.numeric(rownames(pred_df))] <-
              pred_fun(m[[i]], pred_df, "gam")
          }

          model_c[[i]][rowset] <- r[rowset]
        }
      }

      #### graf models ####
      wm <- which(clss == "graf")
      if (length(wm) > 0) {
        na_mask <- (sum(is.na(pred)) > 1)
        wm <- names(wm)
        for (i in wm) {
          r <- pred[[!terra::is.factor(pred)]][[1]]
          r[!is.na(r)] <- NA
          r[as.numeric(rownames(pred_df))] <-
            pred_fun(m[[i]], pred_df[, names(m[[i]]$obsx)], "graf")
          if (length(m[[i]]$facs)) {
            r[(na_mask + is.na(r)) == 1] <- 0
          }
          model_c[[i]][rowset] <- r[rowset]
        }
      }

      #### glm models ####
      wm <- which(clss == "glm")
      if (length(wm) > 0) {
        wm <- names(wm)
        for (i in wm) {
          # Test factor levels
          vfilter <- unseen_levels(pred_df, m[[i]]$xlevels)

          if (sum(vfilter) > 0) {
            v <- rep(0, nrow(pred_df))
            if (any(!vfilter)) {
              v[!vfilter] <-
                pred_fun(m[[i]], pred_df[!vfilter, ], "glm")
            }
            r[as.numeric(rownames(pred_df))] <- v
            rm(v)
          } else {
            r[as.numeric(rownames(pred_df))] <-
              pred_fun(m[[i]], pred_df, "glm")
          }

          model_c[[i]][rowset] <- r[rowset]
        }
      }

      #### gbm models ####
      wm <- which(clss == "gbm")
      if (length(wm) > 0) {
        wm <- names(wm)
        for (i in wm) {
          r <- pred[[!terra::is.factor(pred)]][[1]]
          r[!is.na(r)] <- NA
          r[as.numeric(rownames(pred_df))] <-
            pred_fun(m[[i]], pred_df, "gbm")

          model_c[[i]][rowset] <- r[rowset]
        }
      }

      #### maxnet models ####
      wm <- which(clss == "maxnet")
      if (length(wm) > 0) {
        wm <- names(wm)
        for (i in wm) {
          r <- pred[[!terra::is.factor(pred)]][[1]]
          r[!is.na(r)] <- NA
          r[as.numeric(rownames(pred_df))] <-
            pred_fun(m[[i]], pred_df, "maxnet")
          model_c[[i]][rowset] <- r[rowset]
        }
      }

      #### nnet class ####
      wm <- which(clss == "nnet")
      if (length(wm) > 0) {
        wm <- names(wm)
        for (i in wm) {
          r <- pred[[!terra::is.factor(pred)]][[1]]
          r[!is.na(r)] <- NA

          # Test factor levels
          f <- m[[i]]$xlevels
          vfilter <- unseen_levels(pred_df, f)

          if (sum(vfilter) > 0) {
            v <- rep(0, nrow(pred_df))
            if (any(!vfilter)) {
              v[!vfilter] <-
                pred_fun(m[[i]], pred_df[!vfilter, ], "nnet")
            }
            r[as.numeric(rownames(pred_df))] <- v
            rm(v)
          } else {
            r[as.numeric(rownames(pred_df))] <-
              pred_fun(m[[i]], pred_df, "nnet")
          }

          if (length(f) > 0) {
            na_mask <- (sum(is.na(pred)) > 1)
            r[(na_mask + is.na(r)) == 1] <- 0
          }
          model_c[[i]][rowset] <- r[rowset]
        }
      }

      #### randomforest class ####
      wm <- which(clss == "randomforest")
      if (length(wm) > 0) {
        wm <- names(wm)
        for (i in wm) {
          r <- pred[[!terra::is.factor(pred)]][[1]]
          r[!is.na(r)] <- NA

          # Test factor levels
          f <-
            m[[i]]$forest$xlevels[sapply(m[[i]]$forest$xlevels, function(x) {
              class(x) == "character"
            })]
          vfilter <- unseen_levels(pred_df, f)

          if (sum(vfilter) > 0) {
            v <- rep(0, nrow(pred_df))
            if (any(!vfilter)) {
              v[!vfilter] <-
                pred_fun(
                  m[[i]],
                  pred_df[!vfilter, ] %>%
                    dplyr::mutate(dplyr::across(
                      .cols = names(f),
                      .fns = ~ droplevels(.)
                    )),
                  "randomforest"
                )
            }
            r[as.numeric(rownames(pred_df))] <- v
            rm(v)
          } else {
            r[as.numeric(rownames(pred_df))] <-
              pred_fun(m[[i]], pred_df, "randomforest")
          }

          model_c[[i]][rowset] <- r[rowset]
        }
      }

      #### ksvmj class ####
      wm <- which(clss == "ksvm")
      if (length(wm) > 0) {
        wm <- names(wm)
        for (i in wm) {
          r <- pred[[!terra::is.factor(pred)]][[1]]
          r[!is.na(r)] <- NA

          # Test factor levels
          f <- ksvm_levels(m[[i]], pred_df)
          vfilter <- unseen_levels(pred_df, f)

          # ksvm builds dummy variables from factor levels, so they must be
          # the same, and in the same order, as those used in model fitting
          svm_df <- pred_df[!vfilter, , drop = FALSE]
          for (ii in names(f)) {
            svm_df[[ii]] <- factor(as.character(svm_df[[ii]]), levels = f[[ii]])
          }

          v <- rep(0, nrow(pred_df))
          if (nrow(svm_df) > 0) {
            v[!vfilter] <- pred_fun(m[[i]], svm_df, "ksvm")
          }
          r[as.numeric(rownames(pred_df))] <- v
          rm(v, svm_df)
          model_c[[i]][rowset] <- r[rowset]
        }
      }

      #### domain class ####
      wm <- which(clss == "domain")
      if (length(wm) > 0) {
        wm <- names(wm)
        for (i in wm) {
          r <- pred[[!terra::is.factor(pred)]][[1]]
          r[!is.na(r)] <- NA
          r[as.numeric(rownames(pred_df))] <-
            pred_fun(m[[i]], pred_df, "domain")
          model_c[[i]][rowset] <- r[rowset]
        }
      }
    }

    rm(pred_df)

    df <- data.frame(
      alg = c(
        "gam",
        "graf",
        "glm",
        "gbm",
        "maxnet",
        "nnet",
        "randomforest",
        "ksvm",
        "domain"
      ),
      names = c("gam", "gau", "glm", "gbm", "max", "net", "raf", "svm", "dom")
    )

    names(model_c) <-
      dplyr::left_join(data.frame(alg = clss), df, by = "alg")[, 2]
    model_c <- mapply(
      function(x, n) {
        names(x) <- n
        x
      },
      model_c,
      names(model_c)
    )

    ## %######################################################%##
    #                                                          #
    ####                  Predict ensemble                  ####
    #                                                          #
    ## %######################################################%##
    if (!is.null(ensembles)) {
      model_c <- terra::rast(model_c) # stack individual models
      ens_perf <- ensembles[["performance"]] # get performance of ensembles
      ens_method <- ens_perf %>%
        dplyr::pull(model) %>%
        unique() # get ensemble methods
      single_model_perf <- lapply(ensembles[[1]], function(x) {
        # Get performance of individual model used for performing ensemble
        x[["performance"]]
      }) %>%
        dplyr::bind_rows()

      # Threshold and metric values for performing some ensembles
      if (any(ens_method %in% c("meanw", "meansup", "meanthr"))) {
        weight_data <- single_model_perf %>%
          dplyr::filter(threshold == ensembles$thr_metric[1]) %>%
          dplyr::select(model, thr_value, ensembles$thr_metric[2])
      }

      ensemble_c <- as.list(ens_method)
      names(ensemble_c) <- ensemble_c

      if (any("mean" == ens_method)) {
        ensemble_c[["mean"]] <- terra::app(model_c, fun = mean, cores = 1)
      }

      if (any("meanw" == ens_method)) {
        if (any(weight_data[[3]] == 0)) {
          weight_data[[3]][weight_data[[3]] == 0] <- 0.00000001
        }

        ensemble_c[["meanw"]] <- terra::weighted.mean(model_c, weight_data[[3]])
      }

      if (any("meansup" == ens_method)) {
        ensemble_c[["meansup"]] <-
          terra::app(
            model_c[[which(weight_data[[3]] >= mean(weight_data[[3]]))]],
            fun = mean,
            cores = 1
          )
      }

      if (any("meanthr" == ens_method)) {
        mf1 <- function(x, y) {
          terra::lapp(x, function(x) ifelse(x >= y, x, 0))
        }
        model_c2 <- mapply(mf1, model_c, weight_data[[2]], SIMPLIFY = FALSE) %>%
          terra::rast()
        ensemble_c[["meanthr"]] <- terra::app(model_c2, fun = mean, cores = 1)
        rm(model_c2)
      }

      if (any("median" == ens_method)) {
        ensemble_c[["median"]] <- terra::app(
          model_c,
          fun = stats::median,
          cores = 1
        )
      }

      ensemble_c <- mapply(
        function(x, y) {
          names(x) <- y
          x
        },
        ensemble_c,
        ens_method,
        SIMPLIFY = FALSE
      )

      model_c <- ensemble_c
      models <- split(
        ensembles[["performance"]],
        ensembles[["performance"]]$model
      )
      # split() sorts the methods, but thresholds are applied in prediction order.
      models <- lapply(models[names(model_c)], function(x) {
        x <- list(x)
        names(x) <- "performance"
        x
      })
      rm(ensembles)
      rm(ensemble_c)
    }

    ## %######################################################%##
    #                                                          #
    ####       Predict ensemble of small models (esm)       ####
    #                                                          #
    ## %######################################################%##

    if (!is.null(esm)) {
      model_c <- terra::rast(model_c) # stack individual models
      weight_data <- esm$esm_model %>%
        names() %>%
        as.numeric() # get performance of esm

      ensemble_c <-
        terra::app(model_c * weight_data, fun = sum, cores = 1)
      ensemble_c <- ensemble_c / sum(weight_data)
      names(ensemble_c) <- paste0("esm_", unique(names(model_c)))

      model_c <- list(ensemble_c)
      models <- list("performance" = esm["performance"])

      rm(esm)
      rm(ensemble_c)
    }

    ## %######################################################%##
    #                                                          #
    ####              Get binary predictions                ####
    #                                                          #
    ## %######################################################%##

    if (is.null(thr)) {
      return(model_c)
    } else {
      if (any("all" == thr)) {
        thr_df <- lapply(models, function(x) {
          x[["performance"]]
        })
      } else {
        thr_df <- lapply(models, function(x) {
          x[["performance"]] %>%
            dplyr::filter(threshold %in% thr)
        })
      }

      model_b <- list()

      for (i in 1:length(model_c)) {
        model_b[[i]] <-
          lapply(thr_df[[i]]$thr_value, function(x) {
            as.numeric(model_c[[i]] >= x)
          }) %>%
          terra::rast()
        # names(model_b[[i]]) <- names(thr_df[[i]]$thr_value)
        names(model_b[[i]]) <- thr_df[[i]]$threshold
      }

      names(model_b) <- names(model_c)

      # Return suitability values above thresholds
      if (con_thr) {
        for (i in 1:length(model_b)) {
          nms <- names(model_b[[i]])
          model_b[[i]] <- model_b[[i]] * model_c[[i]]
          names(model_b[[i]]) <- nms
        }
      }

      mf2 <- function(x, x2) {
        terra::rast(list(x, x2))
      }

      result <- mapply(mf2, model_c, model_b, SIMPLIFY = FALSE)
      if (grepl("esm_", names(model_c[[1]]))) {
        names(result) <- names(model_c[[1]])
      }
      for (f in 1:length(result)) {
        terra::crs(result[[f]]) <- terra::crs(pred)
      }

      return(result)
    }
  }


#' Predict one model for a data.frame of predictors
#'
#' @noRd
predict_rows <- function(newdata, model, algorithm, clamp, pred_type) {
  v <- switch(algorithm,
    gam = mgcv::predict.gam(model, newdata, type = "response"),
    graf = suppressWarnings(
      predict.graf(
        object = model,
        newdata = newdata,
        type = "response",
        CI = NULL
      )
    ),
    glm = stats::predict(model, newdata, type = "response"),
    gbm = suppressMessages(stats::predict(model, newdata, type = "response")),
    maxnet = predict_maxnet(
      object = model,
      newdata = newdata,
      clamp = clamp,
      type = pred_type
    ),
    nnet = stats::predict(model, newdata, type = "raw"),
    randomforest = stats::predict(model, newdata, type = "prob")[, 2],
    ksvm = kernlab::predict(model, newdata, type = "prob")[, 2],
    domain = map_env_dist(
      training_data = model$domain,
      projection_data = newdata,
      metric = "domain"
    )
  )
  as.vector(v)
}

#' Predict one model, splitting rows among the workers of a cluster if one is provided
#'
#' @noRd
predict_blocks <- function(model, newdata, algorithm, clamp, pred_type, cl = NULL) {
  n <- nrow(newdata)
  # Small datasets are not worth the cost of sending them to the workers
  if (is.null(cl) || n < 1000 * length(cl)) {
    return(predict_rows(newdata, model, algorithm, clamp, pred_type))
  }
  # More blocks than workers, so faster workers can take on more blocks
  nblock <- min(length(cl) * 4, floor(n / 250))
  id <- sort(rep_len(seq_len(nblock), n))
  blocks <- lapply(split(seq_len(n), id), function(x) newdata[x, , drop = FALSE])
  v <- parallel::clusterApplyLB(
    cl,
    blocks,
    predict_rows,
    model = model,
    algorithm = algorithm,
    clamp = clamp,
    pred_type = pred_type
  )
  unlist(v, use.names = FALSE)
}

#' Identify rows having, for any categorical predictor, levels not used in model fitting
#'
#' @param levels_list named list with the training levels of each categorical predictor
#' @noRd
unseen_levels <- function(newdata, levels_list) {
  unseen <- rep(FALSE, nrow(newdata))
  for (v in names(levels_list)) {
    unseen <- unseen | !(newdata[[v]] %in% levels_list[[v]])
  }
  unseen
}

#' Get the training levels of the categorical predictors of a ksvm model
#'
#' @noRd
ksvm_levels <- function(model, newdata) {
  lv <- attr(model, "xlevels")
  if (length(lv) > 0) {
    return(lv)
  }

  # Models fitted with older versions of flexsdm do not store the levels, so they
  # are inferred from the names of the dummy variables
  cols <- colnames(model@xmatrix[[1]])
  fac <- names(newdata)[sapply(newdata, is.factor)]
  found <- lapply(fac, function(x) {
    l <- levels(newdata[[x]])
    l[paste0(x, l) %in% cols]
  })
  names(found) <- fac
  found <- found[lengths(found) > 0]
  first_col <- sapply(names(found), function(x) {
    min(match(paste0(x, found[[x]]), cols))
  })
  found <- found[order(first_col)]

  # Except for the first factor, the reference level has no dummy variable. It is
  # assumed to be the first level without one
  for (j in seq_along(found)[-1]) {
    l <- levels(newdata[[names(found)[j]]])
    ref <- setdiff(l, found[[j]])
    if (length(ref) > 0) {
      found[[j]] <- c(ref[1], found[[j]])
    }
  }
  found
}

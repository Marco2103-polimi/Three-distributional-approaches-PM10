run_cfrk_cv <- function(cfg,
                        cv_dir = cfg$paths$outputs_cv_s30,
                        threshold = cfg$exceedance_threshold,
                        out_filename = "cfrk_prob_pred.rds") {
  cp <- cfg$cfrk_params
  n_fold <- cfg$cv_params$n_fold
  folds_path <- file.path(cv_dir, "folds_spatial.rds")
  if (!file.exists(folds_path)) {
    stop("Spatial CV folds not found: ", folds_path, ". Run generate_spatial_cv_splits(cfg) first.")
  }

  ensure_dir(cv_dir)
  baus_obj <- prepare_cfrk_baus_and_basis(cfg)
  folds <- readRDS(folds_path)
  d0_meta_path <- file.path(cfg$paths$trim_inputs, "D0_metadata.rds")
  n_workers <- min(as.integer(cfg$cv_workers), n_fold)
  cat(sprintf("=== Step 05 [CFRK thr=%.0f]: Parallel %d-fold Spatial CV on %d workers ===\n",
              as.numeric(threshold), n_fold, n_workers))
  t0 <- proc.time()[[3L]]

  proj_root <- cfg$project_root
  baus_rds_path <- cfg$paths$cfrk_baus_rds
  sh_area_path <- file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData")
  threshold <- as.numeric(threshold)

  worker_init <- function(proj_root, baus_rds_path, d0_meta_path, sh_area_path, cp) {
    suppressPackageStartupMessages({
      library(FRK)
      library(sf)
      library(sp)
      library(compositions)
      library(terra)
      library(exactextractr)
      library(methods)
    })
    source(file.path(proj_root, "R/utils/io_helpers.R"))
    source(file.path(proj_root, "R/models/cfrk/cfrk_core.R"))

    baus_env <- new.env(parent = globalenv())
    baus_env$baus_obj <- readRDS(baus_rds_path)
    baus_env$df_centraline <- readRDS(d0_meta_path)$df_centraline
    e_sh <- new.env(parent = emptyenv())
    load(sh_area_path, envir = e_sh)
    baus_env$comuni_utm <- sf::st_transform(e_sh$sh_area_north_geocoord, cp$crs_epsg)
    assign(".cfrk_worker_cache", baus_env, envir = .GlobalEnv)
    TRUE
  }

  worker_fold_fn <- function(ind, folds, cv_dir, cp, threshold, out_filename) {
    cache <- get(".cfrk_worker_cache", envir = .GlobalEnv)
    baus_obj <- cache$baus_obj
    df_centraline <- cache$df_centraline
    comuni_utm <- cache$comuni_utm

    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    ensure_dir(fold_dir)
    fold_data <- readRDS(file.path(fold_dir, "fold_data.rds"))

    data_spdf <- build_cfrk_station_compositions(
      df_obs = fold_data$df_obs_train_trim,
      df_centraline = df_centraline,
      threshold = threshold,
      zero_eps = cp$zero_eps,
      crs_epsg = cp$crs_epsg
    )

    comuni_test_utm <- comuni_utm[as.character(comuni_utm$id_area) %in% fold_data$test_ids_chr, , drop = FALSE]

    fit_res <- fit_predict_cfrk_single(
      data_spdf = data_spdf,
      GridBAUs = baus_obj$GridBAUs,
      basis = baus_obj$basis,
      comuni_utm = comuni_test_utm,
      n_em = cp$n_em,
      tol = cp$tol,
      obs_fs = cp$obs_fs,
      k_type = cp$k_type,
      crs_epsg = cp$crs_epsg,
      print_lik = FALSE
    )

    pred_df <- data.frame(
      id_area = fit_res$df_exc_prob$id_area,
      prob = fit_res$df_exc_prob$z,
      y1_mean = fit_res$df_exc_prob$y1_mean,
      y1_sd = fit_res$df_exc_prob$y1_sd,
      stringsAsFactors = FALSE
    )
    saveRDS(pred_df, file = file.path(fold_dir, out_filename))
    list(fold = ind, n_test_muni = nrow(pred_df), k_type = fit_res$k_type)
  }

  cl <- parallel::makePSOCKcluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  parallel::clusterCall(cl, worker_init, proj_root, baus_rds_path, d0_meta_path, sh_area_path, cp)
  fold_results <- parallel::parLapplyLB(
    cl,
    seq_len(n_fold),
    worker_fold_fn,
    folds = folds,
    cv_dir = cv_dir,
    cp = cp,
    threshold = threshold,
    out_filename = out_filename
  )

  missing_files <- vapply(seq_len(n_fold), function(ind) {
    !file.exists(file.path(cv_dir, paste0("fold", ind), out_filename))
  }, logical(1))
  if (any(missing_files)) {
    stop("CFRK CV failed for fold(s): ", paste(which(missing_files), collapse = ", "))
  }

  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf("[CFRK thr=%.0f] Completed %d-fold Spatial CV on %d workers in %.1fs.\n",
              threshold, n_fold, n_workers, elapsed))
  invisible(fold_results)
}

run_frechet_cv <- function(cfg, cv_dir = cfg$paths$outputs_cv_s30) {
  n_fold <- cfg$cv_params$n_fold
  folds_path <- file.path(cv_dir, "folds_spatial.rds")
  if (!file.exists(folds_path)) {
    stop("Spatial CV folds not found: ", folds_path, ". Run generate_spatial_cv_splits(cfg) first.")
  }

  frechet_cv_dir <- file.path(cfg$paths$outputs_extra_frechet, "cv")
  ensure_dir(frechet_cv_dir)

  folds <- readRDS(folds_path)
  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  eval_points_raw <- readRDS(file.path(cfg$paths$geometries, "EvalPoints_grid.rds"))

  dens_eval <- read.csv(file.path(cfg$paths$covariates, "density_northitaly_eval.csv"))$V1
  alt_eval  <- read.csv(file.path(cfg$paths$covariates, "altitude_northitaly_eval.csv"))$x
  X_eval <- build_covariate_matrix(dens_eval, alt_eval)

  eval_sf <- sf::st_as_sf(
    data.frame(x = eval_points_raw[, 1L], y = eval_points_raw[, 2L]),
    coords = c("x", "y"),
    crs = sf::st_crs(sh_area_north_geocoord)
  )

  vec_locs_id_comuni <- map_stations_to_municipalities(
    locs = d1_meta$locs,
    sh_area = sh_area_north_geocoord,
    lon_scale = cfg$lon_scale
  )

  locs_geo <- cbind(d1_meta$locs[, 1L] / cfg$lon_scale, d1_meta$locs[, 2L])
  xin_all <- as.matrix(cbind(locs_geo, d1_meta$X))
  station_codes <- as.character(d1_meta$df_centraline$air_quality_station_nat_code)
  obs_df <- d1_meta$df_observations_D1
  yin_raw_split <- split(obs_df$values_numeric, as.character(obs_df$air_quality_station_nat_code))
  yin_all <- unname(yin_raw_split[station_codes])

  # Precompute held-out municipal centroid features (xout) cleanly on master
  n_obs_rip <- d1_meta$n_obs_rip
  station_map <- rep(seq_along(n_obs_rip), times = n_obs_rip)
  fold_tasks <- lapply(seq_len(n_fold), function(ind) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    idxs_test_global <- read.csv(file.path(fold_dir, "glob_test_idxs.csv"))$x
    idxs_test_local <- unique(station_map[idxs_test_global])
    idxs_train_local <- setdiff(seq_len(nrow(xin_all)), idxs_test_local)

    id_comuni_test <- unique(vec_locs_id_comuni[idxs_test_local])
    test_muni_sf <- sh_area_north_geocoord[sh_area_north_geocoord$id_area %in% id_comuni_test, , drop = FALSE]
    centroids_sf <- suppressWarnings(sf::st_centroid(sf::st_geometry(test_muni_sf)))
    centroids_coords <- sf::st_coordinates(centroids_sf)
    nearest_idx <- sf::st_nearest_feature(centroids_sf, eval_sf)
    xout_test <- as.matrix(cbind(centroids_coords, as.matrix(X_eval[nearest_idx, , drop = FALSE])))

    list(
      fold = ind,
      idxs_train_local = idxs_train_local,
      xout_test = xout_test,
      id_area = as.character(test_muni_sf$id_area)
    )
  })

  n_workers <- min(as.integer(cfg$cv_workers), n_fold)
  cat(sprintf("=== Extra [Frechet]: Parallel %d-fold Spatial CV on %d workers ===\n", n_fold, n_workers))
  t0 <- proc.time()[[3L]]

  cl <- parallel::makePSOCKcluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function() {
    suppressPackageStartupMessages(library(frechet))
    TRUE
  })

  fold_status <- parallel::parLapplyLB(
    cl,
    fold_tasks,
    function(task, xin_mat, yin_list, out_root, cv_seed) {
      set.seed(cv_seed)
      res_fold <- frechet::GloDenReg(
        xin  = xin_mat[task$idxs_train_local, , drop = FALSE],
        yin  = yin_list[task$idxs_train_local],
        xout = task$xout_test
      )
      res_fold$id_area <- task$id_area
      out_file <- file.path(out_root, sprintf("result_frechet_fold_%d.rds", task$fold))
      saveRDS(res_fold, file = out_file)
      list(
        fold = task$fold,
        n_test = length(task$id_area),
        has_na = anyNA(res_fold[["qout"]])
      )
    },
    xin_mat = xin_all,
    yin_list = yin_all,
    out_root = frechet_cv_dir,
    cv_seed = cfg$cv_params$seed
  )

  missing <- vapply(seq_len(n_fold), function(ind) {
    !file.exists(file.path(frechet_cv_dir, sprintf("result_frechet_fold_%d.rds", ind)))
  }, logical(1))
  if (any(missing)) {
    stop("Frechet CV failed for fold(s): ", paste(which(missing), collapse = ", "))
  }
  na_folds <- vapply(fold_status, function(x) isTRUE(x$has_na), logical(1))
  if (any(na_folds)) {
    stop("Frechet CV produced NA quantiles in fold(s): ", paste(which(na_folds), collapse = ", "))
  }

  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf("[Frechet] Completed %d-fold Spatial CV on %d workers in %.1fs.\n", n_fold, n_workers, elapsed))
  invisible(fold_status)
}

match_area_to_point <- function(geo_nodes_sf, polygon) {
  sf::st_covers(x = polygon, y = geo_nodes_sf, sparse = TRUE)[[1]]
}

compute_rmse <- function(pred, obs) {
  sqrt(mean((pred - obs)^2))
}

compute_smape <- function(p_est, p_obs) {
  den <- (p_obs + p_est) / 2
  den[den == 0] <- 1e-12
  abs(p_est - p_obs) / den
}

compute_w2_distance <- function(q_est, q_emp, alphas) {
  sq_diff <- (q_est - q_emp)^2
  widths <- diff(alphas)
  mean_heights <- (head(sq_diff, -1L) + tail(sq_diff, -1L)) / 2
  sqrt(sum(mean_heights * widths))
}

map_stations_to_municipalities <- function(locs, sh_area, lon_scale = 5 / 7) {
  n_stations <- nrow(locs)
  df_locs <- data.frame(X1 = locs[, 1] / lon_scale, X2 = locs[, 2])
  locs_sf <- sf::st_as_sf(df_locs, coords = c("X1", "X2"), crs = 4326)
  if (!identical(sf::st_crs(locs_sf), sf::st_crs(sh_area))) {
    locs_sf <- sf::st_transform(locs_sf, sf::st_crs(sh_area))
  }

  hits <- sf::st_covers(x = sh_area$geometry, y = locs_sf, sparse = TRUE)
  vec_locs_id_comuni <- rep(NA_real_, n_stations)
  for (j in seq_len(nrow(sh_area))) {
    idx_hits <- hits[[j]]
    if (length(idx_hits) > 0L) {
      vec_locs_id_comuni[idx_hits] <- as.numeric(sh_area$id_area[j])
    }
  }
  if (anyNA(vec_locs_id_comuni)) {
    stop("Failed to map ", sum(is.na(vec_locs_id_comuni)), " station(s) to municipalities.")
  }
  vec_locs_id_comuni
}

generate_spatial_cv_splits <- function(cfg, out_cv_dir = cfg$paths$outputs_cv_s30) {
  ensure_dir(out_cv_dir)
  cp <- cfg$cv_params
  n_fold <- cp$n_fold

  folds_path <- file.path(out_cv_dir, "folds_spatial.rds")
  split_csvs <- c("locs_rip_train.csv", "y_train.csv", "X_rip_train.csv",
                  "y_test.csv", "locs_rip_test.csv", "glob_test_idxs.csv")
  all_expected <- c(
    folds_path,
    unlist(lapply(seq_len(n_fold), function(ind) {
      file.path(out_cv_dir, paste0("fold", ind), split_csvs)
    }), use.names = FALSE)
  )

  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  locs <- d1_meta$locs
  n_obs_rip <- d1_meta$n_obs_rip
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))

  vec_locs_id_comuni <- map_stations_to_municipalities(locs, sh_area_north_geocoord, cfg$lon_scale)

  cat(sprintf("=== Step 05 [CV]: Generating %d spatial block folds and train/test splits ===\n", n_fold))
  y_d1 <- read.csv(file.path(cfg$paths$d1_trimmed, "y.csv"))$x
  locs_rip_d1 <- as.matrix(read.csv(file.path(cfg$paths$d1_trimmed, "locs_rip.csv"))[, -1L, drop = FALSE])
  X_rip_d1 <- as.matrix(read.csv(file.path(cfg$paths$d1_trimmed, "X_rip.csv"))[, -1L, drop = FALSE])

  df_locs <- data.frame(X1 = locs[, 1] / cfg$lon_scale, X2 = locs[, 2])
  locs_sf <- sf::st_transform(
    sf::st_as_sf(df_locs, coords = c("X1", "X2"), crs = 4326),
    sf::st_crs(sh_area_north_geocoord)
  )
  sh_with_locs <- sf::st_filter(sh_area_north_geocoord, locs_sf)

  set.seed(cp$seed)
  res_cv <- spatialsample::spatial_block_cv(
    data = sh_with_locs,
    method = "random",
    n = cp$grid_n,
    v = n_fold
  )

  n_muni_locs <- nrow(sh_with_locs)
  folds <- lapply(seq_len(n_fold), function(ind) {
    train_idx <- res_cv$splits[[ind]]$in_id
    test_idx <- setdiff(seq_len(n_muni_locs), train_idx)
    as.numeric(sh_with_locs$id_area[test_idx])
  })
  saveRDS(folds, file = folds_path)

  station_to_obs <- split(seq_len(sum(n_obs_rip)), rep(seq_along(n_obs_rip), times = n_obs_rip))

  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(out_cv_dir, paste0("fold", ind))
    ensure_dir(fold_dir)

    test_ids <- folds[[ind]]
    idxs_test_global <- integer(0)
    for (test_id in test_ids) {
      test_index_loc <- which(vec_locs_id_comuni == test_id)
      test_index_glob <- unlist(station_to_obs[test_index_loc], use.names = FALSE)
      idxs_test_global <- c(idxs_test_global, test_index_glob)
    }

    test_loc <- locs_rip_d1[idxs_test_global, , drop = FALSE]
    test_data <- y_d1[idxs_test_global]
    train_data <- y_d1[-idxs_test_global]
    train_covs <- X_rip_d1[-idxs_test_global, , drop = FALSE]
    train_locs <- locs_rip_d1[-idxs_test_global, , drop = FALSE]

    write_csv_formatted(train_locs,       file.path(fold_dir, "locs_rip_train.csv"), digits = 16)
    write_csv_formatted(train_data,       file.path(fold_dir, "y_train.csv"),        digits = 16)
    write_csv_formatted(train_covs,       file.path(fold_dir, "X_rip_train.csv"),    digits = 16)
    write_csv_formatted(test_data,        file.path(fold_dir, "y_test.csv"),         digits = 16)
    write_csv_formatted(test_loc,         file.path(fold_dir, "locs_rip_test.csv"),  digits = 16)
    write_csv_formatted(idxs_test_global, file.path(fold_dir, "glob_test_idxs.csv"), digits = 16)
  }

  cat(sprintf("Generated %d spatial CV folds (%d test municipalities total).\n",
              n_fold, length(unique(vec_locs_id_comuni))))
  invisible(list(folds = folds, vec_locs_id_comuni = vec_locs_id_comuni))
}

compute_muni_crps_from_quantiles <- function(df_quantiles,
                                             cv_dir,
                                             n_fold,
                                             n_obs_rip,
                                             vec_locs_id_comuni,
                                             y_scale = 10) {
  station_map <- rep(seq_along(n_obs_rip), times = n_obs_rip)
  crps_parts <- vector("list", n_fold)

  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    y_test_fold <- read.csv(file.path(fold_dir, "y_test.csv"))$x * y_scale
    idxs_test_global <- read.csv(file.path(fold_dir, "glob_test_idxs.csv"))$x
    muni_ids_test <- as.character(vec_locs_id_comuni[station_map[idxs_test_global]])

    df_q_fold <- df_quantiles[df_quantiles$fold == ind, , drop = FALSE]
    id_comuni_test <- unique(df_q_fold$id_area)
    crps_fold <- numeric(length(id_comuni_test))

    for (i in seq_along(id_comuni_test)) {
      id_i <- id_comuni_test[i]
      df_q_i <- df_q_fold[df_q_fold$id_area == id_i, , drop = FALSE]
      q_vec <- df_q_i$q_est[order(df_q_i$alpha_level)]
      emp_data <- y_test_fold[muni_ids_test == id_i]

      dat_mat <- matrix(q_vec, nrow = length(emp_data), ncol = length(q_vec), byrow = TRUE)
      crps_fold[i] <- mean(
        scoringRules::crps_sample(y = emp_data, dat = dat_mat, method = "edf"),
        na.rm = TRUE
      )
    }

    crps_parts[[ind]] <- data.frame(
      id_area = id_comuni_test,
      fold = as.integer(ind),
      CRPS = crps_fold,
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, crps_parts)
}
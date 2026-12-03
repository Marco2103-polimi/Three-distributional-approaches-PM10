predict_empirical_knn <- function(id_comune,
                                  K,
                                  sh_area,
                                  locs_geo_sf,
                                  yin_list,
                                  alphas_grid,
                                  train_station_idxs,
                                  threshold = 50) {
  idx_muni <- which(as.character(sh_area$id_area) == as.character(id_comune))
  if (length(idx_muni) != 1L) {
    stop("id_comune not found or not unique in sh_area: ", id_comune)
  }

  muni_centroid <- suppressWarnings(sf::st_centroid(sf::st_geometry(sh_area[idx_muni, ])))
  dists <- as.numeric(sf::st_distance(muni_centroid, locs_geo_sf[train_station_idxs, ]))
  k_eff <- min(as.integer(K), length(train_station_idxs))
  nearest_local <- order(dists)[seq_len(k_eff)]
  nearest_stations <- train_station_idxs[nearest_local]

  pooled_data <- unlist(yin_list[nearest_stations], use.names = FALSE)
  list(
    id_area      = as.character(id_comune),
    station_idxs = nearest_stations,
    prob_est     = mean(pooled_data > threshold),
    quantiles    = as.numeric(stats::quantile(pooled_data, probs = alphas_grid, names = FALSE))
  )
}

run_and_evaluate_empirical_cv <- function(cfg,
                                          cv_dir = cfg$paths$outputs_cv_s30,
                                          fig_dir = cfg$paths$paper_figures_main) {
  cat(sprintf("=== Extra [Empirical K=%d]: Running and evaluating 30-fold Spatial CV ===\n",
              cfg$empirical_params$K))
  ensure_dir(cv_dir)
  ensure_dir(fig_dir)
  emp_cv_dir <- file.path(cfg$paths$outputs_extra_empirical, "cv")
  ensure_dir(emp_cv_dir)

  n_fold <- cfg$cv_params$n_fold
  k_nn <- cfg$empirical_params$K
  alphas <- cfg$mqsr_alphas
  thr_orig <- cfg$exceedance_threshold
  thr_scaled <- thr_orig / cfg$y_scale
  idx95 <- which(abs(alphas - cfg$target_quantile) < 1e-9)

  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  n_obs_rip <- d1_meta$n_obs_rip
  station_map <- rep(seq_along(n_obs_rip), times = n_obs_rip)
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  vec_locs_id_comuni <- map_stations_to_municipalities(d1_meta$locs, sh_area_north_geocoord, cfg$lon_scale)

  locs_geo <- cbind(d1_meta$locs[, 1L] / cfg$lon_scale, d1_meta$locs[, 2L])
  locs_geo_sf <- sf::st_as_sf(
    data.frame(lon = locs_geo[, 1L], lat = locs_geo[, 2L]),
    coords = c("lon", "lat"),
    crs = sf::st_crs(sh_area_north_geocoord)
  )

  station_codes <- as.character(d1_meta$df_centraline$air_quality_station_nat_code)
  obs_df <- d1_meta$df_observations_D1
  yin_raw_split <- split(obs_df$values_numeric, as.character(obs_df$air_quality_station_nat_code))
  yin_list <- unname(yin_raw_split[station_codes])
  n_stations <- length(station_codes)

  cv_err_prob_list <- vector("list", n_fold)
  quantiles_list <- list()
  wass_err_list <- vector("list", n_fold)
  q95_rows <- vector("list", n_fold)

  for (ind in seq_len(n_fold)) {
    shared_fold_dir <- file.path(cv_dir, paste0("fold", ind))
    idxs_test_global <- read.csv(file.path(shared_fold_dir, "glob_test_idxs.csv"))$x
    y_test_fold <- read.csv(file.path(shared_fold_dir, "y_test.csv"))$x
    y_test_orig <- y_test_fold * cfg$y_scale

    idxs_test_local <- unique(station_map[idxs_test_global])
    idxs_train_local <- setdiff(seq_len(n_stations), idxs_test_local)
    muni_ids_test <- as.character(vec_locs_id_comuni[station_map[idxs_test_global]])

    df_test_scaled <- data.frame(val = y_test_fold, id_area = muni_ids_test, stringsAsFactors = FALSE)
    df_emp <- stats::aggregate(
      val ~ id_area,
      data = df_test_scaled,
      FUN = function(x) sum(x > thr_scaled) / length(x)
    )
    colnames(df_emp) <- c("id_area", "prob_emp")

    id_comuni_test <- df_emp$id_area
    probs_est <- numeric(length(id_comuni_test))
    wass_errors <- numeric(length(id_comuni_test))
    q95_est_fold <- numeric(length(id_comuni_test))
    q95_emp_fold <- numeric(length(id_comuni_test))

    for (i in seq_along(id_comuni_test)) {
      id_i <- id_comuni_test[i]
      pred_emp <- predict_empirical_knn(
        id_comune = id_i,
        K = k_nn,
        sh_area = sh_area_north_geocoord,
        locs_geo_sf = locs_geo_sf,
        yin_list = yin_list,
        alphas_grid = alphas,
        train_station_idxs = idxs_train_local,
        threshold = thr_orig
      )

      probs_est[i] <- pred_emp$prob_est
      emp_data <- y_test_orig[muni_ids_test == id_i]
      quantile_seq_test <- stats::quantile(emp_data, probs = alphas, names = FALSE)

      wass_errors[i] <- compute_w2_distance(pred_emp$quantiles, quantile_seq_test, alphas)
      q95_est_fold[i] <- pred_emp$quantiles[idx95]
      q95_emp_fold[i] <- quantile_seq_test[idx95]

      quantiles_list[[length(quantiles_list) + 1L]] <- data.frame(
        id_area = id_i,
        fold = as.integer(ind),
        alpha_level = alphas,
        q_est = pred_emp$quantiles,
        q_emp = quantile_seq_test,
        stringsAsFactors = FALSE
      )
    }

    df_compare <- data.frame(
      id_area  = id_comuni_test,
      prob_est = probs_est,
      prob_emp = df_emp$prob_emp,
      error    = abs(probs_est - df_emp$prob_emp),
      fold     = as.integer(ind),
      stringsAsFactors = FALSE
    )
    cv_err_prob_list[[ind]] <- df_compare

    wass_err_list[[ind]] <- data.frame(
      id_area = id_comuni_test,
      W2_dist = wass_errors,
      fold = as.integer(ind),
      stringsAsFactors = FALSE
    )

    q95_rows[[ind]] <- data.frame(
      id_area = id_comuni_test,
      fold = as.integer(ind),
      q95_est = q95_est_fold,
      q95_emp = q95_emp_fold,
      stringsAsFactors = FALSE
    )
  }

  df_emp_prob <- do.call(rbind, cv_err_prob_list)
  rownames(df_emp_prob) <- NULL
  df_emp_quant <- do.call(rbind, quantiles_list)
  df_emp_wass <- do.call(rbind, wass_err_list)
  df_emp_q95 <- do.call(rbind, q95_rows)

  df_emp_crps <- compute_muni_crps_from_quantiles(
    df_quantiles = df_emp_quant,
    cv_dir = cv_dir,
    n_fold = n_fold,
    n_obs_rip = n_obs_rip,
    vec_locs_id_comuni = vec_locs_id_comuni,
    y_scale = cfg$y_scale
  )

  saveRDS(df_emp_prob,  file = file.path(emp_cv_dir, "empirical_exc_prob_err_all_folds.rds"))
  saveRDS(df_emp_quant, file = file.path(emp_cv_dir, "empirical_quantiles_all_folds.rds"))
  saveRDS(df_emp_wass,  file = file.path(emp_cv_dir, "empirical_wass_errors_all_folds.rds"))
  saveRDS(df_emp_crps,  file = file.path(emp_cv_dir, "empirical_crps_errors_all_folds.rds"))

  fold_mae_p   <- vapply(split(df_emp_prob, df_emp_prob$fold), function(d) mean(d$error), numeric(1))
  fold_rmse_p  <- vapply(split(df_emp_prob, df_emp_prob$fold), function(d) compute_rmse(d$prob_est, d$prob_emp), numeric(1))
  fold_smape_p <- vapply(split(df_emp_prob, df_emp_prob$fold), function(d) mean(compute_smape(d$prob_est, d$prob_emp)), numeric(1))
  fold_rmse_q95 <- vapply(split(df_emp_q95, df_emp_q95$fold), function(d) compute_rmse(d$q95_est, d$q95_emp), numeric(1))
  fold_w2      <- vapply(split(df_emp_wass, df_emp_wass$fold), function(d) mean(d$W2_dist), numeric(1))
  fold_crps    <- vapply(split(df_emp_crps, df_emp_crps$fold), function(d) mean(d$CRPS), numeric(1))

  fold_metrics_df <- data.frame(
    fold     = seq_len(n_fold),
    RMSE_p   = unname(fold_rmse_p),
    RMSE_q95 = unname(fold_rmse_q95),
    W2       = unname(fold_w2),
    CRPS     = unname(fold_crps),
    MAE_p    = unname(fold_mae_p),
    SMAPE_p  = unname(fold_smape_p),
    stringsAsFactors = FALSE
  )
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_Empirical.rds"))
  saveRDS(fold_metrics_df, file = file.path(emp_cv_dir, "fold_metrics_Empirical.rds"))

  summary_df <- data.frame(
    method = "Empirical",
    mean_fold_MAE_p    = mean(fold_mae_p),
    mean_fold_RMSE_p   = mean(fold_rmse_p),
    mean_fold_SMAPE_p  = mean(fold_smape_p),
    mean_fold_RMSE_q95 = mean(fold_rmse_q95),
    mean_fold_W2       = mean(fold_w2),
    mean_fold_CRPS     = mean(fold_crps),
    stringsAsFactors = FALSE
  )
  write.csv(summary_df, file = file.path(cv_dir, "empirical_cv_summary_metrics.csv"), row.names = FALSE)
  write.csv(summary_df, file = file.path(emp_cv_dir, "empirical_cv_summary_metrics.csv"), row.names = FALSE)

  update_cv_boxplots_2x2(cv_dir = cv_dir, fig_dir = fig_dir)

  cat(sprintf(
    "[Empirical] CV evaluation complete: mean_RMSE_p=%.6f, mean_RMSE_q95=%.4f, mean_W2=%.4f, mean_CRPS=%.4f.\n",
    summary_df$mean_fold_RMSE_p, summary_df$mean_fold_RMSE_q95,
    summary_df$mean_fold_W2, summary_df$mean_fold_CRPS
  ))
  invisible(summary_df)
}

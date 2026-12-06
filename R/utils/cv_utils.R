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

  d0_meta <- readRDS(file.path(cfg$paths$trim_inputs, "D0_metadata.rds"))
  locs <- d0_meta$locs
  n_obs_rip <- d0_meta$n_obs_rip
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))

  vec_locs_id_comuni <- map_stations_to_municipalities(locs, sh_area_north_geocoord, cfg$lon_scale)

  cat(sprintf("=== Step 05 [CV]: Generating %d spatial block folds on D0 ===\n", n_fold))
  y_d0 <- read.csv(file.path(cfg$paths$trim_inputs, "y.csv"))$x
  locs_rip_d0 <- as.matrix(read.csv(file.path(cfg$paths$trim_inputs, "locs_rip.csv"))[, -1L, drop = FALSE])
  X_rip_d0 <- as.matrix(read.csv(file.path(cfg$paths$trim_inputs, "X_rip.csv"))[, -1L, drop = FALSE])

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
    idxs_test_global <- unlist(
      station_to_obs[which(vec_locs_id_comuni %in% test_ids)],
      use.names = FALSE
    )

    write_csv_formatted(locs_rip_d0[-idxs_test_global, , drop = FALSE], file.path(fold_dir, "locs_rip_train_d0.csv"), digits = 16)
    write_csv_formatted(y_d0[-idxs_test_global],                       file.path(fold_dir, "y_train_d0.csv"),        digits = 16)
    write_csv_formatted(X_rip_d0[-idxs_test_global, , drop = FALSE],    file.path(fold_dir, "X_rip_train_d0.csv"),    digits = 16)
  }

  cat(sprintf("Generated %d spatial CV folds on D0 (%d test municipalities total).\n",
              n_fold, length(unique(vec_locs_id_comuni))))
  invisible(list(folds = folds, vec_locs_id_comuni = vec_locs_id_comuni))
}

run_trimming_cv <- function(cfg, cv_dir = cfg$paths$outputs_cv_s30) {
  n_fold <- as.integer(cfg$cv_params$n_fold)
  cat(sprintf("=== Step 05 [Trimming]: Running per-fold D0 quantile trimming (%d folds) ===\n", n_fold))

  jobs_list <- lapply(seq_len(n_fold), function(ind) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    list(
      tag = sprintf("fold%02d", ind),
      args_named = c(
        "mesh-dir" = cfg$paths$mesh_dir,
        "y"        = file.path(fold_dir, "y_train_d0.csv"),
        "locs"     = file.path(fold_dir, "locs_rip_train_d0.csv"),
        "X"        = file.path(fold_dir, "X_rip_train_d0.csv"),
        "out-dir"  = fold_dir
      ),
      expected_outputs = file.path(fold_dir, c("f_1.csv", "beta_1.csv", "f_99.csv", "beta_99.csv"))
    )
  })

  run_cpp_parallel_jobs(
    cfg = cfg,
    binary_name = "mqsr_trimming",
    jobs_list = jobs_list,
    n_workers = cfg$cv_workers,
    log_prefix = "trim_cv",
    skip_existing = isTRUE(cfg$use_cache)
  )
}

build_cv_trimmed_fold_datasets <- function(cfg, cv_dir = cfg$paths$outputs_cv_s30) {
  cat("=== Step 05 [Trimming]: Building out-of-sample trimmed train/test datasets ===\n")
  n_fold <- as.integer(cfg$cv_params$n_fold)
  folds <- readRDS(file.path(cv_dir, "folds_spatial.rds"))

  d0_meta <- readRDS(file.path(cfg$paths$trim_inputs, "D0_metadata.rds"))
  df_obs_d0 <- d0_meta$df_observations_D0
  locs <- d0_meta$locs
  X_st <- d0_meta$X
  X_eval <- d0_meta$X_eval
  n_st <- nrow(locs)
  station_codes <- as.character(d0_meta$df_centraline$air_quality_station_nat_code)

  mesh <- readRDS(file.path(cfg$paths$geometries, "mesh_canotto_inla/mesh.RData"))
  FEMbasis <- fdaPDE::create.FEM.basis(mesh)
  eval_points_scaled <- readRDS(file.path(cfg$paths$geometries, "EvalPoints_grid.rds"))
  eval_points_scaled[, 1L] <- eval_points_scaled[, 1L] * cfg$lon_scale

  df_nodes_areas <- readRDS(file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds"))
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  sh_area_north_geocoord$id_area <- as.character(sh_area_north_geocoord$id_area)
  sh_ids <- sh_area_north_geocoord$id_area

  unique_eval_ids <- as.character(unique(df_nodes_areas$id_area))
  counts_area <- as.vector(table(df_nodes_areas$id_area)[unique_eval_ids])
  idx_sh_match <- match(sh_ids, unique_eval_ids)
  if (anyNA(idx_sh_match)) {
    stop("Missing municipal EvalPoints mapping for ", sum(is.na(idx_sh_match)), " municipalities.")
  }

  muni_of_station <- as.character(map_stations_to_municipalities(locs, sh_area_north_geocoord, cfg$lon_scale))
  obs_by_station_d0 <- split(df_obs_d0, as.character(df_obs_d0$air_quality_station_nat_code))[station_codes]

  eval_trim_surface <- function(fold_dir, alpha_int, target_locs, target_X) {
    f_vec <- read.csv(file.path(fold_dir, paste0("f_", alpha_int, ".csv")), header = FALSE)$V1
    b_vec <- suppressWarnings(
      read.csv(file.path(fold_dir, paste0("beta_", alpha_int, ".csv")), header = FALSE)$V1
    )
    f_at_locs <- as.vector(fdaPDE::eval.FEM(fdaPDE::FEM(coeff = f_vec, FEMbasis = FEMbasis), locations = target_locs))
    (f_at_locs + as.vector(target_X %*% b_vec)) * cfg$y_scale
  }

  pct_rem_train <- numeric(n_fold)
  pct_rem_test <- numeric(n_fold)

  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))

    q1_st <- eval_trim_surface(fold_dir, 1L, locs, X_st)
    q99_st <- eval_trim_surface(fold_dir, 99L, locs, X_st)
    q1_eval <- eval_trim_surface(fold_dir, 1L, eval_points_scaled, X_eval)
    q99_eval <- eval_trim_surface(fold_dir, 99L, eval_points_scaled, X_eval)

    mat_eval <- rowsum(cbind(q1_eval, q99_eval), group = df_nodes_areas$id_area, reorder = FALSE)
    mat_eval <- mat_eval[unique_eval_ids, , drop = FALSE] / counts_area
    muni_targets <- data.frame(
      id_area = sh_ids,
      Q1      = unname(mat_eval[idx_sh_match, 1L]),
      Q99     = unname(mat_eval[idx_sh_match, 2L]),
      stringsAsFactors = FALSE
    )

    test_ids_chr <- as.character(folds[[ind]])
    test_station_idxs <- which(muni_of_station %in% test_ids_chr)
    train_station_idxs <- which(!(muni_of_station %in% test_ids_chr))

    obs_trim_list <- vector("list", n_st)
    n_rem_st <- integer(n_st)
    n_tot_st <- integer(n_st)
    for (s in seq_len(n_st)) {
      df_s <- obs_by_station_d0[[s]]
      n_tot_st[s] <- nrow(df_s)
      keep <- df_s$values_numeric >= q1_st[s] & df_s$values_numeric <= q99_st[s]
      df_s_trim <- df_s[keep, , drop = FALSE]
      n_rem_st[s] <- n_tot_st[s] - nrow(df_s_trim)
      obs_trim_list[[s]] <- df_s_trim
      if (nrow(df_s_trim) < 10L) {
        stop("Station ", station_codes[s], " in fold ", ind, " has <10 trimmed obs (", nrow(df_s_trim), ").")
      }
    }

    train_obs_list <- obs_trim_list[train_station_idxs]
    df_obs_train_trim <- do.call(rbind, train_obs_list)
    df_obs_test_trim <- do.call(rbind, obs_trim_list[test_station_idxs])
    rownames(df_obs_train_trim) <- NULL
    rownames(df_obs_test_trim) <- NULL

    n_obs_train <- vapply(train_obs_list, nrow, integer(1))
    y_train_scaled <- unlist(lapply(train_obs_list, function(d) d$values_numeric), use.names = FALSE) / cfg$y_scale
    locs_rip_train <- locs[rep(train_station_idxs, times = n_obs_train), , drop = FALSE]
    X_rip_train <- expand_covariates_by_station(X_st[train_station_idxs, , drop = FALSE], n_obs_train)

    write_csv_formatted(locs_rip_train, file.path(fold_dir, "locs_rip_train.csv"), digits = 16)
    write_csv_formatted(y_train_scaled, file.path(fold_dir, "y_train.csv"),        digits = 16)
    write_csv_formatted(X_rip_train,    file.path(fold_dir, "X_rip_train.csv"),    digits = 16)

    n_tot_tr <- sum(n_tot_st[train_station_idxs])
    n_rem_tr <- sum(n_rem_st[train_station_idxs])
    n_tot_te <- sum(n_tot_st[test_station_idxs])
    n_rem_te <- sum(n_rem_st[test_station_idxs])
    pct_rem_train[ind] <- 100 * n_rem_tr / n_tot_tr
    pct_rem_test[ind] <- 100 * n_rem_te / n_tot_te

    fold_data <- list(
      fold               = as.integer(ind),
      df_obs_train_trim  = df_obs_train_trim,
      df_obs_test_trim   = df_obs_test_trim,
      df_q1_st           = data.frame(sol = q1_st,  x = locs[, 1L], y = locs[, 2L], nat_code = station_codes, stringsAsFactors = FALSE),
      df_q99_st          = data.frame(sol = q99_st, x = locs[, 1L], y = locs[, 2L], nat_code = station_codes, stringsAsFactors = FALSE),
      muni_targets       = muni_targets,
      test_ids_chr       = test_ids_chr,
      train_station_idxs = train_station_idxs,
      test_station_idxs  = test_station_idxs,
      muni_of_station    = muni_of_station,
      station_codes      = station_codes,
      n_removed_train    = n_rem_tr,
      n_removed_test     = n_rem_te,
      n_total_train_d0   = n_tot_tr,
      n_total_test_d0    = n_tot_te
    )
    saveRDS(fold_data, file = file.path(fold_dir, "fold_data.rds"))
  }

  trim_stats <- data.frame(
    fold = seq_len(n_fold),
    pct_removed_train = pct_rem_train,
    pct_removed_test  = pct_rem_test,
    stringsAsFactors  = FALSE
  )
  write.csv(trim_stats, file = file.path(cv_dir, "cv_trimming_summary.csv"), row.names = FALSE)
  cat(sprintf("Built 30 nested-trimmed CV folds (mean trimmed: train=%.2f%%, test=%.2f%%).\n",
              mean(pct_rem_train), mean(pct_rem_test)))
  invisible(trim_stats)
}

compute_cv_emp_probs <- function(fold_data, threshold) {
  df_test <- fold_data$df_obs_test_trim
  st_muni <- fold_data$muni_of_station[match(as.character(df_test$air_quality_station_nat_code), fold_data$station_codes)]
  agg_df <- stats::aggregate(
    val ~ id_area,
    data = data.frame(val = df_test$values_numeric, id_area = st_muni, stringsAsFactors = FALSE),
    FUN = function(x) sum(x > threshold) / length(x)
  )
  colnames(agg_df) <- c("id_area", "prob_emp")
  agg_df
}

compute_muni_crps_from_quantiles <- function(df_quantiles,
                                             cv_dir,
                                             n_fold,
                                             n_obs_rip = NULL,
                                             vec_locs_id_comuni = NULL,
                                             y_scale = 10) {
  crps_parts <- vector("list", n_fold)

  for (ind in seq_len(n_fold)) {
    fold_data <- readRDS(file.path(cv_dir, paste0("fold", ind), "fold_data.rds"))
    df_test <- fold_data$df_obs_test_trim
    muni_ids_test <- fold_data$muni_of_station[match(as.character(df_test$air_quality_station_nat_code), fold_data$station_codes)]

    df_q_fold <- df_quantiles[df_quantiles$fold == ind, , drop = FALSE]
    id_comuni_test <- unique(as.character(df_q_fold$id_area))
    crps_fold <- numeric(length(id_comuni_test))

    for (i in seq_along(id_comuni_test)) {
      id_i <- id_comuni_test[i]
      df_q_i <- df_q_fold[df_q_fold$id_area == id_i, , drop = FALSE]
      q_vec <- df_q_i$q_est[order(df_q_i$alpha_level)]
      emp_data <- df_test$values_numeric[muni_ids_test == id_i]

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

evaluate_frechet_cv <- function(cfg,
                                cv_dir = cfg$paths$outputs_cv_s30,
                                fig_dir = cfg$paths$paper_figures_main) {
  cat("=== Extra [Frechet]: Evaluating 30-fold CV out-of-sample predictions ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir)
  frechet_cv_dir <- file.path(cfg$paths$outputs_extra_frechet, "cv")
  ensure_dir(frechet_cv_dir)

  n_fold <- cfg$cv_params$n_fold
  alphas <- cfg$mqsr_alphas
  thr_orig <- cfg$exceedance_threshold
  thr_scaled <- thr_orig / cfg$y_scale
  idx95 <- which(abs(alphas - cfg$target_quantile) < 1e-9)

  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  n_obs_rip <- d1_meta$n_obs_rip
  station_map <- rep(seq_along(n_obs_rip), times = n_obs_rip)
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  vec_locs_id_comuni <- map_stations_to_municipalities(d1_meta$locs, sh_area_north_geocoord, cfg$lon_scale)

  cv_err_prob_list <- vector("list", n_fold)
  quantiles_list <- list()
  wass_err_list <- vector("list", n_fold)
  q95_rows <- vector("list", n_fold)

  for (ind in seq_len(n_fold)) {
    shared_fold_dir <- file.path(cv_dir, paste0("fold", ind))
    fr_path <- file.path(frechet_cv_dir, sprintf("result_frechet_fold_%d.rds", ind))
    if (!file.exists(fr_path)) {
      stop("Missing Frechet CV fold result: ", fr_path)
    }

    res_fold <- readRDS(fr_path)
    qout_fr <- res_fold[["qout"]]
    alphas_grid_fr <- seq(0, 1, length.out = ncol(qout_fr))
    ids_fr <- as.character(res_fold$id_area)

    probs_fr <- apply(qout_fr, 1L, function(q_vec) {
      prob_sforamento_at_point(
        threshold = thr_orig,
        quantiles_at_point = q_vec,
        alphas = alphas_grid_fr
      )
    })
    df_est <- data.frame(
      id_area = ids_fr,
      prob_est = as.numeric(probs_fr),
      stringsAsFactors = FALSE
    )

    idxs_test_global <- read.csv(file.path(shared_fold_dir, "glob_test_idxs.csv"))$x
    y_test_fold <- read.csv(file.path(shared_fold_dir, "y_test.csv"))$x
    y_test_orig <- y_test_fold * cfg$y_scale
    muni_ids_test <- as.character(vec_locs_id_comuni[station_map[idxs_test_global]])

    df_test_scaled <- data.frame(val = y_test_fold, id_area = muni_ids_test, stringsAsFactors = FALSE)
    df_emp <- stats::aggregate(
      val ~ id_area,
      data = df_test_scaled,
      FUN = function(x) sum(x > thr_scaled) / length(x)
    )
    colnames(df_emp) <- c("id_area", "prob_emp")

    df_compare <- merge(df_est, df_emp, by = "id_area", all = FALSE)
    df_compare$error <- abs(df_compare$prob_est - df_compare$prob_emp)
    df_compare$fold <- as.integer(ind)
    cv_err_prob_list[[ind]] <- df_compare

    id_comuni_test <- df_emp$id_area
    wass_errors <- numeric(length(id_comuni_test))
    q95_est_fold <- numeric(length(id_comuni_test))
    q95_emp_fold <- numeric(length(id_comuni_test))

    for (i in seq_along(id_comuni_test)) {
      id_i <- id_comuni_test[i]
      row_fr <- match(id_i, ids_fr)
      quantile_seq_est <- stats::approx(
        x = alphas_grid_fr,
        y = qout_fr[row_fr, ],
        xout = alphas
      )$y

      emp_data <- y_test_orig[muni_ids_test == id_i]
      quantile_seq_test <- stats::quantile(emp_data, probs = alphas, names = FALSE)

      wass_errors[i] <- compute_w2_distance(quantile_seq_est, quantile_seq_test, alphas)
      q95_est_fold[i] <- quantile_seq_est[idx95]
      q95_emp_fold[i] <- quantile_seq_test[idx95]

      quantiles_list[[length(quantiles_list) + 1L]] <- data.frame(
        id_area = id_i,
        fold = as.integer(ind),
        alpha_level = alphas,
        q_est = quantile_seq_est,
        q_emp = quantile_seq_test,
        stringsAsFactors = FALSE
      )
    }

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

  df_fr_prob <- do.call(rbind, cv_err_prob_list)
  rownames(df_fr_prob) <- NULL
  df_fr_quant <- do.call(rbind, quantiles_list)
  df_fr_wass <- do.call(rbind, wass_err_list)
  df_fr_q95 <- do.call(rbind, q95_rows)

  df_fr_crps <- compute_muni_crps_from_quantiles(
    df_quantiles = df_fr_quant,
    cv_dir = cv_dir,
    n_fold = n_fold,
    n_obs_rip = n_obs_rip,
    vec_locs_id_comuni = vec_locs_id_comuni,
    y_scale = cfg$y_scale
  )

  saveRDS(df_fr_prob,  file = file.path(frechet_cv_dir, "frechet_exc_prob_err_all_folds.rds"))
  saveRDS(df_fr_quant, file = file.path(frechet_cv_dir, "frechet_quantiles_all_folds.rds"))
  saveRDS(df_fr_wass,  file = file.path(frechet_cv_dir, "frechet_wass_errors_all_folds.rds"))
  saveRDS(df_fr_crps,  file = file.path(frechet_cv_dir, "frechet_crps_errors_all_folds.rds"))

  fold_mae_p   <- vapply(split(df_fr_prob, df_fr_prob$fold), function(d) mean(d$error), numeric(1))
  fold_rmse_p  <- vapply(split(df_fr_prob, df_fr_prob$fold), function(d) compute_rmse(d$prob_est, d$prob_emp), numeric(1))
  fold_smape_p <- vapply(split(df_fr_prob, df_fr_prob$fold), function(d) mean(compute_smape(d$prob_est, d$prob_emp)), numeric(1))
  fold_rmse_q95 <- vapply(split(df_fr_q95, df_fr_q95$fold), function(d) compute_rmse(d$q95_est, d$q95_emp), numeric(1))
  fold_w2      <- vapply(split(df_fr_wass, df_fr_wass$fold), function(d) mean(d$W2_dist), numeric(1))
  fold_crps    <- vapply(split(df_fr_crps, df_fr_crps$fold), function(d) mean(d$CRPS), numeric(1))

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
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_Frechet.rds"))
  saveRDS(fold_metrics_df, file = file.path(frechet_cv_dir, "fold_metrics_Frechet.rds"))

  summary_df <- data.frame(
    method = "Frechet",
    mean_fold_MAE_p    = mean(fold_mae_p),
    mean_fold_RMSE_p   = mean(fold_rmse_p),
    mean_fold_SMAPE_p  = mean(fold_smape_p),
    mean_fold_RMSE_q95 = mean(fold_rmse_q95),
    mean_fold_W2       = mean(fold_w2),
    mean_fold_CRPS     = mean(fold_crps),
    stringsAsFactors = FALSE
  )
  write.csv(summary_df, file = file.path(cv_dir, "frechet_cv_summary_metrics.csv"), row.names = FALSE)
  write.csv(summary_df, file = file.path(frechet_cv_dir, "frechet_cv_summary_metrics.csv"), row.names = FALSE)

  update_cv_boxplots_2x2(cv_dir = cv_dir, fig_dir = fig_dir)

  cat(sprintf(
    "[Frechet] CV evaluation complete: mean_RMSE_p=%.6f, mean_RMSE_q95=%.4f, mean_W2=%.4f, mean_CRPS=%.4f.\n",
    summary_df$mean_fold_RMSE_p, summary_df$mean_fold_RMSE_q95,
    summary_df$mean_fold_W2, summary_df$mean_fold_CRPS
  ))
  invisible(summary_df)
}

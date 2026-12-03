evaluate_ubk_cv <- function(cfg,
                            cv_dir = cfg$paths$outputs_cv_s30,
                            fig_dir = cfg$paths$paper_figures_main) {
  cat("=== Extra [UBK]: Evaluating 30-fold CV out-of-sample predictions ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir)
  ubk_cv_dir <- file.path(cfg$paths$outputs_extra_ubk, "cv")
  ensure_dir(ubk_cv_dir)

  n_fold <- cfg$cv_params$n_fold
  thr_orig <- cfg$exceedance_threshold
  thr_scaled <- thr_orig / cfg$y_scale

  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  n_obs_rip <- d1_meta$n_obs_rip
  station_map <- rep(seq_along(n_obs_rip), times = n_obs_rip)
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  vec_locs_id_comuni <- map_stations_to_municipalities(d1_meta$locs, sh_area_north_geocoord, cfg$lon_scale)

  cv_err_list <- vector("list", n_fold)
  for (ind in seq_len(n_fold)) {
    shared_fold_dir <- file.path(cv_dir, paste0("fold", ind))
    ubk_fold_dir <- file.path(ubk_cv_dir, paste0("fold", ind))
    pred_path <- file.path(ubk_fold_dir, "ubk_prob_pred.rds")
    if (!file.exists(pred_path)) {
      stop("Missing UBK CV fold prediction: ", pred_path)
    }

    df_pred <- readRDS(pred_path)
    df_est <- data.frame(
      id_area = as.character(df_pred$id_area),
      prob_est = as.numeric(df_pred$prob),
      stringsAsFactors = FALSE
    )

    idxs_test_global <- read.csv(file.path(shared_fold_dir, "glob_test_idxs.csv"))$x
    y_test_fold <- read.csv(file.path(shared_fold_dir, "y_test.csv"))$x
    muni_ids_test_obs <- as.character(vec_locs_id_comuni[station_map[idxs_test_global]])

    df_test_scaled <- data.frame(val = y_test_fold, id_area = muni_ids_test_obs, stringsAsFactors = FALSE)
    df_emp <- stats::aggregate(
      val ~ id_area,
      data = df_test_scaled,
      FUN = function(x) sum(x > thr_scaled) / length(x)
    )
    colnames(df_emp) <- c("id_area", "prob_emp")

    df_compare <- merge(df_est, df_emp, by = "id_area", all = FALSE)
    df_compare$error <- abs(df_compare$prob_est - df_compare$prob_emp)
    df_compare$fold <- as.integer(ind)
    cv_err_list[[ind]] <- df_compare
  }

  df_ubk_err <- do.call(rbind, cv_err_list)
  rownames(df_ubk_err) <- NULL
  saveRDS(df_ubk_err, file = file.path(ubk_cv_dir, "ubk_exc_prob_err_all_folds.rds"))

  split_folds <- split(df_ubk_err, df_ubk_err$fold)
  fold_mae_p <- vapply(split_folds, function(d) mean(d$error), numeric(1))
  fold_rmse_p <- vapply(split_folds, function(d) compute_rmse(d$prob_est, d$prob_emp), numeric(1))
  fold_smape_p <- vapply(split_folds, function(d) mean(compute_smape(d$prob_est, d$prob_emp)), numeric(1))

  fold_metrics_df <- data.frame(
    fold     = seq_len(n_fold),
    RMSE_p   = unname(fold_rmse_p),
    RMSE_q95 = NA_real_,
    W2       = NA_real_,
    CRPS     = NA_real_,
    MAE_p    = unname(fold_mae_p),
    SMAPE_p  = unname(fold_smape_p),
    stringsAsFactors = FALSE
  )
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_UBK.rds"))
  saveRDS(fold_metrics_df, file = file.path(ubk_cv_dir, "fold_metrics_UBK.rds"))

  summary_df <- data.frame(
    method = "UBK",
    mean_fold_MAE_p    = mean(fold_mae_p),
    mean_fold_RMSE_p   = mean(fold_rmse_p),
    mean_fold_SMAPE_p  = mean(fold_smape_p),
    mean_fold_RMSE_q95 = NA_real_,
    mean_fold_W2       = NA_real_,
    mean_fold_CRPS     = NA_real_,
    stringsAsFactors = FALSE
  )
  write.csv(summary_df, file = file.path(cv_dir, "ubk_cv_summary_metrics.csv"), row.names = FALSE)
  write.csv(summary_df, file = file.path(ubk_cv_dir, "ubk_cv_summary_metrics.csv"), row.names = FALSE)

  update_cv_boxplots_2x2(cv_dir = cv_dir, fig_dir = fig_dir)

  cat(sprintf(
    "[UBK] CV evaluation complete: mean_MAE_p=%.6f, mean_RMSE_p=%.6f, mean_SMAPE_p=%.6f.\n",
    summary_df$mean_fold_MAE_p, summary_df$mean_fold_RMSE_p, summary_df$mean_fold_SMAPE_p
  ))
  invisible(summary_df)
}

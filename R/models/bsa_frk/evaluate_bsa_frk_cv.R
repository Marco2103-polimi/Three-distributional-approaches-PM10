evaluate_bsa_frk_cv <- function(cfg,
                                cv_dir = cfg$paths$outputs_cv_s30,
                                fig_dir = cfg$paths$paper_figures_main) {
  cat("=== Step 05 [BSA-FRK]: Evaluating 30-fold CV out-of-sample predictions ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir)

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
  quantiles_list <- vector("list", n_fold)
  wass_err_list <- vector("list", n_fold)
  q95_rows <- vector("list", n_fold)

  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    pred_path <- file.path(fold_dir, "bsa_frk_cv_fold_pred.rds")
    if (!file.exists(pred_path)) {
      stop("Missing BSA-FRK CV fold prediction: ", pred_path)
    }

    fold_pred <- readRDS(pred_path)
    df_est <- data.frame(
      id_area = as.character(fold_pred$prob_df$id_area),
      prob_est = as.numeric(fold_pred$prob_df$prob),
      stringsAsFactors = FALSE
    )

    idxs_test_global <- read.csv(file.path(fold_dir, "glob_test_idxs.csv"))$x
    y_test_fold <- read.csv(file.path(fold_dir, "y_test.csv"))$x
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
    cv_err_prob_list[[ind]] <- df_compare

    y_test_orig <- y_test_fold * cfg$y_scale
    df_q_fold <- fold_pred$quantiles_df
    id_comuni_test <- unique(as.character(df_q_fold$id_area))

    q_fold_parts <- vector("list", length(id_comuni_test))
    wass_errors <- numeric(length(id_comuni_test))
    q95_est_fold <- numeric(length(id_comuni_test))
    q95_emp_fold <- numeric(length(id_comuni_test))

    for (i in seq_along(id_comuni_test)) {
      id_i <- id_comuni_test[i]
      df_q_i <- df_q_fold[as.character(df_q_fold$id_area) == id_i, , drop = FALSE]
      df_q_i <- df_q_i[order(df_q_i$alpha_level), , drop = FALSE]
      quantile_seq_est <- as.numeric(df_q_i$q_est)

      emp_data <- y_test_orig[muni_ids_test_obs == id_i]
      quantile_seq_test <- stats::quantile(emp_data, probs = alphas, names = FALSE)

      wass_errors[i] <- compute_w2_distance(quantile_seq_est, quantile_seq_test, alphas)
      q95_est_fold[i] <- quantile_seq_est[idx95]
      q95_emp_fold[i] <- quantile_seq_test[idx95]

      q_fold_parts[[i]] <- data.frame(
        id_area = id_i,
        fold = as.integer(ind),
        alpha_level = alphas,
        q_est = quantile_seq_est,
        q_emp = quantile_seq_test,
        stringsAsFactors = FALSE
      )
    }

    quantiles_list[[ind]] <- do.call(rbind, q_fold_parts)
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

  df_cv_errors_prob <- do.call(rbind, cv_err_prob_list)
  rownames(df_cv_errors_prob) <- NULL
  df_all_quantiles <- do.call(rbind, quantiles_list)
  rownames(df_all_quantiles) <- NULL
  df_all_wass_errors <- do.call(rbind, wass_err_list)
  rownames(df_all_wass_errors) <- NULL
  df_q95_all <- do.call(rbind, q95_rows)
  rownames(df_q95_all) <- NULL

  saveRDS(df_cv_errors_prob,  file = file.path(cv_dir, "bsa_frk_exc_prob_err_all_folds.rds"))
  saveRDS(df_all_quantiles,   file = file.path(cv_dir, "bsa_frk_quantiles_df_all_folds.rds"))
  saveRDS(df_all_wass_errors, file = file.path(cv_dir, "bsa_frk_wass_errors_all_folds.rds"))

  df_all_crps <- compute_muni_crps_from_quantiles(
    df_quantiles = df_all_quantiles,
    cv_dir = cv_dir,
    n_fold = n_fold,
    n_obs_rip = n_obs_rip,
    vec_locs_id_comuni = vec_locs_id_comuni,
    y_scale = cfg$y_scale
  )
  saveRDS(df_all_crps, file = file.path(cv_dir, "crps_errors_BSA_FRK_all_folds.rds"))

  fold_mae_p <- vapply(split(df_cv_errors_prob, df_cv_errors_prob$fold), function(d) mean(d$error), numeric(1))
  fold_rmse_p <- vapply(split(df_cv_errors_prob, df_cv_errors_prob$fold), function(d) compute_rmse(d$prob_est, d$prob_emp), numeric(1))
  fold_smape_p <- vapply(split(df_cv_errors_prob, df_cv_errors_prob$fold), function(d) mean(compute_smape(d$prob_est, d$prob_emp)), numeric(1))
  fold_rmse_q95 <- vapply(split(df_q95_all, df_q95_all$fold), function(d) compute_rmse(d$q95_est, d$q95_emp), numeric(1))
  fold_w2 <- vapply(split(df_all_wass_errors, df_all_wass_errors$fold), function(d) mean(d$W2_dist), numeric(1))
  fold_crps <- vapply(split(df_all_crps, df_all_crps$fold), function(d) mean(d$CRPS), numeric(1))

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
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_BSA_FRK.rds"))

  summary_df <- data.frame(
    method = "BSA-FRK",
    mean_fold_MAE_p    = mean(fold_mae_p),
    mean_fold_RMSE_p   = mean(fold_rmse_p),
    mean_fold_SMAPE_p  = mean(fold_smape_p),
    mean_fold_RMSE_q95 = mean(fold_rmse_q95),
    mean_fold_W2       = mean(fold_w2),
    mean_fold_CRPS     = mean(fold_crps),
    stringsAsFactors = FALSE
  )
  write.csv(summary_df, file = file.path(cv_dir, "bsa_frk_cv_summary_metrics.csv"), row.names = FALSE)

  update_cv_boxplots_2x2(cv_dir = cv_dir, fig_dir = fig_dir)

  # Out-of-sample CV densities figure for showcase municipalities (Milano, Sondrio): MQSR + BSA-FRK
  target_names <- cfg$cv_showcase_municipalities
  target_rows <- sh_area_north_geocoord[sh_area_north_geocoord$COMUNE %in% target_names, ]
  target_ids <- as.character(target_rows$id_area)

  plot_data_list <- list()
  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    idxs_test_global <- read.csv(file.path(fold_dir, "glob_test_idxs.csv"))$x
    muni_ids_test_obs <- as.character(vec_locs_id_comuni[station_map[idxs_test_global]])
    ids_in_fold <- intersect(target_ids, unique(muni_ids_test_obs))

    if (length(ids_in_fold) > 0L) {
      y_test_orig <- read.csv(file.path(fold_dir, "y_test.csv"))$x * cfg$y_scale
      for (id_i in ids_in_fold) {
        name_com <- as.character(target_rows$COMUNE[match(id_i, target_ids)])
        mqsr_pdf_path <- file.path(fold_dir, paste0("pdf_com_", id_i, ".rds"))
        bsa_pdf_path <- file.path(fold_dir, paste0("bsa_frk_pdf_com_", id_i, ".rds"))
        if (!file.exists(mqsr_pdf_path) || !file.exists(bsa_pdf_path)) {
          stop("Missing showcase CV density file(s) for ", name_com, " (id=", id_i, ") in fold ", ind)
        }
        emp_data <- y_test_orig[muni_ids_test_obs == id_i]
        plot_data_list[[name_com]] <- list(
          name = name_com,
          emp_data = emp_data,
          pdf_df = readRDS(mqsr_pdf_path),
          bsa_pdf_df = readRDS(bsa_pdf_path)
        )
      }
    }
  }
  ordered_names <- intersect(target_names, names(plot_data_list))
  plot_data_list <- plot_data_list[ordered_names]
  plot_cv_showcase_densities(
    plot_data_list = plot_data_list,
    out_path = file.path(fig_dir, "fig_cv_densities_milano_sondrio.pdf")
  )

  cat(sprintf(
    "Step 05 [BSA-FRK] CV evaluation complete: mean_W2=%.4f, mean_CRPS=%.4f, mean_RMSE_p=%.4f, mean_RMSE_q95=%.4f.\n",
    summary_df$mean_fold_W2, summary_df$mean_fold_CRPS,
    summary_df$mean_fold_RMSE_p, summary_df$mean_fold_RMSE_q95
  ))
  invisible(summary_df)
}

evaluate_bsa_frk_cv <- function(cfg,
                                cv_dir = cfg$paths$outputs_cv_s30,
                                fig_dir = cfg$paths$paper_figures_main) {
  cat("=== Step 05 [BSA-FRK]: Evaluating 30-fold CV out-of-sample predictions ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir)

  n_fold <- cfg$cv_params$n_fold
  alphas <- cfg$mqsr_alphas
  thr_orig <- cfg$exceedance_threshold
  idx95 <- which(abs(alphas - cfg$target_quantile) < 1e-9)

  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))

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

    fold_data <- readRDS(file.path(fold_dir, "fold_data.rds"))
    fold_pred <- readRDS(pred_path)
    df_est <- data.frame(
      id_area = as.character(fold_pred$prob_df$id_area),
      prob_est = as.numeric(fold_pred$prob_df$prob),
      stringsAsFactors = FALSE
    )

    df_emp <- compute_cv_emp_probs(fold_data, thr_orig)

    df_compare <- merge(df_est, df_emp, by = "id_area", all = FALSE)
    df_compare$error <- abs(df_compare$prob_est - df_compare$prob_emp)
    df_compare$fold <- as.integer(ind)
    cv_err_prob_list[[ind]] <- df_compare

    df_test <- fold_data$df_obs_test_trim
    muni_ids_test_obs <- fold_data$muni_of_station[match(as.character(df_test$air_quality_station_nat_code), fold_data$station_codes)]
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

      emp_data <- df_test$values_numeric[muni_ids_test_obs == id_i]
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
    n_fold = n_fold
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
  evaluate_bsa_frk_cv_p45(cfg, cv_dir = cv_dir, fig_dir_supp = cfg$paths$paper_figures_supp)

  # Out-of-sample CV densities figure for showcase municipalities (Milano, Sondrio): MQSR + BSA-FRK
  target_names <- cfg$cv_showcase_municipalities
  target_rows <- sh_area_north_geocoord[sh_area_north_geocoord$COMUNE %in% target_names, ]
  target_ids <- as.character(target_rows$id_area)

  plot_data_list <- list()
  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    fold_data <- readRDS(file.path(fold_dir, "fold_data.rds"))
    ids_in_fold <- intersect(target_ids, fold_data$test_ids_chr)

    if (length(ids_in_fold) > 0L) {
      df_test <- fold_data$df_obs_test_trim
      muni_ids_test_obs <- fold_data$muni_of_station[match(as.character(df_test$air_quality_station_nat_code), fold_data$station_codes)]
      for (id_i in ids_in_fold) {
        name_com <- as.character(target_rows$COMUNE[match(id_i, target_ids)])
        mqsr_pdf_path <- file.path(fold_dir, paste0("pdf_com_", id_i, ".rds"))
        bsa_pdf_path <- file.path(fold_dir, paste0("bsa_frk_pdf_com_", id_i, ".rds"))
        if (!file.exists(mqsr_pdf_path) || !file.exists(bsa_pdf_path)) {
          stop("Missing showcase CV density file(s) for ", name_com, " (id=", id_i, ") in fold ", ind)
        }
        emp_data <- df_test$values_numeric[muni_ids_test_obs == id_i]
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

evaluate_bsa_frk_cv_p45 <- function(cfg,
                                    cv_dir = cfg$paths$outputs_cv_s30,
                                    fig_dir_supp = cfg$paths$paper_figures_supp) {
  cat("=== Step 05 [BSA-FRK thr=45]: Evaluating 30-fold CV exceedance probability (p_2) ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir_supp)

  n_fold <- cfg$cv_params$n_fold
  thr_45 <- cfg$supp_exceedance_threshold

  cv_err_list <- vector("list", n_fold)
  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    fold_data <- readRDS(file.path(fold_dir, "fold_data.rds"))
    fold_pred <- readRDS(file.path(fold_dir, "bsa_frk_cv_fold_pred.rds"))
    ids_chr <- as.character(fold_pred$prob_df$id_area)

    if ("prob45" %in% names(fold_pred$prob_df)) {
      probs_45 <- as.numeric(fold_pred$prob_df$prob45)
    } else {
      probs_45 <- vapply(ids_chr, function(id_i) {
        pdf_df <- readRDS(file.path(fold_dir, paste0("bsa_frk_pdf_com_", id_i, ".rds")))
        x <- as.numeric(pdf_df$x)
        y <- pmax(as.numeric(pdf_df$pdf), 0)
        cdf <- c(0, cumsum(0.5 * (utils::head(y, -1L) + utils::tail(y, -1L)) * diff(x)))
        cdf <- cdf / cdf[length(cdf)]
        prob_exceedance_from_density(threshold = thr_45, support = x, cdf = cdf)
      }, numeric(1))
    }

    df_est <- data.frame(id_area = ids_chr, prob_est = unname(probs_45), stringsAsFactors = FALSE)
    df_emp <- compute_cv_emp_probs(fold_data, thr_45)
    df_compare <- merge(df_est, df_emp, by = "id_area", all = FALSE)
    df_compare$error <- abs(df_compare$prob_est - df_compare$prob_emp)
    df_compare$fold <- as.integer(ind)
    cv_err_list[[ind]] <- df_compare
  }

  df_err45 <- do.call(rbind, cv_err_list)
  rownames(df_err45) <- NULL
  saveRDS(df_err45, file = file.path(cv_dir, "bsa_frk_exc_prob45_err_all_folds.rds"))

  split_f <- split(df_err45, df_err45$fold)
  fold_metrics_df <- data.frame(
    fold      = seq_len(n_fold),
    RMSE_p45  = unname(vapply(split_f, function(d) compute_rmse(d$prob_est, d$prob_emp), numeric(1))),
    MAE_p45   = unname(vapply(split_f, function(d) mean(d$error), numeric(1))),
    SMAPE_p45 = unname(vapply(split_f, function(d) mean(compute_smape(d$prob_est, d$prob_emp)), numeric(1))),
    stringsAsFactors = FALSE
  )
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_BSA_FRK_p45.rds"))
  if (exists("update_cv_p45_boxplot", mode = "function")) {
    update_cv_p45_boxplot(cv_dir = cv_dir, fig_dir_supp = fig_dir_supp)
  }

  cat(sprintf(
    "Step 05 [BSA-FRK thr=45] CV evaluation complete: mean_RMSE_p45=%.6f (SD=%.6f).\n",
    mean(fold_metrics_df$RMSE_p45), stats::sd(fold_metrics_df$RMSE_p45)
  ))
  invisible(fold_metrics_df)
}

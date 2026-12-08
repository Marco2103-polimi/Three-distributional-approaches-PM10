evaluate_mqsr_cv <- function(cfg,
                             cv_dir = cfg$paths$outputs_cv_s30,
                             fit_cv_dir = cv_dir,
                             fig_dir = cfg$paths$paper_figures_main) {
  cat("=== Step 05 [MQSR]: Evaluating 30-fold CV out-of-sample predictions ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir)

  dp <- cfg$density_params
  n_fold <- cfg$cv_params$n_fold
  alphas <- cfg$mqsr_alphas
  h <- length(alphas)
  thr_orig <- cfg$exceedance_threshold
  thr_45 <- cfg$supp_exceedance_threshold

  mesh <- readRDS(file.path(cfg$paths$geometries, "mesh_canotto_inla/mesh.RData"))
  FEMbasis <- fdaPDE::create.FEM.basis(mesh)
  nnodes <- nrow(mesh$nodes)

  eval_points_scaled <- readRDS(file.path(cfg$paths$geometries, "EvalPoints_grid.rds"))
  eval_points_scaled[, 1L] <- eval_points_scaled[, 1L] * cfg$lon_scale

  df_nodes_areas <- readRDS(file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds"))
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))

  dens_eval <- read.csv(file.path(cfg$paths$covariates, "density_northitaly_eval.csv"))$V1
  alt_eval  <- read.csv(file.path(cfg$paths$covariates, "altitude_northitaly_eval.csv"))$x
  X_eval_full <- build_covariate_matrix(dens_eval, alt_eval)
  q <- ncol(X_eval_full)

  cv_err_prob_list <- vector("list", n_fold)
  cv_err_prob45_list <- vector("list", n_fold)
  quantiles_list <- list()
  wass_err_list <- vector("list", n_fold)
  q95_rows <- vector("list", n_fold)
  idx95 <- which(abs(alphas - cfg$target_quantile) < 1e-9)

  for (ind in seq_len(n_fold)) {
    out_fold_dir <- file.path(cv_dir, paste0("fold", ind))
    fit_fold_dir <- file.path(fit_cv_dir, paste0("fold", ind))
    ensure_dir(out_fold_dir)

    fold_data <- readRDS(file.path(out_fold_dir, "fold_data.rds"))
    id_comuni_test <- fold_data$test_ids_chr

    eval_idxs_test <- which(as.character(df_nodes_areas$id_area) %in% id_comuni_test)
    df_nodes_areas_test <- df_nodes_areas[eval_idxs_test, , drop = FALSE]
    eval_pts_test <- eval_points_scaled[eval_idxs_test, , drop = FALSE]
    neval_test <- nrow(eval_pts_test)
    X_eval_test <- X_eval_full[eval_idxs_test, , drop = FALSE]

    f_all_fold <- read.csv(file.path(fit_fold_dir, "f_all.csv"), header = FALSE)$V1
    beta_all_fold <- suppressWarnings(
      read.csv(file.path(fit_fold_dir, "beta_all.csv"), header = FALSE)$V1
    )

    quantiles_eval_fold <- numeric(neval_test * h)
    for (j in seq_len(h)) {
      f_j <- f_all_fold[((j - 1L) * nnodes + 1L):(j * nnodes)]
      beta_j <- beta_all_fold[((j - 1L) * q + 1L):(j * q)]
      f_eval_j <- as.vector(fdaPDE::eval.FEM(fdaPDE::FEM(coeff = f_j, FEMbasis = FEMbasis),
                                             locations = eval_pts_test))
      quantiles_eval_fold[((j - 1L) * neval_test + 1L):(j * neval_test)] <- f_eval_j + as.vector(X_eval_test %*% beta_j)
    }

    unique_ids_num <- unique(df_nodes_areas_test$id_area)
    unique_ids_chr <- as.character(unique_ids_num)
    counts_area <- as.vector(table(df_nodes_areas_test$id_area)[unique_ids_chr])
    mat_qe <- matrix(quantiles_eval_fold, nrow = neval_test, ncol = h)
    agg_mat <- rowsum(mat_qe, group = df_nodes_areas_test$id_area, reorder = FALSE)
    agg_mat <- agg_mat[unique_ids_chr, , drop = FALSE] / counts_area

    areas_avg_quantiles <- lapply(seq_along(unique_ids_chr), function(i) unname(as.numeric(agg_mat[i, ])))
    names(areas_avg_quantiles) <- unique_ids_chr
    saveRDS(areas_avg_quantiles, file = file.path(out_fold_dir, "areas_avg_quantiles.rds"))

    muni_targets <- fold_data$muni_targets
    muni_target_ids <- as.character(muni_targets$id_area)

    prob_sfors <- numeric(length(unique_ids_chr))
    prob_sfors_45 <- numeric(length(unique_ids_chr))
    for (i in seq_along(unique_ids_chr)) {
      id_i <- unique_ids_chr[i]
      quantiles_p <- areas_avg_quantiles[[id_i]] * cfg$y_scale
      t_idx <- match(id_i, muni_target_ids)
      if (is.na(t_idx)) {
        stop("Missing municipal trim target for CV municipality ", id_i, " in fold ", ind)
      }
      start_pred <- as.numeric(muni_targets$Q1[t_idx])
      end_pred <- as.numeric(muni_targets$Q99[t_idx])

      basis_i <- build_adaptive_gaussian_basis(
        quantiles_p = quantiles_p,
        num_basis = dp$num_basis,
        scale_sd_denom = dp$scale_sd_denom,
        support_min = start_pred,
        support_max = end_pred
      )
      res_i <- reconstruct_density_qp(
        quantiles_p = quantiles_p,
        alphas = alphas,
        mean_basis = basis_i$mean_basis,
        sd_basis = basis_i$sd_basis,
        start_prediction_support = start_pred,
        end_prediction_support = end_pred,
        n_points_support = dp$n_points_support,
        n_points_pred_support = dp$n_points_pred_support,
        lambda_reg = dp$lambda_reg,
        normalize_pdf = dp$normalize_pdf
      )

      pdf_df <- data.frame(x = res_i$support_pred, pdf = res_i$dens_seq_x_pred)
      saveRDS(pdf_df, file = file.path(out_fold_dir, paste0("pdf_com_", id_i, ".rds")))

      prob_sfors[i] <- prob_exceedance_from_density(
        threshold = thr_orig,
        support = res_i$support_pred,
        cdf = res_i$cdf_seq_x_pred
      )
      prob_sfors_45[i] <- prob_exceedance_from_density(
        threshold = thr_45,
        support = res_i$support_pred,
        cdf = res_i$cdf_seq_x_pred
      )
    }

    df_est <- data.frame(id_area = unique_ids_chr, prob_est = prob_sfors, stringsAsFactors = FALSE)
    saveRDS(data.frame(id_area = unique_ids_num, prob = prob_sfors), file = file.path(out_fold_dir, "prob_sfor_from_dens.rds"))
    saveRDS(data.frame(id_area = unique_ids_num, prob = prob_sfors_45), file = file.path(out_fold_dir, "prob_sfor_from_dens_45.rds"))

    df_emp <- compute_cv_emp_probs(fold_data, thr_orig)
    df_compare <- merge(df_est, df_emp, by = "id_area", all = FALSE)
    df_compare$error <- abs(df_compare$prob_est - df_compare$prob_emp)
    df_compare$fold <- as.integer(ind)
    cv_err_prob_list[[ind]] <- df_compare

    df_est45 <- data.frame(id_area = unique_ids_chr, prob_est = prob_sfors_45, stringsAsFactors = FALSE)
    df_emp45 <- compute_cv_emp_probs(fold_data, thr_45)
    df_compare45 <- merge(df_est45, df_emp45, by = "id_area", all = FALSE)
    df_compare45$error <- abs(df_compare45$prob_est - df_compare45$prob_emp)
    df_compare45$fold <- as.integer(ind)
    cv_err_prob45_list[[ind]] <- df_compare45

    df_test <- fold_data$df_obs_test_trim
    muni_ids_test_chr <- fold_data$muni_of_station[match(as.character(df_test$air_quality_station_nat_code), fold_data$station_codes)]
    wass_errors <- numeric(length(id_comuni_test))
    q95_est_fold <- numeric(length(id_comuni_test))
    q95_emp_fold <- numeric(length(id_comuni_test))

    for (i in seq_along(id_comuni_test)) {
      id_i <- as.character(id_comuni_test[i])
      quantile_seq_est <- areas_avg_quantiles[[id_i]] * cfg$y_scale
      emp_data <- df_test$values_numeric[muni_ids_test_chr == id_i]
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
      id_area = as.character(id_comuni_test),
      fold = as.integer(ind),
      q95_est = q95_est_fold,
      q95_emp = q95_emp_fold,
      stringsAsFactors = FALSE
    )
  }

  df_cv_errors_prob <- do.call(rbind, cv_err_prob_list)
  rownames(df_cv_errors_prob) <- NULL
  df_cv_errors_prob45 <- do.call(rbind, cv_err_prob45_list)
  rownames(df_cv_errors_prob45) <- NULL
  df_all_quantiles <- do.call(rbind, quantiles_list)
  df_all_wass_errors <- do.call(rbind, wass_err_list)
  df_q95_all <- do.call(rbind, q95_rows)

  saveRDS(df_cv_errors_prob,   file = file.path(cv_dir, "exc_prob_from_dens_err_all_folds.rds"))
  saveRDS(df_cv_errors_prob45, file = file.path(cv_dir, "exc_prob45_from_dens_err_all_folds.rds"))
  saveRDS(df_all_quantiles,    file = file.path(cv_dir, "quantiles_df_all_folds.rds"))
  saveRDS(df_all_wass_errors,  file = file.path(cv_dir, "wass_errors_all_folds.rds"))

  fold_mae_p45   <- vapply(split(df_cv_errors_prob45, df_cv_errors_prob45$fold), function(d) mean(d$error), numeric(1))
  fold_rmse_p45  <- vapply(split(df_cv_errors_prob45, df_cv_errors_prob45$fold), function(d) compute_rmse(d$prob_est, d$prob_emp), numeric(1))
  fold_smape_p45 <- vapply(split(df_cv_errors_prob45, df_cv_errors_prob45$fold), function(d) mean(compute_smape(d$prob_est, d$prob_emp)), numeric(1))
  saveRDS(
    data.frame(
      fold      = seq_len(n_fold),
      RMSE_p45  = unname(fold_rmse_p45),
      MAE_p45   = unname(fold_mae_p45),
      SMAPE_p45 = unname(fold_smape_p45),
      stringsAsFactors = FALSE
    ),
    file = file.path(cv_dir, "fold_metrics_MQSR_p45.rds")
  )

  df_all_crps <- compute_muni_crps_from_quantiles(
    df_quantiles = df_all_quantiles,
    cv_dir = cv_dir,
    n_fold = n_fold
  )
  saveRDS(df_all_crps, file = file.path(cv_dir, "crps_errors_MQSR_all_folds.rds"))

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
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_MQSR.rds"))

  summary_df <- data.frame(
    method = "MQSR",
    mean_fold_MAE_p    = mean(fold_mae_p),
    mean_fold_RMSE_p   = mean(fold_rmse_p),
    mean_fold_SMAPE_p  = mean(fold_smape_p),
    mean_fold_RMSE_q95 = mean(fold_rmse_q95),
    mean_fold_W2       = mean(fold_w2),
    mean_fold_CRPS     = mean(fold_crps),
    stringsAsFactors = FALSE
  )
  write.csv(summary_df, file = file.path(cv_dir, "mqsr_cv_summary_metrics.csv"), row.names = FALSE)

  comp_cv_files <- file.path(cv_dir, c(
    "fold_metrics_Empirical.rds", "fold_metrics_UBK.rds",
    "fold_metrics_Frechet.rds", "fold_metrics_CFRK.rds", "fold_metrics_BSA_FRK.rds"
  ))
  if (exists("update_cv_boxplots_2x2", mode = "function") && any(file.exists(comp_cv_files))) {
    update_cv_boxplots_2x2(cv_dir = cv_dir, fig_dir = fig_dir)
  } else {
    plot_cv_boxplots_2x2(
      fold_metrics_list = list(MQSR = fold_metrics_df),
      out_path = file.path(fig_dir, "fig_cv_boxplots_2x2.png")
    )
  }

  # Out-of-sample CV densities figure for showcase municipalities (Milano, Sondrio)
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
        pdf_df <- readRDS(file.path(fold_dir, paste0("pdf_com_", id_i, ".rds")))
        bsa_pdf_path <- file.path(fold_dir, paste0("bsa_frk_pdf_com_", id_i, ".rds"))
        emp_data <- df_test$values_numeric[muni_ids_test_obs == id_i]
        entry <- list(name = name_com, emp_data = emp_data, pdf_df = pdf_df)
        if (file.exists(bsa_pdf_path)) {
          entry$bsa_pdf_df <- readRDS(bsa_pdf_path)
        }
        plot_data_list[[name_com]] <- entry
      }
    }
  }
  ordered_names <- intersect(target_names, names(plot_data_list))
  plot_data_list <- plot_data_list[ordered_names]
  plot_cv_showcase_densities(
    plot_data_list = plot_data_list,
    out_path = file.path(fig_dir, "fig_cv_densities_milano_sondrio.png")
  )

  cat(sprintf(
    "Step 05 [MQSR] CV evaluation complete: mean_W2=%.4f, mean_CRPS=%.4f, mean_RMSE_p=%.4f, mean_RMSE_q95=%.4f.\n",
    summary_df$mean_fold_W2, summary_df$mean_fold_CRPS,
    summary_df$mean_fold_RMSE_p, summary_df$mean_fold_RMSE_q95
  ))
  invisible(summary_df)
}

evaluate_mqsr_cv_p45 <- function(cfg,
                                 cv_dir = cfg$paths$outputs_cv_s30,
                                 fig_dir_supp = cfg$paths$paper_figures_supp) {
  cat("=== Step 05 [MQSR thr=45]: Evaluating 30-fold CV exceedance probability (p_2) ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir_supp)

  dp <- cfg$density_params
  n_fold <- cfg$cv_params$n_fold
  alphas <- cfg$mqsr_alphas
  thr_45 <- cfg$supp_exceedance_threshold

  cv_err_prob45_list <- vector("list", n_fold)
  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    fold_data <- readRDS(file.path(fold_dir, "fold_data.rds"))
    areas_avg_quantiles <- readRDS(file.path(fold_dir, "areas_avg_quantiles.rds"))
    unique_ids_chr <- names(areas_avg_quantiles)
    unique_ids_num <- as.numeric(unique_ids_chr)
    muni_targets <- fold_data$muni_targets
    muni_target_ids <- as.character(muni_targets$id_area)

    prob_sfors_45 <- numeric(length(unique_ids_chr))
    for (i in seq_along(unique_ids_chr)) {
      id_i <- unique_ids_chr[i]
      quantiles_p <- areas_avg_quantiles[[id_i]] * cfg$y_scale
      t_idx <- match(id_i, muni_target_ids)
      start_pred <- as.numeric(muni_targets$Q1[t_idx])
      end_pred <- as.numeric(muni_targets$Q99[t_idx])

      basis_i <- build_adaptive_gaussian_basis(
        quantiles_p = quantiles_p,
        num_basis = dp$num_basis,
        scale_sd_denom = dp$scale_sd_denom,
        support_min = start_pred,
        support_max = end_pred
      )
      res_i <- reconstruct_density_qp(
        quantiles_p = quantiles_p,
        alphas = alphas,
        mean_basis = basis_i$mean_basis,
        sd_basis = basis_i$sd_basis,
        start_prediction_support = start_pred,
        end_prediction_support = end_pred,
        n_points_support = dp$n_points_support,
        n_points_pred_support = dp$n_points_pred_support,
        lambda_reg = dp$lambda_reg,
        normalize_pdf = dp$normalize_pdf
      )
      prob_sfors_45[i] <- prob_exceedance_from_density(
        threshold = thr_45,
        support = res_i$support_pred,
        cdf = res_i$cdf_seq_x_pred
      )
    }

    df_est45 <- data.frame(id_area = unique_ids_chr, prob_est = prob_sfors_45, stringsAsFactors = FALSE)
    saveRDS(data.frame(id_area = unique_ids_num, prob = prob_sfors_45), file = file.path(fold_dir, "prob_sfor_from_dens_45.rds"))

    df_emp45 <- compute_cv_emp_probs(fold_data, thr_45)
    df_compare45 <- merge(df_est45, df_emp45, by = "id_area", all = FALSE)
    df_compare45$error <- abs(df_compare45$prob_est - df_compare45$prob_emp)
    df_compare45$fold <- as.integer(ind)
    cv_err_prob45_list[[ind]] <- df_compare45
  }

  df_err45 <- do.call(rbind, cv_err_prob45_list)
  rownames(df_err45) <- NULL
  saveRDS(df_err45, file = file.path(cv_dir, "exc_prob45_from_dens_err_all_folds.rds"))

  split_f <- split(df_err45, df_err45$fold)
  fold_metrics_df <- data.frame(
    fold      = seq_len(n_fold),
    RMSE_p45  = unname(vapply(split_f, function(d) compute_rmse(d$prob_est, d$prob_emp), numeric(1))),
    MAE_p45   = unname(vapply(split_f, function(d) mean(d$error), numeric(1))),
    SMAPE_p45 = unname(vapply(split_f, function(d) mean(compute_smape(d$prob_est, d$prob_emp)), numeric(1))),
    stringsAsFactors = FALSE
  )
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_MQSR_p45.rds"))
  if (exists("update_cv_p45_boxplot", mode = "function")) {
    update_cv_p45_boxplot(cv_dir = cv_dir, fig_dir_supp = fig_dir_supp)
  }

  cat(sprintf(
    "Step 05 [MQSR thr=45] CV evaluation complete: mean_RMSE_p45=%.6f (SD=%.6f).\n",
    mean(fold_metrics_df$RMSE_p45), stats::sd(fold_metrics_df$RMSE_p45)
  ))
  invisible(fold_metrics_df)
}

evaluate_cfrk_cv <- function(cfg,
                             cv_dir = cfg$paths$outputs_cv_s30,
                             fig_dir = cfg$paths$paper_figures_main) {
  cat("=== Step 05 [CFRK]: Evaluating 30-fold CV out-of-sample predictions ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir)

  n_fold <- cfg$cv_params$n_fold
  thr_orig <- cfg$exceedance_threshold

  cv_err_list <- vector("list", n_fold)
  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    pred_path <- file.path(fold_dir, "cfrk_prob_pred.rds")
    if (!file.exists(pred_path)) {
      stop("Missing CFRK CV fold prediction: ", pred_path)
    }

    df_pred <- readRDS(pred_path)
    df_est <- data.frame(
      id_area = as.character(df_pred$id_area),
      prob_est = as.numeric(df_pred$prob),
      stringsAsFactors = FALSE
    )

    fold_data <- readRDS(file.path(fold_dir, "fold_data.rds"))
    df_emp <- compute_cv_emp_probs(fold_data, thr_orig)

    df_compare <- merge(df_est, df_emp, by = "id_area", all = FALSE)
    df_compare$error <- abs(df_compare$prob_est - df_compare$prob_emp)
    df_compare$fold <- as.integer(ind)
    cv_err_list[[ind]] <- df_compare
  }

  df_cfrk_err <- do.call(rbind, cv_err_list)
  rownames(df_cfrk_err) <- NULL
  saveRDS(df_cfrk_err, file = file.path(cv_dir, "cfrk_exc_prob_err_all_folds.rds"))

  split_folds <- split(df_cfrk_err, df_cfrk_err$fold)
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
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_CFRK.rds"))

  summary_df <- data.frame(
    method = "CFRK",
    mean_fold_MAE_p    = mean(fold_mae_p),
    mean_fold_RMSE_p   = mean(fold_rmse_p),
    mean_fold_SMAPE_p  = mean(fold_smape_p),
    mean_fold_RMSE_q95 = NA_real_,
    mean_fold_W2       = NA_real_,
    mean_fold_CRPS     = NA_real_,
    stringsAsFactors = FALSE
  )
  write.csv(summary_df, file = file.path(cv_dir, "cfrk_cv_summary_metrics.csv"), row.names = FALSE)

  update_cv_boxplots_2x2(cv_dir = cv_dir, fig_dir = fig_dir)

  cat(sprintf(
    "Step 05 [CFRK] CV evaluation complete: mean_MAE_p=%.6f, mean_RMSE_p=%.6f, mean_SMAPE_p=%.6f.\n",
    summary_df$mean_fold_MAE_p, summary_df$mean_fold_RMSE_p, summary_df$mean_fold_SMAPE_p
  ))
  invisible(summary_df)
}

update_cv_boxplots_2x2 <- function(cv_dir, fig_dir) {
  model_files <- c(
    "Empirical" = file.path(cv_dir, "fold_metrics_Empirical.rds"),
    "UBK"       = file.path(cv_dir, "fold_metrics_UBK.rds"),
    "Frechet"   = file.path(cv_dir, "fold_metrics_Frechet.rds"),
    "CFRK"      = file.path(cv_dir, "fold_metrics_CFRK.rds"),
    "MQSR"      = file.path(cv_dir, "fold_metrics_MQSR.rds"),
    "BSA-FRK"   = file.path(cv_dir, "fold_metrics_BSA_FRK.rds")
  )
  fold_metrics_list <- list()
  for (m_name in names(model_files)) {
    if (file.exists(model_files[[m_name]])) {
      fold_metrics_list[[m_name]] <- readRDS(model_files[[m_name]])
    }
  }
  if (length(fold_metrics_list) > 0L) {
    plot_cv_boxplots_2x2(
      fold_metrics_list = fold_metrics_list,
      out_path = file.path(fig_dir, "fig_cv_boxplots_2x2.png")
    )
  }
  invisible(fold_metrics_list)
}

update_cv_p45_boxplot <- function(cv_dir, fig_dir_supp) {
  model_files <- c(
    "Empirical" = file.path(cv_dir, "fold_metrics_Empirical_p45.rds"),
    "UBK"       = file.path(cv_dir, "fold_metrics_UBK_p45.rds"),
    "Frechet"   = file.path(cv_dir, "fold_metrics_Frechet_p45.rds"),
    "CFRK"      = file.path(cv_dir, "fold_metrics_CFRK_p45.rds"),
    "MQSR"      = file.path(cv_dir, "fold_metrics_MQSR_p45.rds"),
    "BSA-FRK"   = file.path(cv_dir, "fold_metrics_BSA_FRK_p45.rds")
  )
  fold_metrics_list <- list()
  for (m_name in names(model_files)) {
    if (file.exists(model_files[[m_name]])) {
      fold_metrics_list[[m_name]] <- readRDS(model_files[[m_name]])
    }
  }
  if (length(fold_metrics_list) > 0L) {
    plot_cv_boxplot_single_metric(
      fold_metrics_list = fold_metrics_list,
      metric_col = "RMSE_p45",
      ylab = expression(RMSE(p[2])),
      out_path = file.path(fig_dir_supp, "fig_supp_cv_rmse_p45_boxplot.png")
    )
  }
  invisible(fold_metrics_list)
}

evaluate_cfrk_cv_p45 <- function(cfg,
                                 cv_dir = cfg$paths$outputs_cv_s30,
                                 fig_dir_supp = cfg$paths$paper_figures_supp) {
  cat("=== Step 05 [CFRK thr=45]: Evaluating 30-fold CV out-of-sample predictions ===\n")
  ensure_dir(cv_dir)
  ensure_dir(fig_dir_supp)

  n_fold <- cfg$cv_params$n_fold
  thr_45 <- cfg$supp_exceedance_threshold

  cv_err_list <- vector("list", n_fold)
  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    pred_path <- file.path(fold_dir, "cfrk_prob_pred_45.rds")
    if (!file.exists(pred_path)) {
      stop("Missing CFRK 45 ug/m^3 CV fold prediction: ", pred_path)
    }

    df_pred <- readRDS(pred_path)
    df_est <- data.frame(
      id_area = as.character(df_pred$id_area),
      prob_est = as.numeric(df_pred$prob),
      stringsAsFactors = FALSE
    )

    fold_data <- readRDS(file.path(fold_dir, "fold_data.rds"))
    df_emp <- compute_cv_emp_probs(fold_data, thr_45)

    df_compare <- merge(df_est, df_emp, by = "id_area", all = FALSE)
    df_compare$error <- abs(df_compare$prob_est - df_compare$prob_emp)
    df_compare$fold <- as.integer(ind)
    cv_err_list[[ind]] <- df_compare
  }

  df_cfrk_err <- do.call(rbind, cv_err_list)
  rownames(df_cfrk_err) <- NULL
  saveRDS(df_cfrk_err, file = file.path(cv_dir, "cfrk_exc_prob45_err_all_folds.rds"))

  split_folds <- split(df_cfrk_err, df_cfrk_err$fold)
  fold_mae   <- vapply(split_folds, function(d) mean(d$error), numeric(1))
  fold_rmse  <- vapply(split_folds, function(d) compute_rmse(d$prob_est, d$prob_emp), numeric(1))
  fold_smape <- vapply(split_folds, function(d) mean(compute_smape(d$prob_est, d$prob_emp)), numeric(1))

  fold_metrics_df <- data.frame(
    fold      = seq_len(n_fold),
    RMSE_p45  = unname(fold_rmse),
    MAE_p45   = unname(fold_mae),
    SMAPE_p45 = unname(fold_smape),
    stringsAsFactors = FALSE
  )
  saveRDS(fold_metrics_df, file = file.path(cv_dir, "fold_metrics_CFRK_p45.rds"))

  summary_df <- data.frame(
    method = "CFRK",
    mean_fold_MAE_p45   = mean(fold_mae),
    mean_fold_RMSE_p45  = mean(fold_rmse),
    mean_fold_SMAPE_p45 = mean(fold_smape),
    stringsAsFactors = FALSE
  )
  write.csv(summary_df, file = file.path(cv_dir, "cfrk_cv_p45_summary_metrics.csv"), row.names = FALSE)

  update_cv_p45_boxplot(cv_dir = cv_dir, fig_dir_supp = fig_dir_supp)

  cat(sprintf(
    "Step 05 [CFRK thr=45] CV evaluation complete: mean_MAE_p45=%.6f, mean_RMSE_p45=%.6f.\n",
    summary_df$mean_fold_MAE_p45, summary_df$mean_fold_RMSE_p45
  ))
  invisible(summary_df)
}

generate_cv_wilcoxon_bonferroni_tables <- function(cv_dir, fig_dir_supp) {
  ensure_dir(cv_dir)
  ensure_dir(fig_dir_supp)
  tbl_dir <- file.path(fig_dir_supp, "wilcoxon_tables")
  ensure_dir(tbl_dir)

  model_files <- c(
    "Empirical" = file.path(cv_dir, "fold_metrics_Empirical.rds"),
    "UBK"       = file.path(cv_dir, "fold_metrics_UBK.rds"),
    "Frechet"   = file.path(cv_dir, "fold_metrics_Frechet.rds"),
    "CFRK"      = file.path(cv_dir, "fold_metrics_CFRK.rds"),
    "MQSR"      = file.path(cv_dir, "fold_metrics_MQSR.rds"),
    "BSA-FRK"   = file.path(cv_dir, "fold_metrics_BSA_FRK.rds")
  )
  fold_metrics_list <- list()
  for (m_name in names(model_files)) {
    if (file.exists(model_files[[m_name]])) {
      d <- readRDS(model_files[[m_name]])
      d <- d[order(d$fold), , drop = FALSE]
      fold_metrics_list[[m_name]] <- d
    }
  }
  if (length(fold_metrics_list) < 2L) {
    stop("Fewer than 2 CV model metric files found under: ", cv_dir)
  }

  metric_specs <- list(
    list(col = "RMSE_p",   title = "RMSE(p) - Pairwise Wilcoxon (Bonferroni)",       methods = c("Empirical", "UBK", "Frechet", "CFRK", "MQSR", "BSA-FRK"), cell_size = 1.95),
    list(col = "RMSE_q95", title = "RMSE(q_0.95) - Pairwise Wilcoxon (Bonferroni)",  methods = c("Empirical", "Frechet", "MQSR", "BSA-FRK"),                 cell_size = 2.55),
    list(col = "W2",       title = "Wasserstein (W2) - Pairwise Wilcoxon (Bonf.)",   methods = c("Empirical", "Frechet", "MQSR", "BSA-FRK"),                 cell_size = 2.55),
    list(col = "CRPS",     title = "CRPS - Pairwise Wilcoxon (Bonferroni)",          methods = c("Empirical", "Frechet", "MQSR", "BSA-FRK"),                 cell_size = 2.55)
  )

  plots <- vector("list", length(metric_specs))
  csv_parts <- vector("list", length(metric_specs))

  for (k in seq_along(metric_specs)) {
    sp <- metric_specs[[k]]
    avail <- sp$methods[sp$methods %in% names(fold_metrics_list)]
    err_list <- lapply(avail, function(m) as.numeric(fold_metrics_list[[m]][[sp$col]]))
    keep <- vapply(err_list, function(v) !all(is.na(v)), logical(1))
    avail <- avail[keep]
    err_list <- err_list[keep]

    res_k <- plot_pairwise_wilcox_bonf_table(
      error_list = err_list,
      method_names = avail,
      title = sp$title,
      font_size_cells = sp$cell_size,
      font_size_labels = 9.5
    )
    plots[[k]] <- res_k$plot
    df_k <- res_k$table
    df_k$Metric <- sp$col
    df_k <- df_k[, c("Metric", "Row_Method", "Col_Method", "Hypothesis", "p_raw", "p_bonf", "Signif")]
    csv_parts[[k]] <- df_k

    w_ind <- if (length(avail) >= 6L) 11 else 8.5
    h_ind <- if (length(avail) >= 6L) 7.5 else 6.0
    ggplot2::ggsave(
      filename = file.path(tbl_dir, paste0("wilcox_bonf_", sp$col, ".png")),
      plot = res_k$plot, device = "png", width = w_ind, height = h_ind, dpi = 300, bg = "white"
    )
  }

  combined <- gridExtra::arrangeGrob(grobs = plots, nrow = 2, ncol = 2)
  supp_png <- file.path(fig_dir_supp, "fig_supp_cv_wilcoxon_bonferroni_2x2.png")
  ggplot2::ggsave(
    filename = supp_png, plot = combined, device = "png",
    width = 20, height = 15, dpi = 300, bg = "white"
  )

  all_tbl <- do.call(rbind, csv_parts)
  rownames(all_tbl) <- NULL
  csv_path <- file.path(cv_dir, "cv_wilcoxon_bonferroni_pvalues.csv")
  write.csv(all_tbl, file = csv_path, row.names = FALSE)

  cat("Step 05 [Wilcoxon Bonf.]: Saved 2x2 table:", supp_png, "\n")
  cat("Step 05 [Wilcoxon Bonf.]: Saved CSV table:", csv_path, "\n")
  invisible(list(table = all_tbl, plots = plots, supp_png = supp_png, csv_path = csv_path))
}

generate_cv_summary_table <- function(cv_dir, fig_dir_supp) {
  ensure_dir(cv_dir)
  ensure_dir(fig_dir_supp)

  method_specs <- list(
    list(method = "Empirical", main = "fold_metrics_Empirical.rds", p45 = "fold_metrics_Empirical_p45.rds"),
    list(method = "UBK",       main = "fold_metrics_UBK.rds",       p45 = "fold_metrics_UBK_p45.rds"),
    list(method = "Frechet",   main = "fold_metrics_Frechet.rds",   p45 = "fold_metrics_Frechet_p45.rds"),
    list(method = "CFRK",      main = "fold_metrics_CFRK.rds",      p45 = "fold_metrics_CFRK_p45.rds"),
    list(method = "MQSR",      main = "fold_metrics_MQSR.rds",      p45 = "fold_metrics_MQSR_p45.rds"),
    list(method = "BSA-FRK",   main = "fold_metrics_BSA_FRK.rds",   p45 = "fold_metrics_BSA_FRK_p45.rds")
  )

  calc_stats <- function(x) {
    x <- as.numeric(x)
    x <- x[is.finite(x)]
    if (length(x) == 0L) return(c(mean = NA_real_, median = NA_real_, sd = NA_real_))
    c(mean = mean(x), median = stats::median(x), sd = stats::sd(x))
  }

  rows <- list()
  for (sp in method_specs) {
    f_main <- file.path(cv_dir, sp$main)
    if (!file.exists(f_main)) next
    dm <- readRDS(f_main)
    f_p45 <- file.path(cv_dir, sp$p45)
    dp <- if (file.exists(f_p45)) readRDS(f_p45) else NULL

    s_p   <- calc_stats(dm$RMSE_p)
    s_p45 <- if (!is.null(dp)) calc_stats(dp$RMSE_p45) else c(mean = NA_real_, median = NA_real_, sd = NA_real_)
    s_q95 <- calc_stats(dm$RMSE_q95)
    s_w2  <- calc_stats(dm$W2)
    s_cr  <- calc_stats(dm$CRPS)

    rows[[length(rows) + 1L]] <- data.frame(
      method          = sp$method,
      RMSE_p_mean     = s_p[["mean"]],   RMSE_p_median   = s_p[["median"]],   RMSE_p_sd   = s_p[["sd"]],
      RMSE_p45_mean   = s_p45[["mean"]], RMSE_p45_median = s_p45[["median"]], RMSE_p45_sd = s_p45[["sd"]],
      RMSE_q95_mean   = s_q95[["mean"]], RMSE_q95_median = s_q95[["median"]], RMSE_q95_sd = s_q95[["sd"]],
      W2_mean         = s_w2[["mean"]],  W2_median       = s_w2[["median"]],  W2_sd       = s_w2[["sd"]],
      CRPS_mean       = s_cr[["mean"]],  CRPS_median     = s_cr[["median"]],  CRPS_sd     = s_cr[["sd"]],
      stringsAsFactors = FALSE
    )
  }

  if (length(rows) == 0L) {
    stop("No fold_metrics_*.rds files found in ", cv_dir)
  }

  summary_df <- do.call(rbind, rows)
  rownames(summary_df) <- NULL
  csv_path <- file.path(cv_dir, "cv_summary_mean_median_sd.csv")
  write.csv(summary_df, file = csv_path, row.names = FALSE)

  fig_path <- file.path(fig_dir_supp, "fig_supp_cv_summary_table.png")
  plot_cv_summary_table(summary_df = summary_df, out_path = fig_path)

  cat("Step 05 [CV Summary Table]: Saved figure:", fig_path, "\n")
  cat("Step 05 [CV Summary Table]: Saved CSV:", csv_path, "\n")
  invisible(list(summary = summary_df, fig_path = fig_path, csv_path = csv_path))
}

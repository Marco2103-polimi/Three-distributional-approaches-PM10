agg_mean_by_area <- function(mat, area_ids) {
  valid <- !is.na(area_ids)
  g <- as.character(area_ids[valid])
  m <- as.matrix(mat)[valid, , drop = FALSE]
  sums <- rowsum(m, group = g, na.rm = TRUE)
  counts <- rowsum((!is.na(m)) * 1, group = g)
  res <- sums / counts
  res[counts == 0] <- NA_real_
  res
}

run_municipal_gaussian_test <- function(diff_mat, label, alpha_sig = 0.05) {
  res_mat <- t(apply(diff_mat, 1, function(x) {
    x <- x[!is.na(x)]
    tt <- stats::t.test(x, mu = 0)
    c(
      mean_diff = unname(tt$estimate),
      sd_diff   = stats::sd(x),
      t_stat    = unname(tt$statistic),
      p_val     = tt$p.value
    )
  }))

  p_val_bonf <- stats::p.adjust(res_mat[, "p_val"], method = "bonferroni")

  df_res <- data.frame(
    id_area       = rownames(diff_mat),
    mean_diff     = res_mat[, "mean_diff"],
    sd_diff       = res_mat[, "sd_diff"],
    t_stat        = res_mat[, "t_stat"],
    p_val         = res_mat[, "p_val"],
    p_val_bonf    = p_val_bonf,
    rejected      = res_mat[, "p_val"] < alpha_sig,
    rejected_bonf = p_val_bonf < alpha_sig,
    stringsAsFactors = FALSE
  )

  cat("\n==================", label, "(municipal level) ==================\n")
  cat(sprintf("Municipalities tested: %d (alpha = %.2f)\n", sum(!is.na(df_res$p_val)), alpha_sig))
  cat(sprintf("Rejected (t-test): %d (%.2f%%)\n",
              sum(df_res$rejected, na.rm = TRUE), mean(df_res$rejected, na.rm = TRUE) * 100))
  cat(sprintf("Rejected (t-test + Bonferroni): %d (%.2f%%)\n",
              sum(df_res$rejected_bonf, na.rm = TRUE), mean(df_res$rejected_bonf, na.rm = TRUE) * 100))
  cat("Summary of municipal mean difference [ug/m^3]:\n")
  print(summary(df_res$mean_diff))

  df_res
}

run_global_gaussian_test <- function(x, label, alpha_sig = 0.05) {
  tt <- stats::t.test(x, mu = 0)
  cat("\n==================", label, "(global over municipal CV means) ==================\n")
  cat(sprintf(
    "N = %d | mean = %.4f | sd = %.4f | t = %.4f | p = %.4e | rejected = %s\n",
    length(x), unname(tt$estimate), stats::sd(x), unname(tt$statistic),
    tt$p.value, tt$p.value < alpha_sig
  ))
  tt
}

plot_trimming_rejection_map <- function(sh_merged, title_str, out_file, fill_col = "rejected") {
  p <- ggplot2::ggplot(sh_merged) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = .data[[fill_col]]),
      color = "gray35",
      linewidth = 0.05,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = c("TRUE" = "firebrick", "FALSE" = "grey92"),
      labels = c("TRUE" = "Different (H0 rejected)", "FALSE" = "Not different"),
      na.value = "transparent",
      name = ""
    ) +
    ggplot2::labs(title = title_str) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "bottom"
    )
  ggplot2::ggsave(out_file, plot = p, device = "pdf", width = 9, height = 6, bg = "white")
  invisible(p)
}

plot_trimming_mean_diff_map <- function(sh_merged, title_str, legend_name, out_file) {
  p <- ggplot2::ggplot(sh_merged) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = mean_diff),
      color = "gray35",
      linewidth = 0.05,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_gradient2(
      low = "steelblue4",
      mid = "white",
      high = "firebrick",
      midpoint = 0,
      na.value = "transparent",
      name = legend_name
    ) +
    ggplot2::labs(title = title_str) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "right"
    )
  ggplot2::ggsave(out_file, plot = p, device = "pdf", width = 9, height = 6, bg = "white")
  invisible(p)
}

generate_d0_trimming_cv_splits <- function(cfg, out_dir) {
  ensure_dir(out_dir)
  cp <- cfg$cv_params
  n_fold <- cp$n_fold

  d0_meta <- readRDS(file.path(cfg$paths$trim_inputs, "D0_metadata.rds"))
  locs <- d0_meta$locs
  n_obs_rip <- d0_meta$n_obs_rip

  y_d0 <- read.csv(file.path(cfg$paths$trim_inputs, "y.csv"))$x
  locs_rip_d0 <- as.matrix(read.csv(file.path(cfg$paths$trim_inputs, "locs_rip.csv"))[, -1L, drop = FALSE])
  X_rip_d0 <- as.matrix(read.csv(file.path(cfg$paths$trim_inputs, "X_rip.csv"))[, -1L, drop = FALSE])

  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  vec_locs_id_comuni <- map_stations_to_municipalities(locs, sh_area_north_geocoord, cfg$lon_scale)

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

  ref_folds_file <- file.path(cfg$paths$outputs_cv_s30, "folds_spatial.rds")
  if (file.exists(ref_folds_file)) {
    folds_ref <- readRDS(ref_folds_file)
    if (!identical(folds, folds_ref)) {
      warning("Generated D0 folds differ from existing outputs/cv/s-30-CV/folds_spatial.rds.")
    } else {
      cat("Check OK: D0 trimming CV folds are identical to folds_spatial.rds.\n")
    }
  }

  saveRDS(folds, file = file.path(out_dir, "folds_D0.rds"))
  station_to_obs <- split(seq_len(sum(n_obs_rip)), rep(seq_along(n_obs_rip), times = n_obs_rip))

  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(out_dir, paste0("fold", ind))
    ensure_dir(fold_dir)

    test_ids <- folds[[ind]]
    idxs_test_global <- integer(0)
    for (test_id in test_ids) {
      test_index_loc <- which(vec_locs_id_comuni == test_id)
      test_index_glob <- unlist(station_to_obs[test_index_loc], use.names = FALSE)
      idxs_test_global <- c(idxs_test_global, test_index_glob)
    }

    test_loc <- locs_rip_d0[idxs_test_global, , drop = FALSE]
    test_data <- y_d0[idxs_test_global]
    train_data <- y_d0[-idxs_test_global]
    train_covs <- X_rip_d0[-idxs_test_global, , drop = FALSE]
    train_locs <- locs_rip_d0[-idxs_test_global, , drop = FALSE]

    write_csv_formatted(train_locs,       file.path(fold_dir, "locs_rip_train.csv"), digits = 16)
    write_csv_formatted(train_data,       file.path(fold_dir, "y_train.csv"),        digits = 16)
    write_csv_formatted(train_covs,       file.path(fold_dir, "X_rip_train.csv"),    digits = 16)
    write_csv_formatted(test_data,        file.path(fold_dir, "y_test.csv"),         digits = 16)
    write_csv_formatted(test_loc,         file.path(fold_dir, "locs_rip_test.csv"),  digits = 16)
    write_csv_formatted(idxs_test_global, file.path(fold_dir, "glob_test_idxs.csv"), digits = 16)
  }

  cat(sprintf("D0 trimming CV splits saved in: %s\n", out_dir))
  invisible(folds)
}

run_d0_trimming_cv_fit <- function(cfg, out_dir) {
  n_fold <- cfg$cv_params$n_fold
  cat(sprintf("=== Extra [Sensitivity]: Running mqsr_trimming across %d D0 CV folds ===\n", n_fold))

  jobs_list <- lapply(seq_len(n_fold), function(ind) {
    fold_dir <- file.path(out_dir, paste0("fold", ind))
    list(
      tag = sprintf("fold%02d", ind),
      args_named = c(
        "mesh-dir" = cfg$paths$mesh_dir,
        "y"        = file.path(fold_dir, "y_train.csv"),
        "locs"     = file.path(fold_dir, "locs_rip_train.csv"),
        "X"        = file.path(fold_dir, "X_rip_train.csv"),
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
    log_prefix = "extra_trim_cv"
  )
}

evaluate_d0_trimming_cv_bias <- function(cfg, out_dir) {
  n_fold <- cfg$cv_params$n_fold
  alpha_sig <- cfg$extra_params$alpha_sig
  img_dir <- file.path(out_dir, "img")
  ensure_dir(img_dir)

  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  sh_area_north_geocoord$id_area <- as.character(sh_area_north_geocoord$id_area)
  df_nodes_areas <- readRDS(file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds"))

  mesh <- readRDS(file.path(cfg$paths$geometries, "mesh_canotto_inla/mesh.RData"))
  FEMbasis <- fdaPDE::create.FEM.basis(mesh)

  eval_points_raw <- readRDS(file.path(cfg$paths$geometries, "EvalPoints_grid.rds"))
  eval_points_scaled <- eval_points_raw
  eval_points_scaled[, 1] <- eval_points_scaled[, 1] * cfg$lon_scale
  neval <- nrow(eval_points_scaled)

  dens_eval <- read.csv(file.path(cfg$paths$covariates, "density_northitaly_eval.csv"))$V1
  alt_eval  <- read.csv(file.path(cfg$paths$covariates, "altitude_northitaly_eval.csv"))$x
  X_eval <- build_covariate_matrix(dens_eval, alt_eval)

  Q1_D0_eval  <- as.numeric(readRDS(file.path(cfg$paths$outputs_trim, "Q_1.rds")))
  Q99_D0_eval <- as.numeric(readRDS(file.path(cfg$paths$outputs_trim, "Q_99.rds")))

  Q1_cv_eval_mat  <- matrix(NA_real_, nrow = neval, ncol = n_fold)
  Q99_cv_eval_mat <- matrix(NA_real_, nrow = neval, ncol = n_fold)

  for (ind in seq_len(n_fold)) {
    fold_dir <- file.path(out_dir, paste0("fold", ind))

    f1    <- read.csv(file.path(fold_dir, "f_1.csv"), header = FALSE)$V1
    beta1 <- suppressWarnings(read.csv(file.path(fold_dir, "beta_1.csv"), header = FALSE)$V1)
    Q1_cv_eval_mat[, ind] <- (
      as.numeric(fdaPDE::eval.FEM(fdaPDE::FEM(f1, FEMbasis), locations = eval_points_scaled)) +
        as.numeric(X_eval %*% beta1)
    ) * cfg$y_scale

    f99    <- read.csv(file.path(fold_dir, "f_99.csv"), header = FALSE)$V1
    beta99 <- suppressWarnings(read.csv(file.path(fold_dir, "beta_99.csv"), header = FALSE)$V1)
    Q99_cv_eval_mat[, ind] <- (
      as.numeric(fdaPDE::eval.FEM(fdaPDE::FEM(f99, FEMbasis), locations = eval_points_scaled)) +
        as.numeric(X_eval %*% beta99)
    ) * cfg$y_scale
  }

  Q1_D0_com  <- agg_mean_by_area(matrix(Q1_D0_eval,  ncol = 1L), df_nodes_areas$id_area)
  Q99_D0_com <- agg_mean_by_area(matrix(Q99_D0_eval, ncol = 1L), df_nodes_areas$id_area)
  Q1_cv_com  <- agg_mean_by_area(Q1_cv_eval_mat,  df_nodes_areas$id_area)
  Q99_cv_com <- agg_mean_by_area(Q99_cv_eval_mat, df_nodes_areas$id_area)

  saveRDS(
    list(Q1_D0 = Q1_D0_com, Q99_D0 = Q99_D0_com, Q1_cv = Q1_cv_com, Q99_cv = Q99_cv_com),
    file = file.path(out_dir, "municipal_Q1_Q99_D0_vs_CV.rds")
  )

  diff_Q1_com  <- matrix(Q1_D0_com[, 1L],  nrow = nrow(Q1_cv_com),  ncol = n_fold) - Q1_cv_com
  diff_Q99_com <- matrix(Q99_D0_com[, 1L], nrow = nrow(Q99_cv_com), ncol = n_fold) - Q99_cv_com
  rownames(diff_Q1_com)  <- rownames(Q1_cv_com)
  rownames(diff_Q99_com) <- rownames(Q99_cv_com)

  res_Q1_com  <- run_municipal_gaussian_test(diff_Q1_com,  "Q1 (1%)",   alpha_sig = alpha_sig)
  res_Q99_com <- run_municipal_gaussian_test(diff_Q99_com, "Q99 (99%)", alpha_sig = alpha_sig)

  saveRDS(
    list(Q1 = res_Q1_com, Q99 = res_Q99_com),
    file = file.path(out_dir, "municipal_test_Q1_Q99_results.rds")
  )

  cat(sprintf("Min p-value Q1 (Bonferroni):  %.4e\n", min(res_Q1_com$p_val_bonf,  na.rm = TRUE)))
  cat(sprintf("Min p-value Q99 (Bonferroni): %.4e\n", min(res_Q99_com$p_val_bonf, na.rm = TRUE)))

  sh_Q1  <- merge(sh_area_north_geocoord, res_Q1_com,  by = "id_area", all.x = TRUE)
  sh_Q99 <- merge(sh_area_north_geocoord, res_Q99_com, by = "id_area", all.x = TRUE)

  plot_trimming_rejection_map(
    sh_Q1,
    paste0("Q1: municipalities rejecting H0 (t-test, alpha = ", alpha_sig, ")"),
    file.path(img_dir, "map_rejected_Q1.pdf")
  )
  plot_trimming_mean_diff_map(
    sh_Q1,
    "Q1: municipal mean difference (Q1_D0 - mean(Q1_k))",
    "ug/m^3",
    file.path(img_dir, "map_mean_diff_Q1_comuni.pdf")
  )
  plot_trimming_rejection_map(
    sh_Q99,
    paste0("Q99: municipalities rejecting H0 (t-test, alpha = ", alpha_sig, ")"),
    file.path(img_dir, "map_rejected_Q99.pdf")
  )
  plot_trimming_mean_diff_map(
    sh_Q99,
    "Q99: municipal mean difference (Q99_D0 - mean(Q99_k))",
    "ug/m^3",
    file.path(img_dir, "map_mean_diff_Q99_comuni.pdf")
  )

  plot_trimming_rejection_map(
    sh_Q1,
    paste0("Q1: municipalities rejecting H0 (t-test + Bonferroni, alpha = ", alpha_sig, ")"),
    file.path(img_dir, "map_rejected_Q1_bonferroni.pdf"),
    fill_col = "rejected_bonf"
  )
  plot_trimming_rejection_map(
    sh_Q99,
    paste0("Q99: municipalities rejecting H0 (t-test + Bonferroni, alpha = ", alpha_sig, ")"),
    file.path(img_dir, "map_rejected_Q99_bonferroni.pdf"),
    fill_col = "rejected_bonf"
  )

  mean_diff_Q1_com  <- rowMeans(diff_Q1_com,  na.rm = TRUE)
  mean_diff_Q1_com  <- mean_diff_Q1_com[!is.na(mean_diff_Q1_com)]
  mean_diff_Q99_com <- rowMeans(diff_Q99_com, na.rm = TRUE)
  mean_diff_Q99_com <- mean_diff_Q99_com[!is.na(mean_diff_Q99_com)]

  tt_Q1_glob  <- run_global_gaussian_test(mean_diff_Q1_com,  "Q1 (1%)",   alpha_sig = alpha_sig)
  tt_Q99_glob <- run_global_gaussian_test(mean_diff_Q99_com, "Q99 (99%)", alpha_sig = alpha_sig)

  p_glob1 <- ggplot2::ggplot(
    data.frame(quantile = factor("Q1", levels = "Q1"), diff = mean_diff_Q1_com),
    ggplot2::aes(x = quantile, y = diff)
  ) +
    ggplot2::geom_boxplot(fill = "grey85", outlier.size = 0.8, outlier.alpha = 0.5) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "firebrick") +
    ggplot2::labs(title = "Municipal mean differences across CV folds (Q1_D0 - mean(Q1_CV))",
                  x = "", y = "ug/m^3") +
    ggplot2::theme_minimal()

  p_glob99 <- ggplot2::ggplot(
    data.frame(quantile = factor("Q99", levels = "Q99"), diff = mean_diff_Q99_com),
    ggplot2::aes(x = quantile, y = diff)
  ) +
    ggplot2::geom_boxplot(fill = "grey85", outlier.size = 0.8, outlier.alpha = 0.5) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "firebrick") +
    ggplot2::labs(title = "Municipal mean differences across CV folds (Q99_D0 - mean(Q99_CV))",
                  x = "", y = "ug/m^3") +
    ggplot2::theme_minimal()

  ggplot2::ggsave(
    file.path(img_dir, "boxplot_global_municipal_means_Q1.pdf"),
    plot = p_glob1, device = "pdf", width = 6, height = 5, bg = "white"
  )
  ggplot2::ggsave(
    file.path(img_dir, "boxplot_global_municipal_means_Q99.pdf"),
    plot = p_glob99, device = "pdf", width = 6, height = 5, bg = "white"
  )

  invisible(list(
    municipal = list(Q1 = res_Q1_com, Q99 = res_Q99_com),
    global = list(Q1 = tt_Q1_glob, Q99 = tt_Q99_glob)
  ))
}

run_extra_trimming_cv_bias_check <- function(cfg) {
  cat("=== Extra [Sensitivity]: Trimming CV bias check (Q1, Q99 on D0 vs s-30-CV) ===\n")
  out_dir <- file.path(cfg$paths$outputs_extra_sens, "trimming_cv_bias/s-30-CV")
  ensure_dir(out_dir)

  generate_d0_trimming_cv_splits(cfg, out_dir = out_dir)
  run_d0_trimming_cv_fit(cfg, out_dir = out_dir)
  res <- evaluate_d0_trimming_cv_bias(cfg, out_dir = out_dir)

  cat("Extra trimming CV bias check complete. Outputs in:", out_dir, "\n")
  invisible(res)
}

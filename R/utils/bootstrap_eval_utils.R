compute_mbd_uq_features <- function(prob_matrix) {
  suppressPackageStartupMessages(requireNamespace("roahd", quietly = TRUE))
  B <- nrow(prob_matrix)
  depths <- as.numeric(roahd::MBD(Data = prob_matrix))

  median_idx <- which.max(depths)
  median_surface <- as.numeric(prob_matrix[median_idx, ])
  median_surface[median_surface < 0 & median_surface > -1e-15] <- 0

  sorted_idx <- order(depths, decreasing = TRUE)
  n_bag <- ceiling(B * 0.5)
  bag_idx <- sorted_idx[seq_len(n_bag)]
  bag_surfaces <- prob_matrix[bag_idx, , drop = FALSE]

  bag_lower <- apply(bag_surfaces, 2L, min)
  bag_upper <- apply(bag_surfaces, 2L, max)
  bag_width <- bag_upper - bag_lower

  list(
    depths         = depths,
    median_surface = median_surface,
    bag_lower      = bag_lower,
    bag_upper      = bag_upper,
    bag_width      = bag_width,
    boot_mean      = colMeans(prob_matrix),
    boot_sd        = apply(prob_matrix, 2L, stats::sd)
  )
}

compute_showcase_point_densities_for_boot <- function(cfg, showcase_map, muni_targets) {
  sh_ids <- as.character(muni_targets$id_area)
  alphas <- cfg$mqsr_alphas
  cp <- cfg$cv_params
  dp <- cfg$density_params

  area_avg_mqsr <- readRDS(file.path(cfg$paths$outputs_mqsr, "area_avg.rds"))
  fpca_bsa <- readRDS(file.path(cfg$paths$outputs_bsa_frk, "bsa_frk_fpca.rds"))
  scores_bsa <- readRDS(file.path(cfg$paths$outputs_bsa_frk, "bsa_frk_scores_fit.rds"))

  z_grid <- fpca_bsa$z_grid
  n_z <- length(z_grid)
  z_step <- 1 / n_z

  mqsr_pts <- vector("list", length(showcase_map))
  bsa_pts  <- vector("list", length(showcase_map))
  names(mqsr_pts) <- names(showcase_map)
  names(bsa_pts)  <- names(showcase_map)

  for (nm in names(showcase_map)) {
    id_i <- as.character(showcase_map[[nm]]$id_area)
    t_idx <- match(id_i, sh_ids)
    q1_i <- muni_targets$Q1[t_idx]
    q99_i <- muni_targets$Q99[t_idx]

    q_p <- as.numeric(area_avg_mqsr[[id_i]]) * cfg$y_scale
    basis_i <- build_adaptive_gaussian_basis(
      quantiles_p = q_p,
      num_basis = dp$num_basis,
      scale_sd_denom = dp$scale_sd_denom,
      support_min = q1_i,
      support_max = q99_i
    )
    res_mqsr <- reconstruct_density_qp(
      quantiles_p = q_p,
      alphas = alphas,
      mean_basis = basis_i$mean_basis,
      sd_basis = basis_i$sd_basis,
      start_prediction_support = q1_i,
      end_prediction_support = q99_i,
      n_points_support = dp$n_points_support,
      n_points_pred_support = dp$n_points_pred_support,
      lambda_reg = dp$lambda_reg,
      normalize_pdf = dp$normalize_pdf
    )
    mqsr_pts[[nm]] <- cbind(x = res_mqsr$support_pred, pdf = res_mqsr$dens_seq_x_pred)

    scores_i <- as.numeric(scores_bsa$score_mat[t_idx, ])
    eval_clr <- fpca_bsa$mean_eval + as.vector(fpca_bsa$harm_eval %*% scores_i)
    aligned_dens <- as.vector(robCompositions::fcenLRinv(z = z_grid, z_step = z_step, eval_clr))
    x_grid <- seq(q1_i, q99_i, length.out = n_z)
    x_step <- diff(x_grid)[1L]
    norm_const <- robCompositions::trapzc(step = x_step, f = aligned_dens)
    orig_dens <- aligned_dens / norm_const
    supp_500 <- seq(q1_i, q99_i, length.out = dp$n_points_pred_support)
    dens_500 <- stats::approx(x = x_grid, y = orig_dens, xout = supp_500, rule = 2)$y
    bsa_pts[[nm]] <- cbind(x = supp_500, pdf = dens_500)
  }

  list(MQSR = mqsr_pts, `BSA-FRK` = bsa_pts)
}

plot_boot_uq_grid_3x3 <- function(sh_area, uq_sf_df, out_path, trans_unc = "identity") {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
    library(sf)
  })
  ensure_dir(dirname(out_path))

  pred_lim <- range(uq_sf_df$value[uq_sf_df$Metric == "Prediction"], na.rm = TRUE)
  sd_lim   <- range(uq_sf_df$value[uq_sf_df$Metric == "Std. Dev."], na.rm = TRUE)
  bw_lim   <- range(uq_sf_df$value[uq_sf_df$Metric == "Bag Width"], na.rm = TRUE)

  base_theme <- theme_minimal() +
    theme(
      axis.title = element_blank(),
      panel.grid.major = element_line(color = "gray92", linewidth = 0.35),
      panel.grid.minor = element_blank(),
      panel.spacing.x = unit(0.4, "lines"),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 12),
      legend.key.height = unit(0.85, "cm"),
      plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt")
    )

  p_pred <- ggplot(uq_sf_df[uq_sf_df$Metric == "Prediction", ]) +
    geom_sf(aes(fill = value), color = "gray25", linewidth = 0.05, na.rm = TRUE) +
    scale_fill_viridis_c(option = "viridis", name = "Exc. prob.", limits = pred_lim) +
    scale_x_continuous(breaks = seq(7, 13, by = 2), labels = paste0(seq(7, 13, by = 2), "\u00B0E")) +
    scale_y_continuous(breaks = seq(44, 47, by = 1), labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")) +
    facet_wrap(~ Method, ncol = 3) +
    base_theme +
    theme(
      strip.background = element_rect(fill = "#B3B3B3", color = NA),
      strip.text = element_text(size = 18, face = "bold", color = "black"),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(color = "black", size = 13)
    )

  p_sd <- ggplot(uq_sf_df[uq_sf_df$Metric == "Std. Dev.", ]) +
    geom_sf(aes(fill = value), color = "gray25", linewidth = 0.05, na.rm = TRUE) +
    scale_fill_viridis_c(option = "inferno", name = "Std. dev.", limits = sd_lim, trans = trans_unc) +
    scale_x_continuous(breaks = seq(7, 13, by = 2), labels = paste0(seq(7, 13, by = 2), "\u00B0E")) +
    scale_y_continuous(breaks = seq(44, 47, by = 1), labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")) +
    facet_wrap(~ Method, ncol = 3) +
    base_theme +
    theme(
      strip.background = element_blank(),
      strip.text = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(color = "black", size = 13)
    )

  p_bw <- ggplot(uq_sf_df[uq_sf_df$Metric == "Bag Width", ]) +
    geom_sf(aes(fill = value), color = "gray25", linewidth = 0.05, na.rm = TRUE) +
    scale_fill_viridis_c(option = "inferno", name = "Bag width", limits = bw_lim, trans = trans_unc) +
    scale_x_continuous(breaks = seq(7, 13, by = 2), labels = paste0(seq(7, 13, by = 2), "\u00B0E")) +
    scale_y_continuous(breaks = seq(44, 47, by = 1), labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")) +
    facet_wrap(~ Method, ncol = 3) +
    base_theme +
    theme(
      strip.background = element_blank(),
      strip.text = element_blank(),
      axis.text.x = element_text(color = "black", size = 13),
      axis.text.y = element_text(color = "black", size = 13)
    )

  plot_grid <- p_pred / p_sd / p_bw
  if (grepl("\\.png$", out_path, ignore.case = TRUE)) {
    ggsave(filename = out_path, plot = plot_grid, width = 18, height = 12, dpi = 300, bg = "white")
  } else {
    ggsave(filename = out_path, plot = plot_grid, width = 18, height = 12, device = grDevices::cairo_pdf)
  }
  invisible(out_path)
}

plot_boot_q95_sd_comparison <- function(sh_area, q95_sd_mqsr, q95_sd_bsa, out_compare_path, out_diff_path = NULL) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(sf)
  })
  ensure_dir(dirname(out_compare_path))
  if (!is.null(out_diff_path)) ensure_dir(dirname(out_diff_path))

  sh_ids <- as.character(sh_area$id_area)
  north_outline <- sf::st_union(sf::st_make_valid(sh_area))

  df_both <- rbind(
    data.frame(id_area = sh_ids, sd_q95 = q95_sd_mqsr, Method = "MQSR", stringsAsFactors = FALSE),
    data.frame(id_area = sh_ids, sd_q95 = q95_sd_bsa,  Method = "BSA-FRK", stringsAsFactors = FALSE)
  )
  sf_both <- merge(sh_area, df_both, by = "id_area", all.x = TRUE)
  sf_both$Method <- factor(sf_both$Method, levels = c("MQSR", "BSA-FRK"))
  common_lim <- range(sf_both$sd_q95, na.rm = TRUE)

  p_cmp <- ggplot(sf_both) +
    geom_sf(aes(fill = sd_q95), color = NA, na.rm = TRUE) +
    geom_sf(data = north_outline, fill = NA, color = "gray25", linewidth = 0.35, inherit.aes = FALSE) +
    scale_fill_viridis_c(
      option = "inferno",
      name = expression("Std. dev. (" * q[0.95] * ")"),
      limits = common_lim
    ) +
    scale_x_continuous(breaks = seq(7, 13, by = 2), labels = paste0(seq(7, 13, by = 2), "\u00B0E")) +
    scale_y_continuous(breaks = seq(44, 47, by = 1), labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")) +
    facet_wrap(~ Method, ncol = 2) +
    theme_minimal() +
    theme(
      strip.background = element_rect(fill = "#B3B3B3", color = NA),
      strip.text = element_text(size = 16, face = "bold", color = "black"),
      axis.text = element_text(color = "black", size = 13),
      axis.title = element_blank(),
      panel.grid.major = element_line(color = "gray92", linewidth = 0.35),
      panel.grid.minor = element_blank(),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12)
    )
  ggsave(filename = out_compare_path, plot = p_cmp, width = 16, height = 7, device = grDevices::cairo_pdf, bg = "white")

  if (!is.null(out_diff_path)) {
    df_diff <- data.frame(id_area = sh_ids, diff_sd = q95_sd_mqsr - q95_sd_bsa, stringsAsFactors = FALSE)
    sf_diff <- merge(sh_area, df_diff, by = "id_area", all.x = TRUE)
    max_abs <- max(abs(sf_diff$diff_sd), na.rm = TRUE)

    p_diff <- ggplot(sf_diff) +
      geom_sf(aes(fill = diff_sd), color = "gray35", linewidth = 0.08, na.rm = TRUE) +
      scale_fill_gradient2(
        low = "#2166AC", mid = "white", high = "#B2182B",
        midpoint = 0,
        limits = c(-max_abs, max_abs),
        name = "SD(MQSR) - SD(BSA-FRK)"
      ) +
      scale_x_continuous(breaks = seq(7, 14, by = 2), labels = paste0(seq(7, 14, by = 2), "\u00B0E")) +
      scale_y_continuous(breaks = seq(44, 47, by = 1), labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")) +
      theme_minimal() +
      theme(
        axis.text = element_text(color = "black", size = 14),
        axis.title = element_blank(),
        panel.grid.major = element_line(color = "gray90"),
        panel.grid.minor = element_blank()
      )
    ggsave(filename = out_diff_path, plot = p_diff, width = 10, height = 7, device = grDevices::cairo_pdf)
  }
  invisible(list(compare = out_compare_path, diff = out_diff_path))
}

plot_boot_showcase_densities <- function(mqsr_boot_dens,
                                         bsa_boot_dens,
                                         point_dens,
                                         target_names,
                                         threshold = 50,
                                         out_grey_path,
                                         out_clr_path = NULL) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(robCompositions)
    library(fdaPOIFD)
  })
  ensure_dir(dirname(out_grey_path))
  if (!is.null(out_clr_path)) ensure_dir(dirname(out_clr_path))

  boot_rows <- list()
  pred_rows <- list()

  for (nm in target_names) {
    pair_list <- list(MQSR = mqsr_boot_dens[[nm]], `BSA-FRK` = bsa_boot_dens[[nm]])
    for (m_name in names(pair_list)) {
      reps_m <- pair_list[[m_name]]
      B <- length(reps_m)
      n_pts <- nrow(reps_m[[1L]])
      mat_clr <- matrix(NA_real_, nrow = n_pts, ncol = B)
      colnames(mat_clr) <- as.character(seq_len(B))

      for (b in seq_len(B)) {
        mat_b <- reps_m[[b]]
        supp_b <- mat_b[, 1L]
        dens_b <- pmax(mat_b[, 2L], 0)
        step_b <- (max(supp_b) - min(supp_b)) / (n_pts - 1L)
        mat_clr[, b] <- as.numeric(robCompositions::fcenLR(
          z = supp_b, z_step = step_b, density = pmax(dens_b, 1e-12)
        ))
      }

      depths_mbd <- as.numeric(fdaPOIFD::POIFD(data = mat_clr, type = "MBD"))
      depth_rank <- rank(depths_mbd, ties.method = "first") / B

      for (b in seq_len(B)) {
        mat_b <- reps_m[[b]]
        boot_rows[[length(boot_rows) + 1L]] <- data.frame(
          Municipality = nm,
          Method = m_name,
          Replicate = b,
          DepthNorm = depth_rank[b],
          x = mat_b[, 1L],
          y = pmax(mat_b[, 2L], 0),
          stringsAsFactors = FALSE
        )
      }

      pt_mat <- point_dens[[m_name]][[nm]]
      pred_rows[[length(pred_rows) + 1L]] <- data.frame(
        Municipality = nm,
        Method = m_name,
        x = pt_mat[, 1L],
        y = pmax(pt_mat[, 2L], 0),
        stringsAsFactors = FALSE
      )
    }
  }

  df_boot <- do.call(rbind, boot_rows)
  df_pred <- do.call(rbind, pred_rows)
  df_boot$Municipality <- factor(df_boot$Municipality, levels = target_names)
  df_pred$Municipality <- factor(df_pred$Municipality, levels = target_names)
  df_boot$Method <- factor(df_boot$Method, levels = c("MQSR", "BSA-FRK"))
  df_pred$Method <- factor(df_pred$Method, levels = c("MQSR", "BSA-FRK"))

  df_boot_ord <- df_boot[order(df_boot$DepthNorm), ]

  p_grey <- ggplot() +
    geom_line(
      data = df_boot,
      aes(x = x, y = y, group = Replicate),
      color = "grey55", alpha = 0.25, linewidth = 0.45
    ) +
    geom_line(
      data = df_pred,
      aes(x = x, y = y),
      color = "black", linetype = "dashed", linewidth = 0.9
    ) +
    geom_vline(xintercept = threshold, color = "#B2182B", linetype = "dotted", linewidth = 0.7) +
    facet_grid(Municipality ~ Method, scales = "free_y") +
    coord_cartesian(xlim = c(9, 100)) +
    labs(
      x = expression(PM[10] * " (" * mu * "g/" * m^3 * ")"),
      y = "Density",
      title = "Bootstrap PDF Envelopes vs Full-Sample Estimate"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      strip.text = element_text(size = 14, face = "bold"),
      panel.grid.minor = element_blank()
    )
  ggsave(filename = out_grey_path, plot = p_grey, width = 14, height = 10, device = grDevices::cairo_pdf)

  if (!is.null(out_clr_path)) {
    p_clr <- ggplot() +
      geom_line(
        data = df_boot_ord,
        aes(x = x, y = y, group = Replicate, color = DepthNorm),
        alpha = 0.85, linewidth = 0.55
      ) +
      geom_line(
        data = df_pred,
        aes(x = x, y = y),
        color = "black", linetype = "dashed", linewidth = 0.95
      ) +
      geom_vline(xintercept = threshold, color = "black", linetype = "dotted", linewidth = 0.6) +
      scale_color_gradientn(
        colours = c("blue", "cyan", "yellow", "red"),
        name = "CLR MBD rank"
      ) +
      facet_grid(Municipality ~ Method, scales = "free_y") +
      coord_cartesian(xlim = c(9, 100)) +
      labs(
        x = expression(PM[10] * " (" * mu * "g/" * m^3 * ")"),
        y = "Density",
        title = "Bootstrap Densities Colored by CLR Modified Band Depth"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        strip.text = element_text(size = 14, face = "bold"),
        panel.grid.minor = element_blank()
      )
    ggsave(filename = out_clr_path, plot = p_clr, width = 14, height = 10, device = grDevices::cairo_pdf)
  }

  invisible(list(grey = out_grey_path, clr_mbd = out_clr_path))
}

evaluate_all_boot_uq <- function(cfg, boot_dir = cfg$paths$outputs_boot_mb) {
  suppressPackageStartupMessages({
    library(sf)
    library(roahd)
    library(patchwork)
    library(ggplot2)
  })

  cat("=== Step 06 [All Models]: Bootstrap Uncertainty Quantification Comparison ===\n")
  ensure_dir(boot_dir)
  ensure_dir(cfg$paths$paper_figures_main)
  ensure_dir(cfg$paths$paper_figures_supp)

  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  sh_area_north_geocoord$id_area <- as.character(sh_area_north_geocoord$id_area)
  sh_ids <- sh_area_north_geocoord$id_area
  n_com <- length(sh_ids)

  cfrk_pt <- readRDS(file.path(cfg$paths$outputs_cfrk, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds")))
  mqsr_pt <- readRDS(file.path(cfg$paths$outputs_mqsr, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds")))
  bsa_pt  <- readRDS(file.path(cfg$paths$outputs_bsa_frk, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds")))

  align_pt <- function(df) {
    idx <- match(sh_ids, as.character(df$id_area))
    if (anyNA(idx)) stop("Municipality ID mismatch in point predictions.")
    as.numeric(df$z[idx])
  }
  pred_vecs <- list(
    CFRK      = align_pt(cfrk_pt),
    MQSR      = align_pt(mqsr_pt),
    `BSA-FRK` = align_pt(bsa_pt)
  )

  cfrk_boot <- readRDS(file.path(boot_dir, "cfrk", "cfrk_boot_exc_probs.rds"))
  mqsr_boot <- readRDS(file.path(boot_dir, "mqsr", "mqsr_boot_exc_probs.rds"))
  bsa_boot  <- readRDS(file.path(boot_dir, "bsa_frk", "bsa_frk_boot_exc_probs.rds"))

  align_boot_mat <- function(boot_obj) {
    mat <- boot_obj$prob_matrix
    idx <- match(sh_ids, colnames(mat))
    if (anyNA(idx)) stop("Municipality ID mismatch in bootstrap prob_matrix.")
    mat[, idx, drop = FALSE]
  }
  boot_mats <- list(
    CFRK      = align_boot_mat(cfrk_boot),
    MQSR      = align_boot_mat(mqsr_boot),
    `BSA-FRK` = align_boot_mat(bsa_boot)
  )

  uq_list <- lapply(boot_mats, compute_mbd_uq_features)

  long_rows <- list()
  summary_rows <- list()
  for (m_name in c("CFRK", "MQSR", "BSA-FRK")) {
    pred_v <- pred_vecs[[m_name]]
    uq_m <- uq_list[[m_name]]

    long_rows[[length(long_rows) + 1L]] <- data.frame(
      id_area = sh_ids, Method = m_name, Metric = "Prediction", value = pred_v, stringsAsFactors = FALSE
    )
    long_rows[[length(long_rows) + 1L]] <- data.frame(
      id_area = sh_ids, Method = m_name, Metric = "Std. Dev.", value = uq_m$boot_sd, stringsAsFactors = FALSE
    )
    long_rows[[length(long_rows) + 1L]] <- data.frame(
      id_area = sh_ids, Method = m_name, Metric = "Bag Width", value = uq_m$bag_width, stringsAsFactors = FALSE
    )

    summary_rows[[m_name]] <- data.frame(
      method = m_name,
      B = nrow(boot_mats[[m_name]]),
      n_municipalities = n_com,
      pred_mean = mean(pred_v),
      boot_mean_abs_diff = mean(abs(uq_m$boot_mean - pred_v)),
      sd_mean = mean(uq_m$boot_sd),
      sd_median = stats::median(uq_m$boot_sd),
      sd_p95 = as.numeric(stats::quantile(uq_m$boot_sd, 0.95)),
      sd_max = max(uq_m$boot_sd),
      bag_width_mean = mean(uq_m$bag_width),
      bag_width_median = stats::median(uq_m$bag_width),
      bag_width_p95 = as.numeric(stats::quantile(uq_m$bag_width, 0.95)),
      bag_width_max = max(uq_m$bag_width),
      stringsAsFactors = FALSE
    )
  }

  uq_long_df <- do.call(rbind, long_rows)
  uq_sf_df <- merge(sh_area_north_geocoord, uq_long_df, by = "id_area", all.x = TRUE)
  uq_sf_df$Method <- factor(uq_sf_df$Method, levels = c("CFRK", "MQSR", "BSA-FRK"))
  uq_sf_df$Metric <- factor(uq_sf_df$Metric, levels = c("Prediction", "Std. Dev.", "Bag Width"))

  plot_boot_uq_grid_3x3(
    sh_area = sh_area_north_geocoord,
    uq_sf_df = uq_sf_df,
    out_path = file.path(cfg$paths$paper_figures_main, "fig_boot_uq_grid_3x3.png"),
    trans_unc = "identity"
  )
  old_grid_pdf <- file.path(cfg$paths$paper_figures_main, "fig_boot_uq_grid_3x3.pdf")
  if (file.exists(old_grid_pdf)) unlink(old_grid_pdf)

  # Q95 SD comparison: MQSR vs BSA-FRK
  mqsr_q95_obj <- readRDS(file.path(boot_dir, "mqsr", "mqsr_boot_q95.rds"))
  bsa_q95_obj  <- readRDS(file.path(boot_dir, "bsa_frk", "bsa_frk_boot_q95.rds"))
  q95_mat_mqsr <- mqsr_q95_obj$q95_matrix[, match(sh_ids, colnames(mqsr_q95_obj$q95_matrix)), drop = FALSE]
  q95_mat_bsa  <- bsa_q95_obj$q95_matrix[, match(sh_ids, colnames(bsa_q95_obj$q95_matrix)), drop = FALSE]
  q95_sd_mqsr <- apply(q95_mat_mqsr, 2L, stats::sd)
  q95_sd_bsa  <- apply(q95_mat_bsa, 2L, stats::sd)

  plot_boot_q95_sd_comparison(
    sh_area = sh_area_north_geocoord,
    q95_sd_mqsr = q95_sd_mqsr,
    q95_sd_bsa = q95_sd_bsa,
    out_compare_path = file.path(cfg$paths$paper_figures_supp, "fig_supp_boot_q95_sd_mqsr_vs_bsafrk.pdf"),
    out_diff_path = NULL
  )

  # Showcase bootstrap densities (Milano, Sondrio)
  mqsr_dens_obj <- readRDS(file.path(boot_dir, "mqsr", "mqsr_boot_showcase_densities.rds"))
  bsa_dens_obj  <- readRDS(file.path(boot_dir, "bsa_frk", "bsa_frk_boot_showcase_densities.rds"))
  showcase_map <- mqsr_dens_obj$showcase_map
  muni_targets <- compute_municipal_trim_targets(cfg)
  point_dens <- compute_showcase_point_densities_for_boot(cfg, showcase_map, muni_targets)

  plot_boot_showcase_densities(
    mqsr_boot_dens = mqsr_dens_obj$densities,
    bsa_boot_dens = bsa_dens_obj$densities,
    point_dens = point_dens,
    target_names = cfg$cv_showcase_municipalities,
    threshold = cfg$exceedance_threshold,
    out_grey_path = file.path(cfg$paths$paper_figures_supp, "fig_supp_boot_densities_milano_sondrio.pdf"),
    out_clr_path = NULL
  )

  summary_df <- do.call(rbind, summary_rows)
  summary_df$q95_sd_mean <- c(NA_real_, mean(q95_sd_mqsr), mean(q95_sd_bsa))
  summary_df$q95_sd_median <- c(NA_real_, stats::median(q95_sd_mqsr), stats::median(q95_sd_bsa))
  summary_df$q95_sd_max <- c(NA_real_, max(q95_sd_mqsr), max(q95_sd_bsa))
  write.csv(summary_df, file = file.path(boot_dir, "boot_uq_summary_metrics.csv"), row.names = FALSE)

  saveRDS(
    list(
      uq_by_method = uq_list,
      q95_sd = list(MQSR = q95_sd_mqsr, `BSA-FRK` = q95_sd_bsa),
      summary = summary_df
    ),
    file = file.path(boot_dir, "boot_uq_summary.rds")
  )

  rplots_stray <- file.path(cfg$project_root, "Rplots.pdf")
  if (file.exists(rplots_stray)) unlink(rplots_stray)

  print(summary_df)
  cat("[All Models] Bootstrap UQ evaluation and PDF figures complete.\n")
  invisible(summary_df)
}

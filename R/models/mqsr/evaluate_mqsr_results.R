# ---------------------------------------------------------------------------------------------
# Quantile-crossing diagnostics at municipal level (municipal averages of the h quantile fields)
#   n_crossing_pairs : number of adjacent pairs (alpha_j, alpha_{j+1}) with q_{j+1} < q_j
#   max_crossing     : largest inversion max_j (q_j - q_{j+1})_+   [ug/m^3]
#   total_crossing   : sum_j (q_j - q_{j+1})_+                     [ug/m^3]
# ---------------------------------------------------------------------------------------------
compute_municipal_crossing <- function(area_avg, y_scale = 1) {
  stats <- vapply(area_avg, function(q) {
    d <- diff(as.numeric(q))
    inv <- pmax(-d, 0) * y_scale
    c(
      n_crossing_pairs = sum(d < 0, na.rm = TRUE),
      max_crossing = if (all(is.na(inv))) NA_real_ else max(inv, na.rm = TRUE),
      total_crossing = sum(inv, na.rm = TRUE)
    )
  }, numeric(3))
  data.frame(
    id_area = names(area_avg),
    n_crossing_pairs = as.integer(stats["n_crossing_pairs", ]),
    max_crossing = unname(stats["max_crossing", ]),
    total_crossing = unname(stats["total_crossing", ]),
    stringsAsFactors = FALSE
  )
}

# Two maps side by side (frequency, intensity); white = no crossing, increasingly red otherwise.
# limits_freq / limits_int allow common colour scales when comparing two fits.
plot_mqsr_crossing_maps <- function(sh_area,
                                    df_crossing,
                                    out_path,
                                    n_pairs,
                                    model_label = "MQSR",
                                    limits_freq = NULL,
                                    limits_int = NULL) {
  sh_area$id_area <- as.character(sh_area$id_area)
  idx <- match(sh_area$id_area, as.character(df_crossing$id_area))
  freq <- df_crossing$n_crossing_pairs[idx]
  inten <- df_crossing$max_crossing[idx]
  if (is.null(limits_freq)) limits_freq <- c(0, max(1, max(freq, na.rm = TRUE)))
  if (is.null(limits_int)) limits_int <- c(0, max(1e-6, max(inten, na.rm = TRUE)))

  n_cross_muni <- sum(df_crossing$n_crossing_pairs > 0, na.rm = TRUE)
  p_freq <- build_northitaly_map(
    sh_area = sh_area,
    values_vec = freq,
    title_str = paste0(model_label, ": crossing frequency (crossing pairs out of ", n_pairs,
                       "; ", n_cross_muni, "/", nrow(df_crossing), " municipalities)"),
    fill_scale = ggplot2::scale_fill_gradient(
      low = "white", high = "#B2182B", limits = limits_freq,
      name = "pairs", na.value = "transparent"
    )
  )
  p_int <- build_northitaly_map(
    sh_area = sh_area,
    values_vec = inten,
    title_str = paste0(model_label, ": crossing intensity (largest inversion, mug/m^3)"),
    fill_scale = ggplot2::scale_fill_gradient(
      low = "white", high = "#B2182B", limits = limits_int,
      name = "mug/m^3", na.value = "transparent"
    )
  )
  ensure_dir(dirname(out_path))
  combined <- gridExtra::arrangeGrob(p_freq, p_int, nrow = 1)
  ggplot2::ggsave(filename = out_path, plot = combined, device = "pdf", width = 20, height = 7, bg = "white")
  invisible(list(p_freq = p_freq, p_int = p_int))
}

reconstruct_local_trimmed_densities <- function(target_specs,
                                                area_avg,
                                                eval_points_scaled,
                                                Q1_eval_orig,
                                                Q99_eval_orig,
                                                cfg) {
  dp <- cfg$density_params
  alphas <- cfg$mqsr_alphas
  out <- list()

  for (nm in names(target_specs)) {
    spec <- target_specs[[nm]]
    id_str <- as.character(spec$id)
    target_lon <- if (isTRUE(cfg$lon_scale == 5 / 7)) spec$coords[1] * 5 / 7 else spec$coords[1] * cfg$lon_scale
    target_pt <- c(target_lon, spec$coords[2])
    dists_sq <- (eval_points_scaled[, 1] - target_pt[1])^2 + (eval_points_scaled[, 2] - target_pt[2])^2
    closest_idx <- which.min(dists_sq)

    q1_trim <- as.numeric(Q1_eval_orig[closest_idx])
    q99_trim <- as.numeric(Q99_eval_orig[closest_idx])
    quantiles_p <- area_avg[[id_str]] * cfg$y_scale

    basis <- build_gaussian_basis(
      support_min = q1_trim,
      support_max = q99_trim,
      num_basis = dp$num_basis,
      scale_sd_denom = dp$scale_sd_denom
    )
    res <- reconstruct_density_qp(
      quantiles_p = quantiles_p,
      alphas = alphas,
      mean_basis = basis$mean_basis,
      sd_basis = basis$sd_basis,
      start_prediction_support = q1_trim,
      end_prediction_support = q99_trim,
      n_points_support = dp$n_points_support,
      n_points_pred_support = dp$n_points_pred_support,
      lambda_reg = dp$lambda_reg,
      normalize_pdf = TRUE
    )
    out[[nm]] <- list(
      id_area = id_str,
      color = spec$color,
      support = res$support_pred,
      density = res$dens_seq_x_pred,
      q1_trim = q1_trim,
      q99_trim = q99_trim
    )
  }
  out
}

evaluate_mqsr_results <- function(cfg,
                                  fit_dir = cfg$paths$outputs_mqsr,
                                  out_dir = cfg$paths$outputs_mqsr,
                                  fig_dir_main = cfg$paths$paper_figures_main,
                                  fig_dir_supp = cfg$paths$paper_figures_supp) {
  cat("=== Step 04 [MQSR]: Results evaluation ===\n")
  ensure_dir(out_dir)
  ensure_dir(fig_dir_main)
  ensure_dir(fig_dir_supp)

  alphas <- cfg$mqsr_alphas
  h <- length(alphas)
  dp <- cfg$density_params

  mesh <- readRDS(file.path(cfg$paths$geometries, "mesh_canotto_inla/mesh.RData"))
  FEMbasis <- fdaPDE::create.FEM.basis(mesh)
  nnodes <- nrow(mesh$nodes)

  eval_points_raw <- readRDS(file.path(cfg$paths$geometries, "EvalPoints_grid.rds"))
  eval_points_scaled <- eval_points_raw
  eval_points_scaled[, 1] <- eval_points_scaled[, 1] * cfg$lon_scale
  neval <- nrow(eval_points_scaled)

  df_nodes_areas <- readRDS(file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds"))
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  sh_area_north_geocoord$id_area <- as.character(sh_area_north_geocoord$id_area)

  dens_eval <- read.csv(file.path(cfg$paths$covariates, "density_northitaly_eval.csv"))$V1
  alt_eval  <- read.csv(file.path(cfg$paths$covariates, "altitude_northitaly_eval.csv"))$x
  X_eval <- build_covariate_matrix(dens_eval, alt_eval)
  q <- ncol(X_eval)

  f_all <- read.csv(file.path(fit_dir, "f_all.csv"), header = FALSE)$V1
  beta_all <- suppressWarnings(
    read.csv(file.path(fit_dir, "beta_all.csv"), header = FALSE)$V1
  )

  # 1. Evaluate all 50 quantile fields on EvalPoints (scaled units)
  quantiles_eval <- numeric(neval * h)
  for (j in seq_len(h)) {
    f_j <- f_all[((j - 1L) * nnodes + 1L):(j * nnodes)]
    beta_j <- beta_all[((j - 1L) * q + 1L):(j * q)]
    f_eval_j <- as.vector(fdaPDE::eval.FEM(fdaPDE::FEM(coeff = f_j, FEMbasis = FEMbasis),
                                           locations = eval_points_scaled))
    quantiles_eval[((j - 1L) * neval + 1L):(j * neval)] <- f_eval_j + as.vector(X_eval %*% beta_j)
  }
  saveRDS(quantiles_eval, file = file.path(out_dir, "quantiles_eval.rds"))

  # 2. Municipal averages of quantiles (scaled units, ordered by appearance in df_nodes_areas)
  unique_ids <- as.character(unique(df_nodes_areas$id_area))
  counts_area <- as.vector(table(df_nodes_areas$id_area)[unique_ids])
  mat_qe <- matrix(quantiles_eval, nrow = neval, ncol = h)
  agg_mat <- rowsum(mat_qe, group = df_nodes_areas$id_area, reorder = FALSE)
  agg_mat <- agg_mat[unique_ids, , drop = FALSE] / counts_area

  area_avg <- lapply(seq_along(unique_ids), function(i) unname(as.numeric(agg_mat[i, ])))
  names(area_avg) <- unique_ids
  saveRDS(area_avg, file = file.path(out_dir, "area_avg.rds"))

  # 3. Exceedance probability > 50 ug/m^3 at municipal level
  thr_scaled <- cfg$exceedance_threshold / cfg$y_scale
  exc_probs <- vapply(unique_ids, function(id) {
    prob_sforamento_at_point(threshold = thr_scaled, quantiles_at_point = area_avg[[id]], alphas = alphas)
  }, numeric(1))
  df_exc_prob <- data.frame(
    id_area = as.numeric(unique_ids),
    z = unname(exc_probs),
    stringsAsFactors = FALSE
  )
  saveRDS(df_exc_prob, file = file.path(out_dir, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds")))

  # 4. Regulatory classification: > 35 days/year exceeding 50 ug/m^3
  df_exc_days <- data.frame(
    id_area = df_exc_prob$id_area,
    z = df_exc_prob$z,
    exceeds_days_limit = (df_exc_prob$z * 365) > cfg$exceedance_days_limit,
    stringsAsFactors = FALSE
  )
  saveRDS(df_exc_days, file = file.path(out_dir, paste0("df_exceedance_", cfg$exceedance_days_limit, "days_", cfg$exceedance_threshold, ".rds")))

  # 5. Municipal 95th percentile (original ug/m^3 units, sorted ascending by id_area)
  idx95 <- which(abs(alphas - cfg$target_quantile) < 1e-9)
  sorted_ids <- as.character(sort(unique(df_nodes_areas$id_area)))
  q95_vals <- vapply(sorted_ids, function(id) area_avg[[id]][idx95] * cfg$y_scale, numeric(1))
  df_q95 <- data.frame(
    id_area = as.numeric(sorted_ids),
    z = unname(q95_vals),
    stringsAsFactors = FALSE
  )
  saveRDS(df_q95, file = file.path(out_dir, "Q_95_areal.rds"))

  # 6. Full-region reconstructed PDFs for all 4,380 municipalities on common support
  area_avg_orig <- lapply(area_avg, function(v) v * cfg$y_scale)
  area_avg_vals <- unlist(area_avg_orig, use.names = FALSE)
  start_pred_common <- max(0, min(area_avg_vals, na.rm = TRUE))
  end_pred_common   <- max(area_avg_vals, na.rm = TRUE)
  support_pred_common <- seq(start_pred_common, end_pred_common, length.out = dp$n_points_pred_support)

  pdfs_comuni <- vector("list", length(unique_ids))
  names(pdfs_comuni) <- unique_ids
  for (i in seq_along(unique_ids)) {
    id_i <- unique_ids[i]
    q_p <- area_avg_orig[[id_i]]
    basis_i <- build_gaussian_basis(
      support_min = min(q_p, na.rm = TRUE),
      support_max = max(q_p, na.rm = TRUE),
      num_basis = dp$num_basis,
      scale_sd_denom = dp$scale_sd_denom
    )
    res_i <- reconstruct_density_qp(
      quantiles_p = q_p,
      alphas = alphas,
      mean_basis = basis_i$mean_basis,
      sd_basis = basis_i$sd_basis,
      start_prediction_support = start_pred_common,
      end_prediction_support = end_pred_common,
      n_points_support = dp$n_points_support,
      n_points_pred_support = dp$n_points_pred_support,
      lambda_reg = dp$lambda_reg,
      normalize_pdf = TRUE
    )
    pdfs_comuni[[id_i]] <- res_i$dens_seq_x_pred
  }
  pdfs_comuni_out <- list(support = support_pred_common, densities = pdfs_comuni)
  saveRDS(pdfs_comuni_out, file = file.path(out_dir, "pdfs_comuni.rds"))

  # 7. Imperia, Ravenna, Montichiari local-support normalized densities [Q1_trim, Q99_trim]
  Q1_eval <- readRDS(file.path(cfg$paths$outputs_trim, "Q_1.rds"))
  Q99_eval <- readRDS(file.path(cfg$paths$outputs_trim, "Q_99.rds"))
  pdfs_showcase <- reconstruct_local_trimmed_densities(
    target_specs = cfg$showcase_municipalities,
    area_avg = area_avg,
    eval_points_scaled = eval_points_scaled,
    Q1_eval_orig = Q1_eval,
    Q99_eval_orig = Q99_eval,
    cfg = cfg
  )
  saveRDS(pdfs_showcase, file = file.path(out_dir, "pdfs_imperia_ravenna_montichiari.rds"))

  # 8. Supplementary metrics (45 ug/m^3 / 18 days and WHO short-term Q99 classification)
  supp_thr_scaled <- cfg$supp_exceedance_threshold / cfg$y_scale
  supp_exc_probs <- vapply(unique_ids, function(id) {
    prob_sforamento_at_point(threshold = supp_thr_scaled, quantiles_at_point = area_avg[[id]], alphas = alphas)
  }, numeric(1))
  df_exc_prob_45 <- data.frame(
    id_area = as.numeric(unique_ids),
    z = unname(supp_exc_probs),
    stringsAsFactors = FALSE
  )
  saveRDS(df_exc_prob_45, file = file.path(out_dir, paste0("df_areal_solution-", cfg$supp_exceedance_threshold, ".rds")))

  df_exc_days_45 <- data.frame(
    id_area = df_exc_prob_45$id_area,
    z = df_exc_prob_45$z,
    exceeds_days_limit = (df_exc_prob_45$z * 365) > cfg$supp_exceedance_days_limit,
    stringsAsFactors = FALSE
  )
  saveRDS(df_exc_days_45, file = file.path(out_dir, paste0("df_exceedance_", cfg$supp_exceedance_days_limit, "days_", cfg$supp_exceedance_threshold, ".rds")))

  idx99 <- which(abs(alphas - cfg$who_target_quantile) < 1e-9)
  q99_vals <- vapply(unique_ids, function(id) area_avg[[id]][idx99] * cfg$y_scale, numeric(1))
  who_levels_st <- c(
    "<= 45 (AQG)",
    "(45, 50] (IT4)",
    "(50, 75] (IT3)",
    "(75, 100] (IT2)",
    "(100, 150] (IT1)",
    "> 150 (Oltre IT1)"
  )
  who_class_st <- cut(
    q99_vals,
    breaks = c(-Inf, 45, 50, 75, 100, 150, Inf),
    labels = who_levels_st,
    right = TRUE
  )
  df_who_short <- data.frame(
    id_area = as.numeric(unique_ids),
    q99_pm10 = unname(q99_vals),
    who_target = factor(who_class_st, levels = who_levels_st, ordered = TRUE),
    stringsAsFactors = FALSE
  )
  saveRDS(df_who_short, file = file.path(out_dir, "df_who_short.rds"))

  # 9. Generate main paper figures
  plot_exceedance_prob_map(
    sh_area = sh_area_north_geocoord,
    df_exc_prob = df_exc_prob,
    out_path = file.path(fig_dir_main, "fig_exc_prob_grid.pdf"),
    threshold = cfg$exceedance_threshold
  )
  plot_exceedance_days_map(
    sh_area = sh_area_north_geocoord,
    df_exc_days = df_exc_days,
    out_path = file.path(fig_dir_main, "fig_compliance_50ug_35days.pdf"),
    threshold = cfg$exceedance_threshold,
    days_limit = cfg$exceedance_days_limit
  )
  plot_q95_map(
    sh_area = sh_area_north_geocoord,
    df_q95 = df_q95,
    out_path = file.path(fig_dir_main, "fig_q95_comparison.pdf")
  )
  plot_showcase_densities(
    densities_list = pdfs_showcase,
    out_path = file.path(fig_dir_main, "fig_densities_imperia_ravenna_montichiari.pdf")
  )

  # 10. Generate supplementary figures
  plot_exceedance_days_map(
    sh_area = sh_area_north_geocoord,
    df_exc_days = df_exc_days_45,
    out_path = file.path(fig_dir_supp, "fig_supp_compliance_45ug_18days.pdf"),
    threshold = cfg$supp_exceedance_threshold,
    days_limit = cfg$supp_exceedance_days_limit
  )
  plot_who_short_term_map(
    sh_area = sh_area_north_geocoord,
    df_who_short = df_who_short,
    out_path = file.path(fig_dir_supp, "fig_supp_who_classification.pdf")
  )

  # 11. Quantile-crossing diagnostics at municipal level (table + frequency/intensity maps)
  df_crossing <- compute_municipal_crossing(area_avg, y_scale = cfg$y_scale)
  saveRDS(df_crossing, file = file.path(out_dir, "mqsr_crossing_municipal.rds"))
  write.csv(df_crossing, file = file.path(out_dir, "mqsr_crossing_municipal.csv"), row.names = FALSE)
  plot_mqsr_crossing_maps(
    sh_area = sh_area_north_geocoord,
    df_crossing = df_crossing,
    out_path = file.path(fig_dir_supp, "fig_supp_mqsr_crossing_maps.pdf"),
    n_pairs = h - 1L
  )
  cat(sprintf(
    "Step 04 [MQSR] crossing: %d/%d municipalities with at least one crossing pair (max inversion %.3f ug/m^3).\n",
    sum(df_crossing$n_crossing_pairs > 0), nrow(df_crossing), max(df_crossing$max_crossing, na.rm = TRUE)
  ))

  cat("Step 04 complete: saved MQSR results evaluation outputs, main figures, and supplementary figures.\n")
  invisible(list(
    area_avg = area_avg,
    df_exc_prob = df_exc_prob,
    df_exc_days = df_exc_days,
    df_exc_prob_45 = df_exc_prob_45,
    df_exc_days_45 = df_exc_days_45,
    df_who_short = df_who_short,
    df_q95 = df_q95,
    pdfs_comuni = pdfs_comuni_out,
    pdfs_showcase = pdfs_showcase,
    df_crossing = df_crossing
  ))
}

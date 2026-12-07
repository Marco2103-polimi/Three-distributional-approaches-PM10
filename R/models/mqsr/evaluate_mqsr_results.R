reconstruct_local_trimmed_densities <- function(target_specs,
                                                area_avg,
                                                muni_targets,
                                                cfg) {
  dp <- cfg$density_params
  alphas <- cfg$mqsr_alphas
  target_ids <- as.character(muni_targets$id_area)
  out <- list()

  for (nm in names(target_specs)) {
    spec <- target_specs[[nm]]
    id_str <- as.character(spec$id)
    t_idx <- match(id_str, target_ids)
    if (is.na(t_idx)) {
      stop("Missing municipal trimming target for showcase municipality ", nm, " (id_area=", id_str, ").")
    }

    q1_trim <- as.numeric(muni_targets$Q1[t_idx])
    q99_trim <- as.numeric(muni_targets$Q99[t_idx])
    quantiles_p <- area_avg[[id_str]] * cfg$y_scale

    basis <- build_adaptive_gaussian_basis(
      quantiles_p = quantiles_p,
      num_basis = dp$num_basis,
      scale_sd_denom = dp$scale_sd_denom,
      support_min = q1_trim,
      support_max = q99_trim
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
      normalize_pdf = dp$normalize_pdf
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
  if (!exists("compute_municipal_trim_targets", mode = "function")) {
    source(file.path(cfg$project_root, "R/models/bsa_frk/bsa_frk_core.R"))
  }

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

  # 3. Municipal QP density reconstruction on [Q1_muni, Q99_muni] & exceedance probabilities (50 and 45 ug/m^3)
  muni_targets <- compute_municipal_trim_targets(cfg)
  muni_target_ids <- as.character(muni_targets$id_area)
  muni_idx <- match(unique_ids, muni_target_ids)
  if (anyNA(muni_idx)) {
    stop("Missing municipal trim targets for ", sum(is.na(muni_idx)), " municipalities.")
  }

  area_avg_orig <- lapply(area_avg, function(v) v * cfg$y_scale)
  pdfs_comuni <- vector("list", length(unique_ids))
  names(pdfs_comuni) <- unique_ids
  exc_probs <- numeric(length(unique_ids))
  supp_exc_probs <- numeric(length(unique_ids))

  for (i in seq_along(unique_ids)) {
    id_i <- unique_ids[i]
    t_i <- muni_idx[i]
    q1_i <- as.numeric(muni_targets$Q1[t_i])
    q99_i <- as.numeric(muni_targets$Q99[t_i])
    q_p <- area_avg_orig[[id_i]]
    basis_i <- build_adaptive_gaussian_basis(
      quantiles_p = q_p,
      num_basis = dp$num_basis,
      scale_sd_denom = dp$scale_sd_denom,
      support_min = q1_i,
      support_max = q99_i
    )
    res_i <- reconstruct_density_qp(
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
    pdfs_comuni[[id_i]] <- data.frame(x = res_i$support_pred, pdf = res_i$dens_seq_x_pred)
    exc_probs[i] <- prob_exceedance_from_density(
      threshold = cfg$exceedance_threshold,
      support = res_i$support_pred,
      cdf = res_i$cdf_seq_x_pred
    )
    supp_exc_probs[i] <- prob_exceedance_from_density(
      threshold = cfg$supp_exceedance_threshold,
      support = res_i$support_pred,
      cdf = res_i$cdf_seq_x_pred
    )
  }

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

  # 6. Save full-region reconstructed PDFs
  pdfs_comuni_out <- list(densities = pdfs_comuni, muni_targets = muni_targets)
  saveRDS(pdfs_comuni_out, file = file.path(out_dir, "pdfs_comuni.rds"))

  # 7. Imperia, Parma, Montichiari + showcase-2 (Trento, Parma, Montichiari) local-support normalized densities
  pdfs_showcase <- reconstruct_local_trimmed_densities(
    target_specs = cfg$showcase_municipalities,
    area_avg = area_avg,
    muni_targets = muni_targets,
    cfg = cfg
  )
  saveRDS(pdfs_showcase, file = file.path(out_dir, "pdfs_imperia_parma_montichiari.rds"))

  pdfs_showcase_2 <- reconstruct_local_trimmed_densities(
    target_specs = cfg$showcase_2_municipalities,
    area_avg = area_avg,
    muni_targets = muni_targets,
    cfg = cfg
  )
  saveRDS(pdfs_showcase_2, file = file.path(out_dir, "pdfs_trento_parma_montichiari.rds"))

  # 8. Supplementary metrics (45 ug/m^3 / 18 days and WHO short-term Q99 classification)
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
    "> 150 (Above IT1)"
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
  plot_exceedance_days_map(
    sh_area = sh_area_north_geocoord,
    df_exc_days = df_exc_days,
    out_path = file.path(fig_dir_main, "fig_compliance_50ug_35days.png"),
    threshold = cfg$exceedance_threshold,
    days_limit = cfg$exceedance_days_limit
  )
  plot_showcase_densities(
    densities_list = pdfs_showcase,
    out_path = file.path(fig_dir_main, "fig_densities_imperia_parma_montichiari.png")
  )

  # 10. Generate supplementary figures
  plot_exceedance_days_map(
    sh_area = sh_area_north_geocoord,
    df_exc_days = df_exc_days_45,
    out_path = file.path(fig_dir_supp, "fig_supp_compliance_45ug_18days.png"),
    threshold = cfg$supp_exceedance_threshold,
    days_limit = cfg$supp_exceedance_days_limit
  )
  plot_who_short_term_map(
    sh_area = sh_area_north_geocoord,
    df_who_short = df_who_short,
    out_path = file.path(fig_dir_supp, "fig_supp_who_classification.png")
  )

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
    pdfs_showcase_2 = pdfs_showcase_2
  ))
}

run_bsa_frk_fit <- function(cfg) {
  cat("  Step 03 [BSA-FRK]: Fitting model...\n")
  ensure_dir(cfg$paths$outputs_bsa_frk)
  bp <- cfg$bsa_frk_params

  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  df_q1_st <- readRDS(file.path(cfg$paths$outputs_trim, "df_Q1_at_stations.rds"))
  df_q99_st <- readRDS(file.path(cfg$paths$outputs_trim, "df_Q99_at_stations.rds"))

  fpca_obj <- compute_bsa_aligned_fpca(
    df_obs = d1_meta$df_observations_D1,
    df_centraline = d1_meta$df_centraline,
    df_q1_st = df_q1_st,
    df_q99_st = df_q99_st,
    bp = bp, 
    CV_error_plot_dir = cfg$paths$paper_figures_supp
  )

  r_st <- df_q99_st$sol[match(fpca_obj$station_codes, as.character(df_q99_st$nat_code))] -
          df_q1_st$sol[match(fpca_obj$station_codes, as.character(df_q1_st$nat_code))]
  plot_bsa_score_vs_range(fpca_obj$scores, r_st, out_dir = cfg$paths$paper_figures_supp)

  obs_st <- as.character(d1_meta$df_observations_D1$air_quality_station_nat_code)
  mom_st <- do.call(rbind, lapply(split(d1_meta$df_observations_D1$values_numeric, obs_st), function(v) {
    d <- v - mean(v)
    m2 <- mean(d^2)
    c(mean(d^3) / m2^1.5, mean(d^4) / m2^2 - 3)
  }))
  mom_st <- mom_st[match(fpca_obj$station_codes, rownames(mom_st)), ]
  plot_bsa_range_vs_moments(r_st, mom_st[, 1], mom_st[, 2],
                            out_dir = cfg$paths$paper_figures_supp)

  coords_st <- cbind(df_q1_st$x[match(fpca_obj$station_codes, df_q1_st$nat_code)],
                     df_q1_st$y[match(fpca_obj$station_codes, df_q1_st$nat_code)])
  plot_bsa_score_cross_variogram(fpca_obj$scores, coords_st,
                                 out_dir = cfg$paths$paper_figures_supp)

  plot_bsa_clr_densities(fpca_obj$clr_fd, fpca_obj$z_grid, out_dir = cfg$paths$paper_figures_supp)

  baus_rds <- readRDS(cfg$paths$cfrk_baus_rds)
  baus_sp <- baus_rds$GridBAUs
  baus_sp$altitude_trans <- baus_sp$Elevazione
  baus_sp$densPOP21_trans <- baus_sp$Popolazione.P1

  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  comuni_utm <- sf::st_transform(sh_area_north_geocoord, bp$crs_epsg)
  muni_targets <- compute_municipal_trim_targets(cfg)

  df_cent <- d1_meta$df_centraline
  st_codes <- as.character(df_cent$air_quality_station_nat_code)
  idx_st <- match(fpca_obj$station_codes, st_codes)
  st_sub <- df_cent[idx_st, , drop = FALSE]
  st_utm <- if (!identical(sf::st_crs(st_sub)$epsg, as.integer(bp$crs_epsg))) {
    sf::st_transform(st_sub, bp$crs_epsg)
  } else {
    st_sub
  }

  scores_df <- as.data.frame(fpca_obj$scores)
  colnames(scores_df) <- paste0("score", seq_len(bp$nharm))
  scores_df$nat_code <- fpca_obj$station_codes

  stations_sp <- sp::SpatialPointsDataFrame(
    coords = sf::st_coordinates(st_utm)[, 1:2, drop = FALSE],
    data = scores_df,
    proj4string = sp::CRS(paste0("EPSG:", bp$crs_epsg)),
    match.ID = FALSE
  )
  sp::coordnames(stations_sp) <- c("x", "y")

  n_workers <- min(as.integer(cfg$cv_workers), bp$nharm)
  nres_val <- as.integer(bp$basis_nres)
  t0 <- proc.time()[[3L]]

  score_fit <- fit_predict_bsa_frk_scores(
    stations_sp = stations_sp,
    baus_sp = baus_sp,
    comuni_utm = comuni_utm,
    nres = nres_val,
    bp = bp,
    n_workers = n_workers
  )

  summ <- reconstruct_bsa_municipal_summaries(
    score_mat = score_fit$score_mat,
    fpca_obj = fpca_obj,
    muni_targets = muni_targets,
    cfg = cfg
  )

  if (anyNA(summ$df_exc_prob$z) || anyNA(summ$df_exc_prob_45$z) ||
      anyNA(summ$df_q95$z) || anyNA(summ$df_who_short$q99_pm10)) {
    stop(sprintf(
      "NA values found in BSA-FRK summaries (p50=%d, p45=%d, Q95=%d, Q99=%d).",
      sum(is.na(summ$df_exc_prob$z)),
      sum(is.na(summ$df_exc_prob_45$z)),
      sum(is.na(summ$df_q95$z)),
      sum(is.na(summ$df_who_short$q99_pm10))
    ))
  }

  out_dir <- cfg$paths$outputs_bsa_frk
  saveRDS(fpca_obj,            file = file.path(out_dir, "bsa_frk_fpca.rds"))
  saveRDS(score_fit,           file = file.path(out_dir, "bsa_frk_scores_fit.rds"))
  saveRDS(summ$df_exc_prob,    file = file.path(out_dir, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds")))
  saveRDS(summ$df_exc_days,    file = file.path(out_dir, paste0("df_exceedance_", cfg$exceedance_days_limit, "days_", cfg$exceedance_threshold, ".rds")))
  saveRDS(summ$df_exc_prob_45, file = file.path(out_dir, paste0("df_areal_solution-", cfg$supp_exceedance_threshold, ".rds")))
  saveRDS(summ$df_exc_days_45, file = file.path(out_dir, paste0("df_exceedance_", cfg$supp_exceedance_days_limit, "days_", cfg$supp_exceedance_threshold, ".rds")))
  saveRDS(summ$df_q95,         file = file.path(out_dir, "Q_95_areal.rds"))
  saveRDS(summ$df_who_short,   file = file.path(out_dir, "df_who_short.rds"))
  saveRDS(summ$pdfs_showcase,  file = file.path(out_dir, "pdfs_imperia_parma_montichiari.rds"))

  elapsed <- proc.time()[[3L]] - t0
  cat("  Step 03 [BSA-FRK]: Complete.\n")

  invisible(list(fpca_obj = fpca_obj, score_fit = score_fit, summaries = summ, elapsed = elapsed))
}

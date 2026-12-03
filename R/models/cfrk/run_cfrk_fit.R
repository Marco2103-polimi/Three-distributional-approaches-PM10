run_cfrk_fit_for_threshold <- function(cfg,
                                       d1_meta,
                                       baus_obj,
                                       comuni_utm,
                                       threshold,
                                       days_limit) {
  cp <- cfg$cfrk_params
  t0 <- proc.time()[[3L]]

  data_spdf <- build_cfrk_station_compositions(
    df_obs = d1_meta$df_observations_D1,
    df_centraline = d1_meta$df_centraline,
    threshold = threshold,
    zero_eps = cp$zero_eps,
    crs_epsg = cp$crs_epsg
  )

  fit_res <- fit_predict_cfrk_single(
    data_spdf = data_spdf,
    GridBAUs = baus_obj$GridBAUs,
    basis = baus_obj$basis,
    comuni_utm = comuni_utm,
    n_em = cp$n_em,
    tol = cp$tol,
    obs_fs = cp$obs_fs,
    k_type = cp$k_type,
    crs_epsg = cp$crs_epsg,
    print_lik = TRUE
  )

  df_exc_prob <- fit_res$df_exc_prob[, c("id_area", "z"), drop = FALSE]
  df_exc_days <- data.frame(
    id_area = df_exc_prob$id_area,
    z = df_exc_prob$z,
    exceeds_days_limit = (df_exc_prob$z * 365) > days_limit,
    stringsAsFactors = FALSE
  )

  saveRDS(fit_res,     file = file.path(cfg$paths$outputs_cfrk, paste0("cfrk_fit_", threshold, ".rds")))
  saveRDS(df_exc_prob, file = file.path(cfg$paths$outputs_cfrk, paste0("df_areal_solution-", threshold, ".rds")))
  saveRDS(df_exc_days, file = file.path(cfg$paths$outputs_cfrk, paste0("df_exceedance_", days_limit, "days_", threshold, ".rds")))

  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf(
    "[CFRK thr=%d] BAUs=%d | basis=%d | K_type=%s | z range=[%.4f, %.4f] | non-compliant (>%d/365)=%d/%d | %.1fs\n",
    threshold, fit_res$n_baus, fit_res$n_basis, fit_res$k_type,
    min(df_exc_prob$z), max(df_exc_prob$z),
    days_limit, sum(df_exc_days$exceeds_days_limit), nrow(df_exc_days), elapsed
  ))

  fit_res
}

run_cfrk_fit <- function(cfg) {
  cat("=== Step 03 [CFRK]: Model estimation on D1 ===\n")
  ensure_dir(cfg$paths$outputs_cfrk)

  cp <- cfg$cfrk_params
  baus_obj <- prepare_cfrk_baus_and_basis(cfg)
  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  comuni_utm <- sf::st_transform(sh_area_north_geocoord, cp$crs_epsg)

  fit_50 <- run_cfrk_fit_for_threshold(
    cfg = cfg,
    d1_meta = d1_meta,
    baus_obj = baus_obj,
    comuni_utm = comuni_utm,
    threshold = cfg$exceedance_threshold,
    days_limit = cfg$exceedance_days_limit
  )

  fit_45 <- run_cfrk_fit_for_threshold(
    cfg = cfg,
    d1_meta = d1_meta,
    baus_obj = baus_obj,
    comuni_utm = comuni_utm,
    threshold = cfg$supp_exceedance_threshold,
    days_limit = cfg$supp_exceedance_days_limit
  )

  invisible(list(fit_50 = fit_50, fit_45 = fit_45))
}

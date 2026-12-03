run_ubk_fit <- function(cfg, ubk_data = NULL) {
  cat("=== Extra [UBK]: Full-region logit UBK fit ===\n")
  ensure_dir(cfg$paths$outputs_extra_ubk)
  up <- cfg$ubk_params
  t0 <- proc.time()[[3L]]

  if (is.null(ubk_data)) {
    ubk_data <- prepare_ubk_data(cfg)
  }

  stations_km <- ubk_data$stations_km
  comuni_km <- ubk_data$comuni_km
  n_com <- nrow(comuni_km)
  n_workers <- min(as.integer(cfg$cv_workers), 15L, n_com)

  vgm_res <- fit_ubk_variogram(stations_km, vgm_model = up$vgm_model, up = up)

  proj_root <- cfg$project_root
  cl <- parallel::makePSOCKcluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(root_dir) {
    suppressPackageStartupMessages({
      library(sf)
      library(gstat)
    })
    source(file.path(root_dir, "R/extra/competitors/ubk/ubk_core.R"))
    TRUE
  }, proj_root)

  chunks <- parallel::splitIndices(n_com, n_workers)
  pred_parts <- parallel::parLapply(
    cl,
    chunks,
    function(idx_chunk, inc_sf, exc_all, vt_fit_arg, seed_arg, jitter_arg) {
      predict_ubk_gstat(
        included_sf = inc_sf,
        excluded_sf = exc_all[idx_chunk, , drop = FALSE],
        vt_fit = vt_fit_arg,
        seed = seed_arg,
        jitter_factor = jitter_arg
      )
    },
    inc_sf = stations_km,
    exc_all = comuni_km,
    vt_fit_arg = vgm_res$vt_fit,
    seed_arg = up$seed,
    jitter_arg = up$jitter_factor
  )
  pred_df <- do.call(rbind, pred_parts)
  if (anyNA(pred_df$prob)) {
    stop("UBK (", up$vgm_model, ") produced ", sum(is.na(pred_df$prob)), " NA prediction(s).")
  }

  df_exc_prob <- data.frame(
    id_area = pred_df$id_area,
    z = pred_df$prob,
    pred_logit = pred_df$pred_logit,
    pred_var = pred_df$pred_var,
    stringsAsFactors = FALSE
  )
  df_exc_days <- data.frame(
    id_area = df_exc_prob$id_area,
    z = df_exc_prob$z,
    exceeds_days_limit = (df_exc_prob$z * 365) > cfg$exceedance_days_limit,
    stringsAsFactors = FALSE
  )

  out_dir <- cfg$paths$outputs_extra_ubk
  saveRDS(vgm_res,     file = file.path(out_dir, "ubk_variogram_fit.rds"))
  saveRDS(df_exc_prob, file = file.path(out_dir, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds")))
  saveRDS(df_exc_days, file = file.path(out_dir, paste0("df_exceedance_", cfg$exceedance_days_limit, "days_", cfg$exceedance_threshold, ".rds")))

  vgm_plot_path <- file.path(out_dir, "fig_ubk_variogram.pdf")
  plot_ubk_variogram(vgm_res, out_path = vgm_plot_path)

  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf(
    "[UBK %s] singular=%s | SSErr=%.4f | nugget=%.4f | psill=%.4f | range=%.2f km | z=[%.4f, %.4f] | non-comp (>%d/365)=%d/%d | %.1fs\n",
    up$vgm_model,
    as.character(vgm_res$singular),
    vgm_res$sserr,
    vgm_res$vt_fit$psill[1L],
    vgm_res$vt_fit$psill[2L],
    vgm_res$vt_fit$range[2L],
    min(df_exc_prob$z), max(df_exc_prob$z),
    cfg$exceedance_days_limit,
    sum(df_exc_days$exceeds_days_limit), nrow(df_exc_days),
    elapsed
  ))

  invisible(list(ubk_data = ubk_data, vgm_fit = vgm_res, df_exc_prob = df_exc_prob, df_exc_days = df_exc_days))
}

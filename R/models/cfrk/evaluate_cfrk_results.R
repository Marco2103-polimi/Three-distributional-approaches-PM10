evaluate_cfrk_results <- function(cfg, cfrk_dir = cfg$paths$outputs_cfrk) {
  cat("=== Step 04 [CFRK]: Loading CFRK evaluation outputs ===\n")
  thr_main <- cfg$exceedance_threshold
  days_main <- cfg$exceedance_days_limit
  thr_supp <- cfg$supp_exceedance_threshold
  days_supp <- cfg$supp_exceedance_days_limit

  p_exc_50   <- file.path(cfrk_dir, paste0("df_areal_solution-", thr_main, ".rds"))
  p_days_50  <- file.path(cfrk_dir, paste0("df_exceedance_", days_main, "days_", thr_main, ".rds"))
  p_exc_45   <- file.path(cfrk_dir, paste0("df_areal_solution-", thr_supp, ".rds"))
  p_days_45  <- file.path(cfrk_dir, paste0("df_exceedance_", days_supp, "days_", thr_supp, ".rds"))

  if (!file.exists(p_exc_50) || !file.exists(p_days_50)) {
    stop("Missing CFRK 50 ug/m^3 outputs in ", cfrk_dir, ". Run run_cfrk_fit(cfg) first.")
  }

  out <- list(
    df_exc_prob    = readRDS(p_exc_50),
    df_exc_days    = readRDS(p_days_50),
    df_exc_prob_45 = if (file.exists(p_exc_45)) readRDS(p_exc_45) else NULL,
    df_exc_days_45 = if (file.exists(p_days_45)) readRDS(p_days_45) else NULL
  )
  out
}

generate_multimodel_paper_figures <- function(cfg, results_by_model) {
  ensure_dir(cfg$paths$paper_figures_main)
  ensure_dir(cfg$paths$paper_figures_supp)

  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  sh_area_north_geocoord$id_area <- as.character(sh_area_north_geocoord$id_area)

  d1_meta_path <- file.path(cfg$paths$d1_trimmed, "D1_metadata.rds")
  stations_sf <- if (file.exists(d1_meta_path)) readRDS(d1_meta_path)$df_centraline else NULL

  exc_days_list    <- Filter(Negate(is.null), lapply(results_by_model, function(r) r$df_exc_days))
  exc_days_45_list <- Filter(Negate(is.null), lapply(results_by_model, function(r) r$df_exc_days_45))
  who_short_list   <- Filter(Negate(is.null), lapply(results_by_model, function(r) r$df_who_short))
  dens_list        <- Filter(Negate(is.null), lapply(results_by_model, function(r) r$pdfs_showcase))
  dens_list_2      <- Filter(Negate(is.null), lapply(results_by_model, function(r) r$pdfs_showcase_2))

  if (length(exc_days_list) > 0L) {
    plot_exceedance_days_multi(
      sh_area = sh_area_north_geocoord,
      exc_days_list = exc_days_list,
      out_path = file.path(cfg$paths$paper_figures_main, "fig_compliance_50ug_35days.png"),
      threshold = cfg$exceedance_threshold,
      days_limit = cfg$exceedance_days_limit,
      stations_sf = stations_sf
    )

    if (length(exc_days_list) >= 2L) {
      agree_res <- plot_compliance_agreement_trafficlight(
        sh_area = sh_area_north_geocoord,
        exc_days_list = exc_days_list,
        out_path = file.path(cfg$paths$paper_figures_main, "fig_compliance_agreement_trafficlight.png"),
        threshold = cfg$exceedance_threshold,
        days_limit = cfg$exceedance_days_limit
      )
      cat(sprintf(
        "Step 04 [Agreement]: All compliant=%d | Disagreement=%d | All non-compliant=%d\n",
        as.integer(agree_res$counts[["All compliant"]]),
        as.integer(agree_res$counts[["Disagreement"]]),
        as.integer(agree_res$counts[["All non-compliant"]])
      ))

      plot_compliance_agreement_trafficlight(
        sh_area = sh_area_north_geocoord,
        exc_days_list = exc_days_list,
        out_path = file.path(cfg$paths$paper_figures_main, "fig_compliance_agreement_trafficlight_showcase2.png"),
        threshold = cfg$exceedance_threshold,
        days_limit = cfg$exceedance_days_limit,
        highlight_fn = add_showcase_2_city_highlights
      )
    }
  }

  if (length(dens_list) > 0L) {
    plot_showcase_densities_multi(
      densities_by_model = dens_list,
      out_path = file.path(cfg$paths$paper_figures_main, "fig_densities_imperia_parma_montichiari.png")
    )
  }

  if (length(dens_list_2) > 0L) {
    plot_showcase_densities_multi(
      densities_by_model = dens_list_2,
      out_path = file.path(cfg$paths$paper_figures_main, "fig_densities_trento_parma_montichiari.png")
    )
  }

  if (length(exc_days_45_list) > 0L) {
    plot_exceedance_days_multi(
      sh_area = sh_area_north_geocoord,
      exc_days_list = exc_days_45_list,
      out_path = file.path(cfg$paths$paper_figures_supp, "fig_supp_compliance_45ug_18days.png"),
      threshold = cfg$supp_exceedance_threshold,
      days_limit = cfg$supp_exceedance_days_limit,
      stations_sf = stations_sf
    )
  }

  if (length(who_short_list) > 0L) {
    plot_who_short_term_multi(
      sh_area = sh_area_north_geocoord,
      who_short_list = who_short_list,
      out_path = file.path(cfg$paths$paper_figures_supp, "fig_supp_who_classification.png")
    )
  }

  invisible(TRUE)
}
